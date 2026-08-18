"""Where each eBlock sits, and which wells go into which reaction.

Two coordinate systems meet here and they are not the same one. A **source** well is where
a synthesised fragment arrives from the vendor; a **destination** well is one assembly
reaction. ``JohnBercow.py`` can treat them as the same because it orders at most two
fragments and lays out one destination per design; with two to four fragments per
construct that stops being true, and the thing that breaks is silent -- every fragment
gets a well, every transfer is written, and the reaction in each destination well is
missing pieces.

**One destination well per CONSTRUCT, because one construct is one reaction.** Not per
family: a family is a group of designs that share a split (``order.spec``), and its
designs are separate molecules assembled in separate tubes -- pooling them would be a
different experiment, and the sequencing result could not say which design a colony came
from. All of one construct's fragments transfer into its well, plus the vector.

That is the asymmetry the two halves of this module express. Source wells are shared
wherever the DNA is identical (``lay_out``, under ``dedupe``), because two constructs
that share a boundary share the fragment between it and their next one and there is no
reason to buy it twice. Destination wells are never shared. Getting those the same way
round is what keeps "paid for once" from becoming "assembled once".

**How much of each thing moves is not decided here.** This module says where things sit
and which well feeds which reaction; ``order.echo`` says how many nanolitres. ``picklist``
is the one place the two meet.
"""

from __future__ import annotations

import string
from dataclasses import dataclass
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

from . import echo as echo_mod
from .echo import EchoPolicy, check_mix_is_coherent

#: Rows and columns per format. Row-major fill (A1, A2, ... A12, B1) matches what the
#: lab's script produces, so a plate laid out here can be read by someone used to those.
FORMATS: Dict[int, Tuple[int, int]] = {96: (8, 12), 384: (16, 24)}


@dataclass(frozen=True)
class PlateLayout:
    """How an order is laid out and transferred. Every number a person would argue about."""

    plate_format: int
    destination_plate: str
    dedupe: bool

    # `insert_volume_nl`, `vector_volume_nl` and `vector_well` USED TO LIVE HERE and are
    # deliberately gone rather than corrected.
    #
    # The first two fixed a total insert volume and divided it by the fragment count, which
    # doses by volume where a ligation cares about ends and produces transfers no ECHO can
    # dispense (950/3 = 316.67 nL). `order.echo.EchoPolicy` doses each fragment to a fmol
    # target and snaps it to a droplet.
    #
    # `vector_well` modelled a physical well as an ATTRIBUTE OF A VECTOR, and an attribute
    # may repeat: the r09 plate named well `X` for both LM0627 (C-terminal SNAC-His) and
    # LM1371 (N-terminal His). Two plasmids cannot share a well, both take AGGA/TTCC ends
    # so the wrong one still assembles, and the only symptom is a His tag on the wrong
    # terminus of half the plate. It is gone because the vector is IN THE MASTER MIX -- it
    # was never transferred from a well of its own on the bench -- and mix wells are now
    # derived from the set of backbones in hand by `echo.master_mix_wells`, so there is no
    # name to type twice. See that module.

    @classmethod
    def from_mapping(cls, entry: Mapping[str, Any]) -> "PlateLayout":
        """Read a layout, ignoring the three retired keys rather than refusing them.

        Every order folder is re-read as ``PlateLayout.from_mapping`` straight out of its
        own lock, and every lock written before this carries ``insert_volume_nl``,
        ``vector_volume_nl`` and ``vector_well``. Refusing them would mean a placed order
        could no longer be re-read from the record of what it bought -- the argument
        ``SlurmResources`` makes about ``window`` and ``begin``, and the reason this change
        needs no migration. They are dropped from ``to_params``, so they never reach a new
        lock.
        """
        required = ("plate_format", "destination_plate", "dedupe")
        missing = sorted(set(required) - set(entry))
        if missing:
            raise ValueError(f"plate layout is missing {missing}")
        plate_format = int(entry["plate_format"])
        if plate_format not in FORMATS:
            raise ValueError(f"plate format {plate_format} is not one of {sorted(FORMATS)}")
        return cls(plate_format=plate_format,
                   destination_plate=str(entry["destination_plate"]),
                   dedupe=bool(entry["dedupe"]))

    def to_params(self) -> Dict[str, Any]:
        # Written back in the shape it was read, so a lock fed in as a config gives the
        # same run -- the test CLAUDE.md ## Configs sets for a lock. The three retired keys
        # are accepted by `from_mapping` and absent here, which is what stops them reaching
        # a new lock while old locks stay readable.
        return {"plate_format": self.plate_format,
                "destination_plate": self.destination_plate,
                "dedupe": self.dedupe}

    @property
    def capacity(self) -> int:
        rows, columns = FORMATS[self.plate_format]
        return rows * columns


def wells(plate_format: int) -> List[str]:
    """Every well of one plate, row-major."""
    rows, columns = FORMATS[plate_format]
    return [f"{string.ascii_uppercase[row]}{column + 1}"
            for row in range(rows) for column in range(columns)]


@dataclass(frozen=True)
class Placement:
    """One synthesised fragment in one source well."""

    plate: int
    well: str
    name: str
    sequence: str
    construct: str
    fragment_index: int


def fragment_name(order_name: str, plate: int, well: str, construct: str,
                  design_id: str, index: int, total: int) -> str:
    """The vendor-facing name, in the shape the lab's script already produces.

    ``<id><suffix>__<well>__<order>.<plate>__<family>``. The suffix letter appears only
    when a family really is split, so a single-fragment order reads exactly as it does
    today; ``a``/``b``/``c`` are how a split design is identified on a tube.
    """
    suffix = string.ascii_lowercase[index] if total > 1 else ""
    return f"{design_id or construct}{suffix}__{well}__{order_name}.{plate}__{construct}"


def lay_out(built: Sequence, order_name: str, layout: PlateLayout) -> List[Placement]:
    """Assign every fragment of every construct to a source well, in order.

    **Identical eBlocks share one source well.** Constructs that share a junction share the
    fragments between it and their other boundaries, and after recoding those come out as
    the same DNA -- so ordering them once is the difference between paying for what you
    need and paying per construct. Two designs of one family that differ only at the C
    terminus can share every fragment but the last.

    Deduplication is on the **source** side only. Each construct keeps its own destination
    well, because each is still its own assembly reaction; a shared source simply
    transfers into more than one of them. Collapsing destinations too would pool reactions
    that were deliberately kept separate.

    One row is still returned per construct-fragment, sharing ``plate``/``well``/``name``
    where they share DNA. That keeps every construct's full recipe legible -- a table with
    one row per *ordered tube* could not say which constructs a tube belongs to without a
    second table to join against.
    """
    placements: List[Placement] = []
    seen: dict = {}
    plate, cursor = 1, 0
    names = wells(layout.plate_format)
    for item in built:
        for index, fragment in enumerate(item.fragments):
            shared = seen.get(fragment.dna) if layout.dedupe else None
            if shared is not None:
                placements.append(Placement(
                    plate=shared.plate, well=shared.well, name=shared.name,
                    sequence=fragment.dna, construct=item.construct.label,
                    fragment_index=index))
                continue
            if cursor >= len(names):
                plate, cursor = plate + 1, 0
            well = names[cursor]
            cursor += 1
            placement = Placement(
                plate=plate, well=well,
                name=fragment_name(order_name, plate, well, item.construct.label,
                                   item.construct.design_id, index,
                                   len(item.fragments)),
                sequence=fragment.dna,
                construct=item.construct.label,
                fragment_index=index)
            placements.append(placement)
            seen[fragment.dna] = placement
    return placements


def distinct(placements: Sequence[Placement]) -> List[Placement]:
    """One placement per source well -- what is actually ordered and paid for.

    The vendor upload is built from this, the ECHO worksheet from the full list. Getting
    that the wrong way round orders one tube and then transfers from wells that were never
    filled.
    """
    out, seen = [], set()
    for placement in placements:
        key = (placement.plate, placement.well)
        if key in seen:
            continue
        seen.add(key)
        out.append(placement)
    return out


def straddling(placements: Sequence[Placement]) -> Dict[str, List[int]]:
    """Constructs whose fragments sit on more than one source plate.

    An ECHO run addresses one source plate at a time, so a construct whose pieces straddle
    plates yields a destination well that was only partly filled -- and the reaction still
    runs, and still produces colonies. Deduplication makes this reachable where a
    contiguous per-construct allocation could not: a shared fragment is placed at its first
    use, which may be plates away from where a later construct's own fragments land.
    Reported rather than prevented, because the fix is a bigger plate or a split order and
    both are the caller's decision.
    """
    plates_by: Dict[str, set] = {}
    for placement in placements:
        plates_by.setdefault(placement.construct, set()).add(placement.plate)
    return {name: sorted(found) for name, found in plates_by.items() if len(found) > 1}


#: The destination plate is a 96 whatever the source format is -- an order of 384
#: synthesised fragments is nothing like 384 reactions, and the reaction plate is the one
#: a person pipettes into. Named rather than repeated so the two readers of it agree.
DESTINATION_FORMAT = 96


def destinations(built: Sequence) -> Dict[str, str]:
    """``{construct label: destination well}``. One reaction per construct, derived once.

    Two callers -- the ECHO worksheet and the cloning instructions -- and they must agree
    about which well a construct is assembled in, or the sheet a person pipettes from and
    the sheet they read describe different plates. Each deriving its own ``zip`` is how
    that drifts, and the drift is invisible: both are well-formed.

    Over capacity raises rather than truncating. ``zip`` stopped at the last well and left
    the remaining constructs with no destination at all -- a worksheet that is simply
    short, which reads as a plate someone chose not to fill.
    """
    names = wells(DESTINATION_FORMAT)
    labels = [item.construct.label for item in built]
    if len(labels) > len(names):
        raise ValueError(
            f"{len(labels)} constructs need {len(labels)} assembly reactions, and a "
            f"{DESTINATION_FORMAT}-well destination plate holds {len(names)}. Split the "
            f"order; nothing here may quietly leave the remainder unplaced.")
    return dict(zip(labels, names))


#: The picklist's five columns. Imported by everything that reads or writes one: a picklist
#: read by position is a well-formed worksheet for the wrong molecules, which is the
#: argument ``order.sequences`` makes about somebody else's sheet and does not weaken when
#: the file is ours.
SOURCE_PLATE = "Source Plate Name"
SOURCE_WELL = "Source Well"
DESTINATION_PLATE = "Destination Plate Name"
DESTINATION_WELL = "Destination Well"
TRANSFER_VOLUME = "Transfer Volume"
PICKLIST_COLUMNS = (SOURCE_PLATE, SOURCE_WELL, DESTINATION_PLATE, DESTINATION_WELL,
                    TRANSFER_VOLUME)


def picklist(placements: Sequence[Placement], destinations_by_label: Mapping[str, str],
             vector_by_label: Mapping[str, str], policy: EchoPolicy, *,
             destination_plate: str, source_names: Mapping[int, str],
             concentrations: Optional[Mapping[str, float]] = None,
             ) -> List[Dict[str, Any]]:
    """The whole picklist, eBlock rows then master-mix rows. See ``picklist_parts``."""
    inserts, mix, _ = picklist_parts(placements, destinations_by_label, vector_by_label,
                                     policy, destination_plate=destination_plate,
                                     source_names=source_names,
                                     concentrations=concentrations)
    return inserts + mix


def picklist_parts(placements: Sequence[Placement],
                   destinations_by_label: Mapping[str, str],
                   vector_by_label: Mapping[str, str], policy: EchoPolicy, *,
                   destination_plate: str, source_names: Mapping[int, str],
                   concentrations: Optional[Mapping[str, float]] = None,
                   ) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]], "echo_mod.MixPlan"]:
    """**The** ECHO picklist: every eBlock transfer, then every master-mix transfer.

    One function, because there is one file, and both ``write_order`` and ``relayout.emit``
    go through it. Its arguments are the *table's* vocabulary -- placements and two
    mappings -- rather than ``built``, because a relayout holds a DataFrame and no construct
    objects; ``echo_transfers`` and ``master_mix_transfers`` adapt from ``built``.

    **One picklist, not two, though the lab's protocol reads like two.** It numbers two
    transfer steps and centrifuges "ECHO plates (MM and eBlocks)", but the mix sits in row P
    of the same synthesised plate and the lab's own run listed all 288 transfers in one
    file. A second file would have the bench load a plate that does not exist.

    ``source_names`` maps a plate number to the name the picklist calls it, and is a
    parameter because the vendor renames plates: an order proposes
    ``<stamp>_<order>.<plate>_<species>_<enzyme>``, the shared sheet assigns its own label,
    and only the caller knows which it holds.

    ``concentrations`` maps a source well to its measured ng/uL, falling back to
    ``policy.eblock_stock_ng_ul``. No caller passes it yet -- an eBlock resuspended to half
    the assumed stock is dosed at half the molecules with nothing saying so, and wiring in
    per-tube quantification is ``docs/TODO.md`` 11d.
    """
    measured = dict(concentrations or {})
    by_construct: Dict[str, List[Placement]] = {}
    for placement in placements:
        by_construct.setdefault(placement.construct, []).append(placement)

    rows: List[Dict[str, Any]] = []
    insert_nl: Dict[str, float] = {}
    for label in destinations_by_label:
        for placement in by_construct.get(label, []):
            ng_per_ul = measured.get(placement.well, policy.eblock_stock_ng_ul)
            volume = policy.insert_nl(len(placement.sequence), ng_per_ul)
            insert_nl[label] = insert_nl.get(label, 0.0) + volume
            rows.append({
                SOURCE_PLATE: source_names[placement.plate],
                SOURCE_WELL: placement.well,
                DESTINATION_PLATE: destination_plate,
                DESTINATION_WELL: destinations_by_label[label],
                TRANSFER_VOLUME: volume,
            })

    served = {label: code for label, code in vector_by_label.items() if label in insert_nl}

    # WATER, and it is what lets one mix serve a backbone. Constructs differ in fragment
    # count and length, so their inserts differ; topping every one up to the plate's largest
    # makes insert+water constant, so the mix drawn as the remainder is constant too, so
    # buffer and enzyme are constant. Without it the biggest insert takes the smallest mix
    # and the dose swings by the same ratio -- with every reaction still landing on its
    # nominal volume, which is what makes it invisible. See `echo.pad_target_nl`.
    target = echo_mod.pad_target_nl(insert_nl)
    taken = [p.well for p in placements]
    plates_used = sorted({p.plate for p in placements})
    # RESTORED after being dropped in the move to `mix_plan`: the reagent row is assigned
    # once for the ORDER, so a construct on plate 2 would draw its mix and its water from a
    # row nobody has been told to load on that plate. `straddling` covers one construct
    # split across plates; this is the case it does not. A deliberate ceiling.
    if len(plates_used) > 1:
        raise ValueError(
            f"this order spans source plates {plates_used}, and the reagent wells are "
            f"assigned once for the whole order -- so plate {plates_used[1]} would draw its "
            f"mix and water from a row nobody has been told to load. Split the order by "
            f"plate, or teach `echo.mix_plan` to assign per plate.")
    reagent_plate = plates_used[0] if plates_used else 1

    pads = {label: echo_mod.pad_nl(insert_nl[label], target) for label in insert_nl}
    # Every construct now presents the same padded insert, so the mix draw is one number.
    padded = {label: target for label in insert_nl}
    mix_draw = policy.mm_nl(target)

    # Reagent wells, INCLUDING the split of any mix too large for one well. `mix_plan` is
    # what turned "this plate cannot be loaded" from a fact nobody computed into a layout.
    plan = echo_mod.mix_plan(served, mix_draw, pads, policy, taken=taken)

    for label in destinations_by_label:
        if pads.get(label, 0.0) <= 0:
            continue                      # the construct that set the target needs none
        rows.append({
            SOURCE_PLATE: source_names[reagent_plate],
            SOURCE_WELL: plan.water_well,
            DESTINATION_PLATE: destination_plate,
            DESTINATION_WELL: destinations_by_label[label],
            TRANSFER_VOLUME: pads[label],
        })

    # Kept as a check rather than deleted: it is what would catch a padding bug, and it is
    # the invariant the whole scheme rests on.
    check_mix_is_coherent(served, padded)
    mix = [{
        SOURCE_PLATE: source_names[by_construct[label][0].plate],
        SOURCE_WELL: plan.mix_well_for[label],
        DESTINATION_PLATE: destination_plate,
        DESTINATION_WELL: destinations_by_label[label],
        TRANSFER_VOLUME: mix_draw,
    } for label in destinations_by_label if label in served and by_construct.get(label)]

    # On the EMITTED rows, not on the arithmetic that made them -- the volumes are already
    # right by construction, and construction is what changes. See `echo.verify_picklist`.
    echo_mod.verify_picklist(
        rows + mix, plan,
        {label: len(group) for label, group in by_construct.items()},
        {label: well for label, well in destinations_by_label.items() if label in served},
        policy, source_well=SOURCE_WELL, destination_well=DESTINATION_WELL,
        transfer_volume=TRANSFER_VOLUME, eblock_load_ul=policy.eblock_load_ul)
    return rows, mix, plan


def pad_target_for(placements: Sequence[Placement], policy: EchoPolicy,
                   concentrations: Optional[Mapping[str, float]] = None) -> float:
    """The plate's padded insert volume, derived the same way ``picklist_parts`` derives it.

    A second caller needs this number to print the mix volume, and re-deriving it inline
    would be two answers to one question -- the failure this module keeps warning about.
    """
    measured = dict(concentrations or {})
    totals: Dict[str, float] = {}
    for placement in placements:
        ng = measured.get(placement.well, policy.eblock_stock_ng_ul)
        totals[placement.construct] = totals.get(placement.construct, 0.0) + \
            policy.insert_nl(len(placement.sequence), ng)
    return echo_mod.pad_target_nl(totals)


def source_names_for(built: Sequence, placements: Sequence[Placement], order_name: str,
                     species: str, enzyme: str, stamp: str) -> Dict[int, str]:
    """``{plate number: the name an order proposes for it}``. The default for ``picklist``."""
    return {plate: source_plate_name(stamp, order_name, plate, species, enzyme)
            for plate in sorted({p.plate for p in placements})}


def echo_transfers(placements: Sequence[Placement], built: Sequence, order_name: str,
                   species: str, enzyme: str, layout: PlateLayout, stamp: str,
                   policy: EchoPolicy,
                   concentrations: Optional[Mapping[str, float]] = None,
                   ) -> List[Dict[str, Any]]:
    """The eBlock half of ``picklist``, derived from ``built``.

    **Fragments only. The backbone is not here** -- it is a component of the master mix,
    not a hand-loaded well, and modelling it as a well is what let one well serve two
    different backbones; see ``order.echo``.

    Each fragment is dosed to ``policy.insert_fmol`` from its own length, so a construct's
    total insert volume grows with its fragment count and with how long its pieces are.
    """
    inserts, _, _ = picklist_parts(
        placements, destinations(built), vectors_by_label(built), policy,
        destination_plate=layout.destination_plate,
        source_names=source_names_for(built, placements, order_name, species, enzyme, stamp),
        concentrations=concentrations)
    return inserts


def master_mix_transfers(placements: Sequence[Placement], built: Sequence,
                         order_name: str, species: str, enzyme: str, layout: PlateLayout,
                         stamp: str, policy: EchoPolicy,
                         insert_nl: Optional[Mapping[str, float]] = None,
                         ) -> List[Dict[str, Any]]:
    """The master-mix half of ``picklist``, derived from ``built``.

    ``insert_nl`` is accepted and ignored: ``picklist`` derives each construct's snapped
    insert total from the rows it just wrote, so a caller cannot dose the mix against a
    total nothing else agrees with.
    """
    _, mix = picklist_parts(placements, destinations(built), vectors_by_label(built),
                            policy, destination_plate=layout.destination_plate,
                            source_names=source_names_for(built, placements, order_name,
                                                          species, enzyme, stamp))
    return mix


def vectors_by_label(built: Sequence) -> Dict[str, str]:
    """``{construct label: vector code}``, the mapping ``picklist`` chooses each mix from."""
    return {item.construct.label: item.vector.code for item in built}


def source_plate_name(stamp: str, order_name: str, plate: int, species: str,
                      enzyme: str) -> str:
    """``<date>_<order>.<plate>_<species>_<enzyme>``, the lab's existing convention."""
    return f"{stamp}_{order_name}.{plate}_{species}_{enzyme}"

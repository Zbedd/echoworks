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
from . import naming
from .echo import EchoPolicy

#: Rows and columns per format. Row-major fill (A1, A2, ... A12, B1) matches what the
#: lab's script produces, so a plate laid out here can be read by someone used to those.
FORMATS: Dict[int, Tuple[int, int]] = {96: (8, 12), 384: (16, 24)}

#: **How many wells a plate TYPE has. The one place a plate's name becomes its geometry.**
#:
#: A plate had two representations and nothing reconciled them: `plate_format: 384` in
#: `configs/order/golden_gate.yaml`, an integer that decided how many source wells
#: `lay_out` allocated, and `source_plate.type: 384PP` in `configs/order/echo.yaml`, a
#: string that carried the working volumes and the ECHO calibration. Set the first to 96
#: and leave the second and the order laid its eBlocks out across 96 wells while the
#: reagents went to `P1` -- a well that does not exist on a 96-well plate, on a plate the
#: instrument was told was a 384PP. Every check passed.
#:
#: A data file's schema is knowledge and lives in `src/` (CLAUDE.md ## Layout), and the
#: geometry of a catalogue plate is exactly that: `384PP` HAS 384 wells, and no config may
#: say otherwise. `PlateLayout` derives its format from the policy's plate type, so the
#: type is the single fact and the integer is gone from the config.
SOURCE_PLATE_FORMATS: Dict[str, int] = {"384PP": 384, "384LDV": 384, "6RES": 6}

#: The same, for the reaction plate. `DESTINATION_FORMAT = 96` was a module constant beside
#: a `destination_plate.type: PCR96` in the config, which is the same duplication one plate
#: further on -- and the constant won, so a config naming a 384 destination still refused
#: the 97th construct.
DESTINATION_PLATE_FORMATS: Dict[str, int] = {"PCR96": 96, "PCR384": 384}


def _format_of(plate_type: str, table: Mapping[str, int], what: str) -> int:
    """A plate type's well count, or refuse. Never guessed from the digits in the name.

    Parsing `384` out of `384PP` would accept `384XYZ` and invent a geometry for a plate
    nobody has characterised -- and the working volumes that come with a plate type are not
    derivable from its well count at all.
    """
    if plate_type not in table:
        raise ValueError(
            f"{what} plate type {plate_type!r} is not one this repo knows the geometry of "
            f"({sorted(table)}). Add it to `plates.{'SOURCE' if what == 'source' else 'DESTINATION'}_PLATE_FORMATS` "
            f"deliberately -- the well count is not something to read off the name.")
    return table[plate_type]


@dataclass(frozen=True)
class PlateLayout:
    """How an order is laid out and transferred. Every number a person would argue about."""

    #: **Derived from the ECHO policy's plate types, not configured.** Both used to be
    #: written down a second time -- ``plate_format: 384`` in the layout beside
    #: ``source_plate.type: 384PP`` in the echo config, and a ``DESTINATION_FORMAT = 96``
    #: module constant beside ``destination_plate.type: PCR96`` -- with nothing reconciling
    #: either pair. A plate type IS a geometry (``plates.SOURCE_PLATE_FORMATS``), so the
    #: type is the fact and these are read off it.
    plate_format: int
    destination_format: int
    #: The reaction plate's NAME, which is a different thing from its type: the type says
    #: how many wells it has, the name is what the ECHO matches against the deck.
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
    def from_mapping(cls, entry: Mapping[str, Any], policy: EchoPolicy) -> "PlateLayout":
        """Read a layout. **The plate geometries come from the policy, not from here.**

        ``policy`` is required because a source plate and a reaction plate each had two
        representations, and neither pair was reconciled: ``plate_format`` here against
        ``source_plate.type`` there, and ``DESTINATION_FORMAT`` in this module against
        ``destination_plate.type``. The echo config is the one that also carries the working
        volumes and the calibration, so it is the one that wins; this reads the geometry off
        it (``plates.SOURCE_PLATE_FORMATS``).

        ``plate_format`` in the entry is therefore RETIRED -- and unlike
        ``insert_volume_nl``, ``vector_volume_nl`` and ``vector_well``, which are read and
        dropped in silence, a value that DISAGREES with the policy is refused. Those three
        were superseded outright; this one is still true of every lock ever written and is
        merely no longer authoritative, so the only way it can be wrong is if somebody
        edited it meaning it -- and dropping an edit somebody meant is worse than refusing
        it. An agreeing value is dropped without a word.
        """
        required = ("destination_plate", "dedupe")
        missing = sorted(set(required) - set(entry))
        if missing:
            raise ValueError(f"plate layout is missing {missing}")
        plate_format = _format_of(policy.source_plate_type, SOURCE_PLATE_FORMATS, "source")
        stated = entry.get("plate_format")
        if stated is not None and int(stated) != plate_format:
            raise ValueError(
                f"the layout says `plate_format: {int(stated)}` and the echo policy says "
                f"the source plate is a {policy.source_plate_type}, which has "
                f"{plate_format} wells. One plate, one geometry: the plate TYPE is the "
                f"authority now -- it is what carries the working volumes and the "
                f"calibration too -- so drop `plate_format` from the layout, or name the "
                f"plate type you actually mean.")
        return cls(plate_format=plate_format,
                   destination_format=_format_of(policy.destination_plate_type,
                                                 DESTINATION_PLATE_FORMATS, "destination"),
                   destination_plate=str(entry["destination_plate"]),
                   dedupe=bool(entry["dedupe"]))

    def to_params(self) -> Dict[str, Any]:
        # Written back in the shape it was read, so a lock fed in as a config gives the
        # same run -- the test CLAUDE.md ## Configs sets for a lock. `plate_format` and
        # `destination_format` are DERIVED and are absent here for the same reason the
        # three retired keys are: a lock that restated them could disagree with the plate
        # type beside it, which is the duplication this change removes.
        return {"destination_plate": self.destination_plate,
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
    """One synthesised fragment in one source well.

    ``plate`` is an INDEX -- which of the order's own plates we asked the vendor for -- and
    it is what the xlsx sheets and ``naming.vendor_name`` carry. ``plate_name`` is what the plate
    is actually called, which is a different thing and is only known once the DNA has
    shipped: the vendor assigns it. Everything on the source side of a picklist is keyed on
    ``(plate_name, well)`` -- see ``echo.SourceWell`` -- and an order-time check, which has
    no real plate, supplies the name it proposed.
    """

    plate: int
    well: str
    name: str
    sequence: str
    construct: str
    fragment_index: int
    plate_name: str = ""


def lay_out(built: Sequence, order_code: str, layout: PlateLayout,
            groups: Optional[Mapping[str, str]] = None) -> List[Placement]:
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

    ``order_code`` and ``groups`` are what a name is built from (``order.naming``); the
    well it is built *around* is assigned here, which is why the two meet in this loop.
    ``groups`` is ``{construct label: group code}`` and is derived from ``built`` when a
    caller does not pass one -- a caller with a spec passes ``naming.group_plan`` with the
    spec's declared overrides, and only that caller can know about them.
    """
    if groups is None:
        groups = naming.group_plan(built)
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
                name=naming.vendor_name(order_code, groups[item.construct.label],
                                        plate, well, item.construct.label,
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


def plate_key(placement: Placement):
    """How a placement's plate is identified: its name where it has one, else its index.

    One function so ``straddling`` and ``picklist_parts`` cannot disagree about what "the
    same plate" means -- which they would the moment one compared names and the other
    indices, and the disagreement is a construct dosed from a plate the run is not
    addressing.
    """
    return placement.plate_name or placement.plate


def straddling(placements: Sequence[Placement]) -> Dict[str, List]:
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
        plates_by.setdefault(placement.construct, set()).add(plate_key(placement))
    return {name: sorted(found, key=str) for name, found in plates_by.items()
            if len(found) > 1}


def destinations(labels: Sequence[str], plate_format: int) -> Dict[str, str]:
    """``{construct label: destination well}``. One reaction per construct, derived once.

    **Takes labels, not ``built``, because there were two of these.** The order-time
    feasibility check has construct objects and a worksheet has a table, so each grew its
    own copy -- and they answered differently on a duplicate label, one keeping the last and
    one de-duplicating first. Two derivations of one fact is what this module keeps warning
    about; the argument does not weaken because the two callers hold different shapes. The
    shape they share is a list of labels in plate order.

    Over capacity raises rather than truncating. ``zip`` stopped at the last well and left
    the remaining constructs with no destination at all -- a worksheet that is simply
    short, which reads as a plate someone chose not to fill.

    ``plate_format`` is passed rather than read from a module constant. It was
    ``DESTINATION_FORMAT = 96`` sitting beside a ``destination_plate.type`` in the config,
    and the constant won: a config naming a 384-well reaction plate still refused the 97th
    construct. Every caller has a ``PlateLayout``, which derives it from the policy's plate
    type -- ``layout.destination_format``.
    """
    names = wells(plate_format)
    labels = list(labels)
    if len(labels) > len(names):
        raise ValueError(
            f"{len(labels)} constructs need {len(labels)} assembly reactions, and a "
            f"{plate_format}-well destination plate holds {len(names)}. Split the "
            f"order; nothing here may quietly leave the remainder unplaced.")
    # After the capacity refusal, which is the coarser fact. Two items under one label would
    # `zip` to two wells and then collapse to whichever came last, so one of them silently
    # loses its reaction while the plate still looks full. `order.worksheet.destinations`
    # de-duplicates first and would answer differently -- the same fact from the other side.
    duplicated = sorted({label for label in labels if labels.count(label) > 1})
    if duplicated:
        raise ValueError(
            f"{len(duplicated)} construct label(s) appear more than once in this order, e.g. "
            f"{duplicated[:3]}. A label names one reaction and one destination well; two "
            f"items sharing one would leave a reaction unassigned and nothing would say so.")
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
             vector_by_label: Mapping[str, str], policy: EchoPolicy,
             enzyme_by_vector: Mapping[str, str], *,
             destination_plate: str, source_names: Mapping[int, str],
             concentrations: Optional[Mapping[str, float]] = None,
             occupied: Sequence["echo_mod.SourceWell"] = (),
             overwrite_reagent_wells: bool = False) -> List[Dict[str, Any]]:
    """The whole picklist, eBlock rows then master-mix rows. See ``picklist_parts``."""
    inserts, mix, _ = picklist_parts(placements, destinations_by_label, vector_by_label,
                                     policy, enzyme_by_vector,
                                     destination_plate=destination_plate,
                                     source_names=source_names,
                                     concentrations=concentrations, occupied=occupied,
                                     overwrite_reagent_wells=overwrite_reagent_wells)
    return inserts + mix


def picklist_parts(placements: Sequence[Placement],
                   destinations_by_label: Mapping[str, str],
                   vector_by_label: Mapping[str, str], policy: EchoPolicy,
                   enzyme_by_vector: Mapping[str, str], *,
                   destination_plate: str, source_names: Mapping[int, str],
                   concentrations: Optional[Mapping[str, float]] = None,
                   occupied: Sequence["echo_mod.SourceWell"] = (),
                   overwrite_reagent_wells: bool = False,
                   ) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]], "echo_mod.MixPlan"]:
    """**The** ECHO picklist: every eBlock transfer, then every master-mix transfer.

    One function, because there is one file, and both ``write_order`` and ``relayout.emit``
    go through it. Its arguments are the *table's* vocabulary -- placements and two
    mappings -- rather than ``built``, because a relayout holds a DataFrame and no construct
    objects; ``echo_transfers`` adapts from ``built``.

    **One picklist, not two, though the lab's protocol reads like two.** It numbers two
    transfer steps and centrifuges "ECHO plates (MM and eBlocks)", but the mix sits in row P
    of the same synthesised plate and the lab's own run listed all 288 transfers in one
    file. A second file would have the bench load a plate that does not exist.

    ``source_names`` maps a plate number to the name the picklist calls it, and is a
    parameter because the vendor renames plates: an order proposes
    ``<stamp>_<order>.<plate>_<species>_<enzyme>``, the shared sheet assigns its own label,
    and only the caller knows which it holds.

    ``concentrations`` maps a source well to its measured ng/uL, falling back to
    ``policy.eblock_stock_ng_ul``. A worksheet passes the delivered platemap's per-tube
    yields divided by ``policy.resuspension_ul``; an order-time feasibility check has no
    platemap and gets the assumption.

    ``enzyme_by_vector`` maps each backbone code to the assembly enzyme it is cut with --
    ``configs/order/vectors.yaml``'s own ``enzyme:``. It is required and has no fallback: the
    mix is made per backbone and dosing every one of them BsaI, which is what a pinned
    ``bsai_u_per_ul_rxn`` did, gives a SapI backbone an enzyme that cannot cut its vector.

    ``occupied`` is every well of the SOURCE PLATES that holds something, ours or anyone
    else's, and it exists because a delivered plate is shared -- 272 tubes on the r09 plate
    against our 83. It is unioned with our own placements and reaches ``echo.mix_plan``,
    which walks the reagent row past whatever is in the way. Passing nothing means "nothing
    else is on these plates", which is true of an order-time check and of no real plate.
    """
    measured = dict(concentrations or {})
    names = {int(k): str(v) for k, v in source_names.items()}

    def at(placement: Placement) -> echo_mod.SourceWell:
        return source_well_of(placement, names)

    by_construct: Dict[str, List[Placement]] = {}
    for placement in placements:
        by_construct.setdefault(placement.construct, []).append(placement)

    # A construct's fragments must be on ONE plate, because one reaction draws them all
    # together in one pass and its mix comes from the reagent row of that same plate. This
    # replaces a blanket refusal of a second source plate -- which was never a physical
    # constraint, only the reagent row having been assigned once for the whole order.
    split = {label: sorted({at(p).plate for p in group}) for label, group in by_construct.items()}
    split = {label: found for label, found in split.items() if len(found) > 1}
    if split:
        raise ValueError(
            f"{len(split)} construct(s) draw fragments from more than one source plate, and "
            f"one reaction takes them all in one pass -- the destination well would be "
            f"partly filled, cycle anyway and give colonies. First: {sorted(split)[:3]}")
    plate_of = {label: at(group[0]).plate for label, group in by_construct.items()}

    rows: List[Dict[str, Any]] = []
    insert_nl: Dict[str, float] = {}
    for label in destinations_by_label:
        for placement in by_construct.get(label, []):
            where = at(placement)
            ng_per_ul = measured.get(where, policy.eblock_stock_ng_ul)
            volume = policy.insert_nl(len(placement.sequence), ng_per_ul)
            insert_nl[label] = insert_nl.get(label, 0.0) + volume
            rows.append({
                SOURCE_PLATE: where.plate,
                SOURCE_WELL: where.well,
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
    #
    # The target is ONE number across every plate, not one per plate: it is what makes the
    # mix draw a single constant, and two plates dosed to two targets would need two mixes
    # of different composition for one backbone.
    target = echo_mod.pad_target_nl(insert_nl)
    pads = {label: echo_mod.pad_nl(insert_nl[label], target) for label in insert_nl}
    # **Through `pads`, not a dict of the target repeated.** The check exists to catch a
    # padding bug, and `{label: target for label in insert_nl}` is constant by
    # construction -- it could only ever prove that this line had been written that way.
    # Summing the two quantities the water rows are actually emitted from puts `pad_nl` on
    # the path, so a pad that does not close the gap is refused here rather than surviving
    # to `verify_picklist`'s reaction-total check on the far side of the row emitter.
    padded = {label: insert_nl[label] + pads[label] for label in insert_nl}
    mix_draw = policy.mm_nl(target)

    # Reagent wells, per plate, INCLUDING the split of any mix too large for one well.
    plan = echo_mod.mix_plan(served, mix_draw, pads, policy, enzyme_by_vector,
                             taken=list(occupied) + [at(p) for p in placements],
                             plate_of={label: plate_of[label] for label in served},
                             overwrite_reagent_wells=overwrite_reagent_wells)

    for label in destinations_by_label:
        if pads.get(label, 0.0) <= 0:
            continue                      # the construct that set the target needs none
        water = plan.water_well_for[plate_of[label]]
        rows.append({
            SOURCE_PLATE: water.plate,
            SOURCE_WELL: water.well,
            DESTINATION_PLATE: destination_plate,
            DESTINATION_WELL: destinations_by_label[label],
            TRANSFER_VOLUME: pads[label],
        })

    # Kept as a check rather than deleted: it is what would catch a padding bug, and it is
    # the invariant the whole scheme rests on.
    echo_mod.check_mix_is_coherent(served, padded)
    mix = []
    for label in destinations_by_label:
        if label not in served or not by_construct.get(label):
            continue
        where = plan.mix_well_for[label]
        mix.append({
            SOURCE_PLATE: where.plate,
            SOURCE_WELL: where.well,
            DESTINATION_PLATE: destination_plate,
            DESTINATION_WELL: destinations_by_label[label],
            TRANSFER_VOLUME: mix_draw,
        })

    # On the EMITTED rows, not on the arithmetic that made them -- the volumes are already
    # right by construction, and construction is what changes. See `echo.verify_picklist`.
    echo_mod.verify_picklist(
        rows + mix, plan,
        {label: len(group) for label, group in by_construct.items()},
        {label: well for label, well in destinations_by_label.items() if label in served},
        policy, source_plate=SOURCE_PLATE, source_well=SOURCE_WELL,
        destination_well=DESTINATION_WELL, transfer_volume=TRANSFER_VOLUME)
    return rows, mix, plan


def source_well_of(placement: Placement,
                   source_names: Optional[Mapping[int, str]] = None) -> echo_mod.SourceWell:
    """A placement's address as the instrument reads it. **One resolution, not two.**

    ``plate_name`` where the placement has one -- it does once the DNA has shipped -- and
    otherwise the name the caller proposed for that plate index. Both callers that dose a
    plate go through this: ``picklist_parts`` computes the transfers and ``pad_target_for``
    computes the padded insert the instructions print, and a concentration looked up under
    two different keys is a mix volume in the document that disagrees with the picklist
    beside it. That is exactly the shape of defect this package keeps finding: two
    derivations of one fact, both well-formed.

    A plate index with no name is a refusal, not a blank: an unnamed plate reaches the ECHO
    as an empty ``Source Plate Name`` and matches nothing on the deck.
    """
    if placement.plate_name:
        return echo_mod.SourceWell(placement.plate_name, placement.well)
    names = dict(source_names or {})
    if placement.plate not in names:
        raise ValueError(
            f"placement {placement.construct} fragment {placement.fragment_index} is on "
            f"plate index {placement.plate} and nothing names that plate. An ECHO matches "
            f"`Source Plate Name` as a string; an unnamed plate matches nothing on the deck.")
    return echo_mod.SourceWell(str(names[placement.plate]), placement.well)


def pad_target_for(placements: Sequence[Placement], policy: EchoPolicy,
                   concentrations: Optional[Mapping[str, float]] = None,
                   source_names: Optional[Mapping[int, str]] = None) -> float:
    """The plate's padded insert volume, derived the same way ``picklist_parts`` derives it.

    A second caller needs this number to print the mix volume, and re-deriving it inline
    would be two answers to one question -- the failure this module keeps warning about.
    That extends to how a tube is ADDRESSED: both go through ``source_well_of``, so a
    measured concentration cannot be found by one and missed by the other.
    """
    measured = dict(concentrations or {})
    totals: Dict[str, float] = {}
    for placement in placements:
        where = source_well_of(placement, source_names)
        ng = measured.get(where, policy.eblock_stock_ng_ul)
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
        placements, destinations([item.construct.label for item in built],
                                 layout.destination_format),
        vectors_by_label(built), policy, enzymes_by_vector(built),
        destination_plate=layout.destination_plate,
        source_names=source_names_for(built, placements, order_name, species, enzyme, stamp),
        concentrations=concentrations)
    return inserts


def vectors_by_label(built: Sequence) -> Dict[str, str]:
    """``{construct label: vector code}``, the mapping ``picklist`` chooses each mix from."""
    return {item.construct.label: item.vector.code for item in built}


def enzymes_by_vector(built: Sequence) -> Dict[str, str]:
    """``{vector code: assembly enzyme}``, straight off the vector table.

    Read from the same ``Vector`` objects ``build`` digested with, so the enzyme in the mix
    and the enzyme the eBlocks were designed for cannot be different ones. A worksheet holds
    a table rather than these objects and looks the same fact up in the vector table it
    loads; both end at ``vectors.yaml``'s ``enzyme:``, which is the only place it is said.
    """
    return {item.vector.code: item.vector.enzyme for item in built}


def source_plate_name(stamp: str, order_name: str, plate: int, species: str,
                      enzyme: str) -> str:
    """``<date>_<order>.<plate>_<species>_<enzyme>``, the lab's existing convention."""
    return f"{stamp}_{order_name}.{plate}_{species}_{enzyme}"

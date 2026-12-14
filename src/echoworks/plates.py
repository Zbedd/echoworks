"""Where each tube sits, which wells feed which reaction, and the picklist that says so.

Two coordinate systems meet here and they are not the same one. A **source** well is where
a synthesised fragment physically is; a **destination** well is one assembly reaction. With
two to four fragments per construct that distinction stops being cosmetic, and what breaks
when it is lost is silent -- every fragment gets a well, every transfer is written, and the
reaction in each destination well is missing pieces.

**One destination well per CONSTRUCT, because one construct is one reaction.** Destination
wells are never shared. Source wells are shared freely wherever the DNA is identical, which
is what keeps "paid for once" from becoming "assembled once" -- but the sharing is decided
before this module sees anything: it is handed placements that already name their wells.

**How much of each thing moves is not decided here either.** This module says where things
sit and which well feeds which reaction; ``echoworks.echo`` says how many nanolitres.
``picklist_parts`` is the one place the two meet, and it is the function both front doors
go through -- so a picklist built from a spreadsheet cannot be built to a different rule
than one built from an order.

**What deliberately is NOT here: how a layout is CHOSEN.** ``lay_out`` -- walking a build
and assigning wells to fragments, deduplicating identical DNA, naming each tube for the
vendor -- lives in ``protease_redesign.order.plates``, because it needs a build, an order
name and the 30-character vendor naming rule, none of which this package knows about. That
split is not tidiness: ``lay_out`` is the only thing in the original module that reached
``order.naming``, and ``order.naming`` reaches ``protease_redesign.io``. Leaving it here
would put the whole repo behind an import of this package.
"""


from __future__ import annotations

import hashlib
import json
import string
from dataclasses import dataclass, replace
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

from . import echo as echo_mod
from .echo import EchoPolicy

#: Rows and columns per format. Row-major fill (A1, A2, ... A12, B1) matches what the
#: lab's script produces, so a plate laid out here can be read by someone used to those.
FORMATS: Dict[int, Tuple[int, int]] = {96: (8, 12), 384: (16, 24)}

#: **How many wells a plate TYPE has. The one place a plate's name becomes its geometry.**
#:
#: A plate had two representations and nothing reconciled them: `plate_format: 384` in
#: a separate layout config, an integer that decided how many source wells
#: `lay_out` allocated, and `source_plate.type: 384PP` in the config, a
#: string that carried the working volumes and the ECHO calibration. Set the first to 96
#: and leave the second and the order laid its eBlocks out across 96 wells while the
#: reagents went to `P1` -- a well that does not exist on a 96-well plate, on a plate the
#: instrument was told was a 384PP. Every check passed.
#:
#: A data file's schema is knowledge and belongs in code rather than config, and the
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
    # may repeat: on a real plate one well name was given to two different backbones, one
    # tagged at the C terminus and one at the N terminus. Two plasmids cannot share a well,
    # both took the same terminal overhangs so the wrong one still assembles, and the only
    # symptom is a tag on the wrong end of half the plate. It is gone because the vector is IN THE MASTER MIX -- it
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
        # same run -- the test any lock owes: feed it back in and get the same run.
        # `plate_format` and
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

    An ECHO addresses one source plate at a time, so a construct whose pieces straddle
    plates cannot be filled in a single run. Whether that is a fault depends on where the
    placements came from, which is why this reports rather than refuses:

    * **At order time it is a layout bug.** The plates are a proposal nobody has made yet,
      so a straddle means ``lay_out`` scattered a construct across plates it did not have
      to -- deduplication makes that reachable, since a shared fragment is placed at its
      first use, which may be plates away from where a later construct's own fragments
      land. The fix is a bigger plate or a split order, and both are the caller's decision.
    * **On plates that physically exist it is a plate swap**, and an ordinary one: the
      destination plate stays on the deck while the source plate is changed. That is what
      ``picklist_parts``' ``pass_order`` expresses, and it is the only thing that makes a
      straddle safe -- see the mix-lands-last rule there.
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


def transfer_digest(rows: Sequence[Mapping[str, Any]]) -> str:
    """Bind the verified transfers to the lock, independent of CSV order and pass splits.

    Equal well totals can conceal swapped sources or compensating edits. Keep repeated
    rows and both plate names, while accepting equivalent well and number spellings.
    """
    records = sorted((row[SOURCE_PLATE], echo_mod.well_name(row[SOURCE_WELL]),
                      row[DESTINATION_PLATE], echo_mod.well_name(row[DESTINATION_WELL]),
                      float(row[TRANSFER_VOLUME])) for row in rows)
    encoded = json.dumps(records, separators=(",", ":"), allow_nan=False)
    return hashlib.sha256(encoded.encode()).hexdigest()


def _measurements(concentrations):
    """Direct callers must not lose measured stock to an A01/A1 spelling difference."""
    measured = {}
    for (plate, well), value in (concentrations or {}).items():
        address = echo_mod.SourceWell(plate, echo_mod.well_name(well))
        if address in measured:
            raise ValueError(f"{address}: duplicate concentration for one source well")
        measured[address] = value
    return measured


def picklist(placements: Sequence[Placement], destinations_by_label: Mapping[str, str],
             vector_by_label: Mapping[str, str], policy: EchoPolicy,
             enzyme_by_vector: Mapping[str, str], *,
             destination_plate: str, source_names: Mapping[int, str],
             concentrations: Optional[Mapping[echo_mod.SourceWell, float]] = None,
             occupied: Sequence["echo_mod.SourceWell"] = (),
             overwrite_reagent_wells: bool = False,
             pass_order: Sequence[str] = ()) -> List[Dict[str, Any]]:
    """The whole picklist, eBlock rows then master-mix rows. See ``picklist_parts``."""
    inserts, mix, _ = picklist_parts(placements, destinations_by_label, vector_by_label,
                                     policy, enzyme_by_vector,
                                     destination_plate=destination_plate,
                                     source_names=source_names,
                                     concentrations=concentrations, occupied=occupied,
                                     overwrite_reagent_wells=overwrite_reagent_wells,
                                     pass_order=pass_order)
    return inserts + mix


def picklist_parts(placements: Sequence[Placement],
                   destinations_by_label: Mapping[str, str],
                   vector_by_label: Mapping[str, str], policy: EchoPolicy,
                   enzyme_by_vector: Mapping[str, str], *,
                   destination_plate: str, source_names: Mapping[int, str],
                   concentrations: Optional[Mapping[echo_mod.SourceWell, float]] = None,
                   occupied: Sequence["echo_mod.SourceWell"] = (),
                   overwrite_reagent_wells: bool = False,
                   pass_order: Sequence[str] = (),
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
    ``backbones.<code>.enzyme``. It is required and has no fallback: the
    mix is made per backbone and dosing every one of them BsaI, which is what a pinned
    ``bsai_u_per_ul_rxn`` did, gives a SapI backbone an enzyme that cannot cut its vector.

    ``occupied`` is every well of the SOURCE PLATES that holds something, ours or anyone
    else's, and it exists because a delivered plate is shared -- 272 tubes on the r09 plate
    against our 83. It is unioned with our own placements and reaches ``echo.mix_plan``,
    which walks the reagent row past whatever is in the way. Passing nothing means "nothing
    else is on these plates", which is true of an order-time check and of no real plate.

    ``pass_order`` names the source plates in the order the bench mounts them, and is what
    lets a construct draw fragments from more than one. **Without it a straddling construct
    is refused**, and that is the right answer wherever the plates are a proposal: at order
    time nobody has mounted anything, so a straddle is ``lay_out`` having scattered a
    construct rather than a plate swap somebody intends. Declaring the order is the caller
    saying these plates physically exist and this is the sequence they go on the deck --
    it is never inferred, because nothing in a set of placements says which plate is first
    and the answer decides where every master mix lands.

    **The mix and the water are drawn on the LAST pass a construct's fragments appear in.**
    That is the whole safety argument for filling a well across two runs. A reaction that
    never receives its later pass then has no enzyme, no ligase and no backbone: it cannot
    cut, cannot ligate and gives no colonies, so an interrupted run leaves dead wells rather
    than the partly-filled-but-still-cycling well that a straddle is otherwise refused for.
    Put the mix on the first pass instead and the failure becomes invisible again -- a well
    short of one fragment assembles what it has and grows.

    It follows that a mix well serves reactions from several passes and is loaded once,
    before the first of them. The recipe is unchanged: what a well holds is decided by the
    backbone and the draw count, not by which run empties it.
    """
    measured = _measurements(concentrations)
    names = {int(k): str(v) for k, v in source_names.items()}

    def at(placement: Placement) -> echo_mod.SourceWell:
        return source_well_of(placement, names)

    by_construct: Dict[str, List[Placement]] = {}
    for placement in placements:
        by_construct.setdefault(placement.construct, []).append(placement)

    # WHICH PLATE EACH REACTION DRAWS ITS MIX FROM, and it is the one decision `pass_order`
    # exists to make. Without a declared order a construct's fragments must be on ONE plate,
    # because one reaction draws them all in one pass and its mix comes from the reagent row
    # of that same plate. (That refusal already replaced a blanket ban on a second source
    # plate, which was never physical -- only the reagent row having been assigned once for
    # the whole order.)
    plates_of = {label: [at(p).plate for p in group]
                 for label, group in by_construct.items()}
    split = {label: sorted(set(found)) for label, found in plates_of.items()}
    split = {label: found for label, found in split.items() if len(found) > 1}
    if split and not pass_order:
        raise ValueError(
            f"{len(split)} construct(s) draw fragments from more than one source plate, and "
            f"one reaction takes them all in one pass -- the destination well would be "
            f"partly filled, cycle anyway and give colonies. Pass `pass_order` to fill it "
            f"across a plate swap instead, naming the plates in the order the bench mounts "
            f"them. First: {sorted(split)[:3]}")

    if pass_order:
        rank = rank_passes([p for found in plates_of.values() for p in found], pass_order)
        # **LAST, not first.** See the docstring: the mix is what makes a well able to
        # cycle, so putting it on the final pass is what makes an interrupted run leave dead
        # wells instead of short ones that still give colonies.
        plate_of = {label: max(found, key=lambda name: rank[name])
                    for label, found in plates_of.items()}
    else:
        plate_of = {label: found[0] for label, found in plates_of.items()}

    rows: List[Dict[str, Any]] = []
    insert_nl: Dict[str, float] = {}
    nonmix: Dict[str, List[Tuple[echo_mod.SourceWell, float]]] = {}
    for label in destinations_by_label:
        for placement in by_construct.get(label, []):
            where = at(placement)
            ng_per_ul = measured.get(where, policy.eblock_stock_ng_ul)
            volume = policy.insert_nl(len(placement.sequence), ng_per_ul)
            insert_nl[label] = insert_nl.get(label, 0.0) + volume
            nonmix.setdefault(label, []).append((where, volume))
            rows.append({
                SOURCE_PLATE: where.plate,
                SOURCE_WELL: where.well,
                DESTINATION_PLATE: destination_plate,
                DESTINATION_WELL: destinations_by_label[label],
                TRANSFER_VOLUME: volume,
            })

    served = {label: code for label, code in vector_by_label.items() if label in insert_nl}

    # Legacy plates use one padding target across all backbones. With overflow
    # enabled, choose a size per reaction before padding within each formulation.
    # Both paths keep the insert transfers already emitted above.
    volumes, draws = {}, {}
    if policy.overflow_reaction_ul is None:
        target = echo_mod.pad_target_nl(insert_nl)
        pads = {label: echo_mod.pad_nl(amount, target) for label, amount in insert_nl.items()}
        mix_draw = policy.mm_nl(target)
    else:
        volumes, draws, pads = echo_mod.resolve_reactions(
            insert_nl, served, policy, enzyme_by_vector)
        mix_draw = None
    # **Through `pads`, not a dict of the target repeated.** The check exists to catch a
    # padding bug, and `{label: target for label in insert_nl}` is constant by
    # construction -- it could only ever prove that this line had been written that way.
    # Summing the two quantities the water rows are actually emitted from puts `pad_nl` on
    # the path, so a pad that does not close the gap is refused here rather than surviving
    # to `verify_picklist`'s reaction-total check on the far side of the row emitter.
    padded = {label: insert_nl[label] + pads[label] for label in insert_nl}
    # Reagent wells, per plate, INCLUDING the split of any mix too large for one well.
    plan = echo_mod.mix_plan(served, mix_draw, pads, policy, enzyme_by_vector,
                             taken=list(occupied) + [at(p) for p in placements],
                             plate_of={label: plate_of[label] for label in served},
                             overwrite_reagent_wells=overwrite_reagent_wells,
                             reaction_ul_by_label=volumes, mix_nl_by_label=draws)

    for label in destinations_by_label:
        if pads.get(label, 0.0) <= 0:
            continue                      # the construct that set the target needs none
        water = plan.water_well_for[plate_of[label]]
        nonmix[label].append((water, pads[label]))
        rows.append({
            SOURCE_PLATE: water.plate,
            SOURCE_WELL: water.well,
            DESTINATION_PLATE: destination_plate,
            DESTINATION_WELL: destinations_by_label[label],
            TRANSFER_VOLUME: pads[label],
        })

    # Kept as a check rather than deleted: it is what would catch a padding bug, and it is
    # the invariant the whole scheme rests on.
    echo_mod.check_mix_is_coherent(served, padded, reaction_ul_by_label=volumes)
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
            TRANSFER_VOLUME: draws.get(label, mix_draw),
        })

    # On the EMITTED rows, not on the arithmetic that made them -- the volumes are already
    # right by construction, and construction is what changes. See `echo.verify_picklist`.
    plan = replace(plan, destination_plate=destination_plate,
                   nonmix_by_label={label: tuple(items) for label, items in nonmix.items()})
    # Legacy callers may pass a larger layout. Per-well plans must account
    # for the entire requested mapping, including a label missing all its rows.
    checked = destinations_by_label if volumes else {
        label: well for label, well in destinations_by_label.items() if label in served}
    echo_mod.verify_picklist(
        rows + mix, plan,
        {label: len(group) for label, group in by_construct.items()},
        checked, policy, source_plate=SOURCE_PLATE, source_well=SOURCE_WELL,
        destination_plate=DESTINATION_PLATE, destination_well=DESTINATION_WELL,
        transfer_volume=TRANSFER_VOLUME,
        # Which turns its check 4 from "one source plate per reaction" into "the mix lands
        # on the last pass". The rule is already true by construction from `plate_of`
        # above; it is re-checked on the emitted rows because construction is what changes.
        pass_order=pass_order)
    return rows, mix, plan


def rank_passes(in_use: Sequence[str], pass_order: Sequence[str]) -> Dict[str, int]:
    """``{source plate: which pass it is mounted on}``, or refuse.

    **One derivation, because two callers need it and they must not disagree.** ``Job``
    checks a plate before anything is dosed and ``picklist_parts`` decides where each mix
    is drawn; if one accepted a pass order the other rejected, a plate would pass its
    refusals and then be built to a rule nobody declared.

    A typo is not cosmetic here. An unnamed plate has no rank, so "last pass" would fall
    back to whatever order a set happened to iterate in, and a master mix would be drawn
    on a plate the run has already finished with -- reagents into a well that is no longer
    on the deck, which is a reaction with no enzyme and a picklist that still looks right.
    """
    used = sorted(set(in_use))
    if len(set(pass_order)) != len(pass_order):
        raise ValueError("the pass order names a source plate more than once")
    rank = {name: i for i, name in enumerate(pass_order)}
    unranked = [name for name in used if name not in rank]
    if unranked:
        raise ValueError(
            f"the pass order does not say when {unranked} goes on the deck, and it holds "
            f"fragments this plate draws. Every source plate in use must be named, because "
            f"the order is what decides which pass each master mix is drawn on.")
    idle = [name for name in pass_order if name not in set(used)]
    if idle:
        raise ValueError(
            f"the pass order names {idle}, which no fragment on this plate is drawn from. "
            f"A plate nobody draws from is a run somebody would mount for nothing, and more "
            f"likely a misspelled plate name -- in use: {used}.")
    return {name: rank[name] for name in used}


@dataclass(frozen=True)
class PassStep:
    """One source plate on the deck, and what running it does.

    Derived from the emitted picklist rather than from the plan, and derived ONCE: the
    cloning instructions and the per-pass picklist files both describe the same sequence of
    runs, and two derivations of one sequence is how a bench comes to hold two documents
    that disagree about which plate goes on first.
    """

    #: The source plate's name, as the instrument matches it against the deck.
    plate: str
    #: Every transfer drawn from this plate, reagents included.
    transfers: int
    #: Destination wells this pass puts anything into.
    reactions: int
    #: Whether the reagent wells drawn on this pass are on this plate. A pass that loads
    #: none is fragments only, and its destination wells cannot cycle until a later one.
    loads_reagents: bool


def passes(rows: Sequence[Mapping[str, Any]], plan,
           pass_order: Sequence[str]) -> List[PassStep]:
    """The runs this picklist is, in the order the bench mounts the plates.

    One pass per source plate. A single-plate picklist is one pass and reads as the
    ordinary case it is; the list is what the instructions render and what splits the
    picklist into the files the instrument eats, one source plate at a time.
    """
    mix_wells = {str(well.at) for well in plan.wells}
    out: List[PassStep] = []
    for name in pass_order:
        mine = [r for r in rows if str(r[SOURCE_PLATE]) == name]
        out.append(PassStep(
            plate=name, transfers=len(mine),
            reactions=len({str(r[DESTINATION_WELL]) for r in mine}),
            loads_reagents=any(f"{r[SOURCE_PLATE]}:{r[SOURCE_WELL]}" in mix_wells
                               for r in mine)))
    return out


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
    well = echo_mod.well_name(placement.well)
    if placement.plate_name:
        return echo_mod.SourceWell(placement.plate_name, well)
    names = dict(source_names or {})
    if placement.plate not in names:
        raise ValueError(
            f"placement {placement.construct} fragment {placement.fragment_index} is on "
            f"plate index {placement.plate} and nothing names that plate. An ECHO matches "
            f"`Source Plate Name` as a string; an unnamed plate matches nothing on the deck.")
    return echo_mod.SourceWell(str(names[placement.plate]), well)


def pad_target_for(placements: Sequence[Placement], policy: EchoPolicy,
                   concentrations: Optional[Mapping[echo_mod.SourceWell, float]] = None,
                   source_names: Optional[Mapping[int, str]] = None) -> float:
    """The plate-wide padding target used by fixed-volume runs.

    For plans with overflow enabled, use ``MixPlan.mix_nl_by_label`` instead.
    A plate-wide target cannot represent several simultaneous formulations.
    """
    measured = _measurements(concentrations)
    totals: Dict[str, float] = {}
    for placement in placements:
        where = source_well_of(placement, source_names)
        ng = measured.get(where, policy.eblock_stock_ng_ul)
        totals[placement.construct] = totals.get(placement.construct, 0.0) + \
            policy.insert_nl(len(placement.sequence), ng)
    return echo_mod.pad_target_nl(totals)

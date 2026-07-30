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

The insert volume is split across a construct's fragments rather than repeated per
fragment. Repeating it is the easy mistake and it is invisible on the ECHO worksheet: a
four-fragment construct would receive four times the intended DNA in a fixed-volume
reaction, diluting the vector below where it ligates.
"""

from __future__ import annotations

import string
from dataclasses import dataclass
from typing import Any, Dict, List, Mapping, Sequence, Tuple

#: Rows and columns per format. Row-major fill (A1, A2, ... A12, B1) matches what the
#: lab's script produces, so a plate laid out here can be read by someone used to those.
FORMATS: Dict[int, Tuple[int, int]] = {96: (8, 12), 384: (16, 24)}


@dataclass(frozen=True)
class PlateLayout:
    """How an order is laid out and transferred. Every number a person would argue about."""

    plate_format: int
    insert_volume_nl: float
    vector_volume_nl: float
    vector_well: str
    destination_plate: str
    dedupe: bool

    @classmethod
    def from_mapping(cls, entry: Mapping[str, Any]) -> "PlateLayout":
        required = ("plate_format", "insert_volume_nl", "vector_volume_nl", "vector_well",
                    "destination_plate", "dedupe")
        missing = sorted(set(required) - set(entry))
        if missing:
            raise ValueError(f"plate layout is missing {missing}")
        plate_format = int(entry["plate_format"])
        if plate_format not in FORMATS:
            raise ValueError(f"plate format {plate_format} is not one of {sorted(FORMATS)}")
        return cls(plate_format=plate_format,
                   insert_volume_nl=float(entry["insert_volume_nl"]),
                   vector_volume_nl=float(entry["vector_volume_nl"]),
                   vector_well=str(entry["vector_well"]),
                   destination_plate=str(entry["destination_plate"]),
                   dedupe=bool(entry["dedupe"]))

    def to_params(self) -> Dict[str, Any]:
        return {"plate_format": self.plate_format,
                "insert_volume_nl": self.insert_volume_nl,
                "vector_volume_nl": self.vector_volume_nl,
                "vector_well": self.vector_well,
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


def echo_transfers(placements: Sequence[Placement], built: Sequence, order_name: str,
                   species: str, enzyme: str, layout: PlateLayout,
                   stamp: str) -> List[Dict[str, Any]]:
    """ECHO worksheet rows: every fragment of a construct into that construct's one well.

    The vector is transferred from a fixed well (``vector_well``) that the ECHO operator
    loads by hand; it is not part of the synthesised plate, which is why it has a name
    rather than a coordinate on it.
    """
    destinations_by_label = destinations(built)
    by_construct: Dict[str, List[Placement]] = {}
    for placement in placements:
        by_construct.setdefault(placement.construct, []).append(placement)

    rows: List[Dict[str, Any]] = []
    for item in built:
        label = item.construct.label
        group = by_construct.get(label, [])
        if not group:
            continue
        share = layout.insert_volume_nl / len(group)
        for placement in group:
            rows.append({
                "Source Plate Name": source_plate_name(stamp, order_name, placement.plate,
                                                       species, enzyme),
                "Source Well": placement.well,
                "Destination Plate Name": layout.destination_plate,
                "Destination Well": destinations_by_label[label],
                "Transfer Volume": share,
            })
        rows.append({
            "Source Plate Name": source_plate_name(stamp, order_name, group[0].plate,
                                                   species, enzyme),
            "Source Well": layout.vector_well,
            "Destination Plate Name": layout.destination_plate,
            "Destination Well": destinations_by_label[label],
            "Transfer Volume": layout.vector_volume_nl,
        })
    return rows


def source_plate_name(stamp: str, order_name: str, plate: int, species: str,
                      enzyme: str) -> str:
    """``<date>_<order>.<plate>_<species>_<enzyme>``, the lab's existing convention."""
    return f"{stamp}_{order_name}.{plate}_{species}_{enzyme}"

"""How much of each thing the ECHO moves, and where the backbone actually comes from.

Two decisions live here, and both were previously made -- wrongly -- inside
``plates.echo_transfers``.

**Dosing is molar, not a volume split.** The old writer fixed a total insert volume per
construct and divided it by the fragment count. That is wrong twice. It doses a 300 bp
eBlock and a 1476 bp eBlock with the same number of MOLECULES only by accident, when what
a ligation cares about is ends; and a fixed total divided by a fragment count is not
generally a whole number of droplets -- 950/3 is 316.67 nL, which no ECHO can dispense.
Dose each fragment to ``insert_fmol`` and snap the result, and both problems are gone by
construction rather than by choosing a divisible total.

**The vector is in the master mix.** It is not transferred from a hand-loaded well of its
own. ``PlateLayout.vector_wells`` modelled the well as an *attribute of a vector*, which
may repeat freely -- and did: the r09 plate named well ``X`` for both LM0627 (C-terminal
SNAC-His) and LM1371 (N-terminal His), two different plasmids in one physical well. Both
take AGGA/TTCC ends, so the wrong one still assembles, expresses and purifies, with the
His run on the wrong terminus. Nothing caught it because every other check reasons from
the vector table and the plan, and none of them can see a pipetting instruction.

Here the mix is derived from the set of vectors the order actually names, and its wells
are allocated from that sorted set (``master_mix_wells``). There is no well name to type,
so there is nothing to type twice. That is the whole fix: the bad state is unrepresentable
rather than detected.

The constants are transcribed in ``configs/order/echo.yaml`` from the lab's ECHO calculator
(the "4 Fragments - 2 uL" sheet of the GGA calculations workbook, which is unpublished and
not in the repo). Read that file's comments before changing a number here; several sit
against instrument limits rather than preferences, and each carries the arithmetic that
reproduces the workbook's own cells so the transcription can be re-checked without it.

**What this module does not settle: how many mixes a plate needs.** ``mm_nl`` draws the
mix as the remainder to ``reaction_ul``, which is only coherent across constructs that draw
the same volume -- see ``check_mix_is_coherent`` and ``docs/TODO.md`` 11b.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Dict, List, Mapping, Sequence

#: The mix sits on the SAME source plate as the eBlocks, in the bottom row, and its
#: transfers are rows of the SAME picklist.
#:
#: This was got wrong once and the correction is worth recording. The protocol reads
#: "Centrifuge ECHO plates (MM and eBlocks)" and then names two transfer steps, which
#: reads as two plates; the lab's actual picklist has one `Source Plate Name` for all 288
#: rows, with eBlocks in rows A-H and the mix in P1/P2/P3. Two steps, one plate. Splitting
#: it into a second file would have had the bench load a plate that does not exist.
#:
#: Row P because it is as far from the row-major eBlock fill as a 384 gets: `lay_out`
#: fills A1..A24, B1.., so a plate would have to be nearly full before an eBlock reached
#: P, and `master_mix_wells` refuses the collision rather than trusting the gap.
MASTER_MIX_ROW = "P"

#: How many mix wells a plate may give up before the collision check has to think about
#: it. The lab's own run used three (P1-P3) for 96 reactions.
MASTER_MIX_MAX_WELLS = 6


@dataclass(frozen=True)
class EchoPolicy:
    """Acoustic transfer constants. Every number the instrument or the mix imposes.

    No field carries a default. A fallback here would be a default that never reaches a
    lock, and these are exactly the numbers whose absence is invisible: an order built
    against the wrong droplet size is a well-formed picklist that the instrument rounds.
    """

    droplet_nl: float
    fluid_calibration: str
    source_plate_type: str
    min_working_ul: float
    max_working_ul: float
    destination_plate_type: str
    #: Under ``dosing:`` rather than beside the plate type, because ``insert_fmol`` derives
    #: from it: changing the reaction volume changes the molar dose.
    reaction_ul: float
    da_per_bp: float
    end_correction_da: float
    #: Fmol of each fragment PER uL OF REACTION. `insert_fmol` derives from it.
    insert_fmol_per_ul_rxn: float
    #: Insert:vector molar ratio, the worksheet's "aim for 2 (2 Insert : 1 vector)".
    vector_ratio: float
    eblock_stock_ng_ul: float
    mm_total_ul: float
    #: The three components that do not depend on the backbone, kept separate rather than
    #: pre-summed so ``to_params`` can emit what ``from_mapping`` reads. The vector and the
    #: water are absent because both depend on the backbone -- see ``master_mix_recipe``.
    mm_buffer_10x_ul: float
    mm_bsai_hfv2_ul: float
    mm_t4_ligase_ul: float
    #: Recorded, never applied. Glycerol-bearing fluid transfers differently under acoustic
    #: dispensing than the aqueous calibration assumes, but the worksheet's correction table
    #: has ambiguous units (``configs/order/echo.yaml``), and a correction applied in the
    #: wrong unit is a volume error that looks like a volume.
    mm_glycerol_pct: float
    #: Catalogue numbers, stock activities and cycling steps, carried uninterpreted so a
    #: substituted lot or a changed incubation shows up in a lock. Only printed, never read
    #: by arithmetic.
    reagents: Mapping[str, Any] = field(default_factory=dict)
    cycling: Mapping[str, Any] = field(default_factory=dict)

    @property
    def mm_fixed_ul(self) -> float:
        """Buffer + BsaI + ligase. Derived, and kept out of ``to_params``: a sum emitted
        beside its own parts is a fourth number that can disagree with them."""
        return self.mm_buffer_10x_ul + self.mm_bsai_hfv2_ul + self.mm_t4_ligase_ul

    @classmethod
    def from_mapping(cls, entry: Mapping[str, Any]) -> "EchoPolicy":
        def block(name: str) -> Mapping[str, Any]:
            got = entry.get(name)
            if not isinstance(got, Mapping):
                raise ValueError(f"echo policy is missing the `{name}` block")
            return got

        instrument, source = block("instrument"), block("source_plate")
        destination, dosing = block("destination_plate"), block("dosing")
        mix = block("master_mix")
        policy = cls(
            droplet_nl=float(instrument["droplet_nl"]),
            fluid_calibration=str(instrument["fluid_calibration"]),
            source_plate_type=str(source["type"]),
            min_working_ul=float(source["min_working_ul"]),
            max_working_ul=float(source["max_working_ul"]),
            destination_plate_type=str(destination["type"]),
            reaction_ul=float(dosing["reaction_ul"]),
            da_per_bp=float(dosing["da_per_bp"]),
            end_correction_da=float(dosing["end_correction_da"]),
            insert_fmol_per_ul_rxn=float(dosing["insert_fmol_per_ul_rxn"]),
            vector_ratio=float(dosing["vector_ratio"]),
            eblock_stock_ng_ul=float(dosing["eblock_stock_ng_ul"]),
            mm_total_ul=float(mix["total_ul"]),
            mm_buffer_10x_ul=float(mix["buffer_10x_ul"]),
            mm_bsai_hfv2_ul=float(mix["bsai_hfv2_ul"]),
            mm_t4_ligase_ul=float(mix["t4_ligase_ul"]),
            mm_glycerol_pct=float(mix["glycerol_pct"]),
            reagents=dict(entry.get("reagents") or {}),
            cycling=dict(entry.get("cycling") or {}),
        )
        if policy.droplet_nl <= 0:
            raise ValueError("echo policy `droplet_nl` must be positive")
        if policy.mm_fixed_ul >= policy.mm_total_ul:
            raise ValueError(
                f"master mix components total {policy.mm_fixed_ul} uL before the vector, "
                f"which does not fit in `total_ul` {policy.mm_total_ul} uL")
        return policy

    def to_params(self) -> Dict[str, Any]:
        """The policy in the shape ``from_mapping`` reads.

        **Every key this class reads is emitted, and no key it derives is.**
        ``from_mapping(to_params())`` must return an equal policy -- that is the test
        CLAUDE.md ## Configs and locks sets, and an order whose lock fails it cannot be
        re-read by ``order.relayout``.
        """
        return {
            "instrument": {"droplet_nl": self.droplet_nl,
                           "fluid_calibration": self.fluid_calibration},
            "source_plate": {"type": self.source_plate_type,
                             "min_working_ul": self.min_working_ul,
                             "max_working_ul": self.max_working_ul},
            "destination_plate": {"type": self.destination_plate_type},
            "dosing": {"reaction_ul": self.reaction_ul,
                       "da_per_bp": self.da_per_bp,
                       "end_correction_da": self.end_correction_da,
                       "insert_fmol_per_ul_rxn": self.insert_fmol_per_ul_rxn,
                       "vector_ratio": self.vector_ratio,
                       "eblock_stock_ng_ul": self.eblock_stock_ng_ul},
            "master_mix": {"total_ul": self.mm_total_ul,
                           "buffer_10x_ul": self.mm_buffer_10x_ul,
                           "bsai_hfv2_ul": self.mm_bsai_hfv2_ul,
                           "t4_ligase_ul": self.mm_t4_ligase_ul,
                           "glycerol_pct": self.mm_glycerol_pct},
            "reagents": dict(self.reagents),
            "cycling": dict(self.cycling),
        }

    # -- dosing -------------------------------------------------------------------------

    def fmol_per_ul(self, bp: int, ng_per_ul: float) -> float:
        """Molar concentration of a linear duplex.

        ``da_per_bp`` is 617.96, not the round 650 -- the two differ by 5%, enough to move
        a volume across a droplet boundary.

        ``end_correction_da`` (36.04) is the mass of the two free ends a linear duplex has
        and a circular one does not, and it is here because it is in the lab's worksheet:
        ``(ng/uL * 1e-9) / (bp * 617.96 + 36.04) * 1e15``. On a 423 bp eBlock it moves the
        answer by 0.014%, which is nothing -- it is transcribed anyway because the point of
        this module is to compute what the bench computes, and a constant dropped for being
        small is a difference nobody can explain later.
        """
        if bp <= 0:
            raise ValueError(f"cannot dose a fragment of {bp} bp")
        if ng_per_ul <= 0:
            raise ValueError(f"cannot dose from a stock at {ng_per_ul} ng/uL")
        return ng_per_ul / (bp * self.da_per_bp + self.end_correction_da) * 1e6

    @property
    def insert_fmol(self) -> float:
        """Fmol of each fragment, derived from the reaction volume rather than pinned.

        The worksheet says ``=6*$B$12`` -- six fmol per uL of reaction, so a 2 uL reaction
        gets 12. Storing the 12 would be storing an answer: change the reaction volume and
        the concentration silently changes with it, which is the one thing a molar dose
        exists to hold constant.
        """
        return self.insert_fmol_per_ul_rxn * self.reaction_ul

    @property
    def vector_fmol(self) -> float:
        """Fmol of backbone, from the insert dose and the molar ratio (``=F4/F9``)."""
        return self.insert_fmol / self.vector_ratio

    def snap(self, nl: float) -> float:
        """Round to a whole number of droplets, refusing a transfer that rounds away.

        An ECHO ejects fixed droplets, so a volume that is not a multiple of ``droplet_nl``
        is either refused by the software or silently rounded. Rounding is the worse
        outcome and is why this is not left to the instrument: nothing downstream would
        record that the reaction got a different amount than the worksheet says.

        **Zero raises.** A short, concentrated fragment can dose below half a droplet, and
        a 0 nL row is a transfer the instrument performs successfully by doing nothing --
        an assembly silently missing a piece, which comes back as no colonies days later
        with no way to tell it from a bad ligation.
        """
        droplets = round(nl / self.droplet_nl)
        if droplets < 1:
            raise ValueError(
                f"{nl:.1f} nL is less than half a {self.droplet_nl:g} nL droplet, so it "
                f"would transfer as nothing. Dilute the stock or raise the fmol target.")
        return droplets * self.droplet_nl

    def insert_nl(self, bp: int, ng_per_ul: float) -> float:
        """Snapped volume delivering ``insert_fmol`` of one fragment."""
        return self.snap(self.insert_fmol / self.fmol_per_ul(bp, ng_per_ul) * 1000.0)

    def vector_ul(self, bp: int, ng_per_ul: float) -> float:
        """Unsnapped volume of backbone in one reaction's worth of mix.

        Not snapped, and that is not an oversight: this never becomes a transfer. It is a
        pipetted component of a bulk mix, and the mix is what gets snapped when it moves.
        """
        return self.vector_fmol / self.fmol_per_ul(bp, ng_per_ul)

    def mm_nl(self, insert_nl: float) -> float:
        """Master mix into one reaction: the remainder that makes it up to ``reaction_ul``.

        The worksheet defines water as ``B12 - SUM(buffer, enzymes, eBlock total)``, so the
        mix absorbs however much insert a construct needed and the reaction lands on its
        nominal volume.

        **Holding the total constant lets the enzyme dose float instead.** The mix has a
        fixed composition, so a construct drawing 1775 nL of it gets 2.03x the buffer, BsaI
        and ligase of one drawing 875. This is therefore only correct across constructs
        that draw the same volume, and one scalar cannot see them:
        ``check_mix_is_coherent`` enforces that over the whole plate and
        ``plates.picklist`` calls it before any of these numbers becomes a row.

        Raises rather than returning a negative when a construct's fragments alone overrun
        the reaction. Silently clamping would dose the buffer and enzymes to something
        nobody chose.
        """
        remainder = self.reaction_ul * 1000.0 - insert_nl
        if remainder <= 0:
            raise ValueError(
                f"a construct needs {insert_nl:.0f} nL of insert, which is already the "
                f"whole {self.reaction_ul} uL reaction, leaving nothing for buffer, "
                f"enzymes or backbone. Raise the reaction volume or concentrate the "
                f"eBlock stocks.")
        return self.snap(remainder)


def master_mix_wells(vector_codes: Sequence[str],
                     taken: Sequence[str] = ()) -> Dict[str, str]:
    """``{vector code: well}`` on the eBlock plate's bottom row, derived from the set in hand.

    **This replaces ``PlateLayout.vector_wells`` and the replacement is the bug fix.** The
    old key let a human type one well for two backbones; here the assignment is a function
    of the sorted set of vectors the order names, so two mixes cannot land in one well and
    there is no key to get wrong. Sorted, not first-seen, so a regeneration puts the same
    backbone in the same well -- a mix that silently moved from P2 to P1 between two
    builds of one order would be a wrong tube at the bench and invisible in every diff.

    ``taken`` is the eBlock wells already placed. The mix shares their plate, so the two
    namespaces have to be reconciled somewhere, and the refusal is here rather than in a
    comment about row P being far enough away.
    """
    codes = sorted(set(vector_codes))
    if len(codes) > MASTER_MIX_MAX_WELLS:
        raise ValueError(
            f"{len(codes)} backbones need {len(codes)} master mixes and row "
            f"{MASTER_MIX_ROW} is allowed {MASTER_MIX_MAX_WELLS}. Raise "
            f"MASTER_MIX_MAX_WELLS deliberately, or split the order.")
    assigned = {code: f"{MASTER_MIX_ROW}{i + 1}" for i, code in enumerate(codes)}
    clash = sorted(set(assigned.values()) & set(taken))
    if clash:
        raise ValueError(
            f"master mix well(s) {clash} already hold an eBlock. The mix shares the "
            f"synthesised plate, so a full plate leaves it nowhere to sit; split the order "
            f"across two source plates.")
    return assigned


def check_mix_is_coherent(vector_by_label: Mapping[str, str],
                          insert_nl: Mapping[str, float]) -> None:
    """Refuse a mix well serving constructs that do not draw the same volume from it.

    **The remainder rule is only coherent across constructs that share an insert total.**
    ``mm_nl`` makes each reaction up to ``reaction_ul`` by drawing ``reaction - inserts``
    of mix, and the mix has a fixed composition, so drawing twice the volume delivers twice
    the buffer, BsaI and ligase. Every reaction still lands on its nominal volume, which is
    what makes this invisible: on the r09 plate, insert totals of 225-1125 nL across 47
    constructs give mix draws of 875-1775 nL -- 1.09x to 2.22x the enzyme and buffer at the
    800 nL design point, with nothing downstream reporting it.

    Binning a plate by insert total and mixing one per band is what makes "mix = remainder"
    mean anything. Until ``docs/TODO.md`` 11b decides that scheme, this refuses any plate
    where one backbone's constructs differ, which blocks the r09 layout by design.
    """
    by_vector: Dict[str, Dict[float, List[str]]] = {}
    for label, code in vector_by_label.items():
        volume = round(float(insert_nl.get(label, 0.0)), 6)
        by_vector.setdefault(str(code), {}).setdefault(volume, []).append(label)

    for code in sorted(by_vector):
        bands = by_vector[code]
        if len(bands) < 2:
            continue
        draws = sorted((mm_draw, len(labels)) for mm_draw, labels in bands.items())
        shown = ", ".join(f"{volume:.0f} nL insert x{count}" for volume, count in draws[:6])
        raise ValueError(
            f"backbone {code} is served by one master mix, but its {sum(len(v) for v in bands.values())} "
            f"constructs draw {len(bands)} different mix volumes from it ({shown}"
            f"{', ...' if len(draws) > 6 else ''}). The mix has a fixed composition, so a "
            f"construct drawing twice the volume gets twice the buffer, BsaI and ligase -- "
            f"the reaction total is held constant and the enzyme dose floats instead. Bin "
            f"the plate by insert total and give each band its own mix (docs/TODO.md 11b), "
            f"or normalise the eBlock stocks so every construct doses to the same volume.")


def master_mix_recipe(policy: EchoPolicy, vector_bp: int, vector_ng_per_ul: float,
                      reactions: int) -> Dict[str, float]:
    """What to pipette for one backbone's mix, and how much of it to load.

    ``water_ul`` is the balance to ``mm_total_ul`` after the fixed components and the
    vector, so a dilute backbone is compensated with less water rather than by a larger
    reaction. It goes negative when the backbone is too dilute to fit its 6 fmol in the
    space left -- and that raises, because a mix that cannot be made is a bench failure
    worth having before the plate is loaded rather than after.

    ``load_ul`` is what actually goes in the well: the mix consumed plus the plate's
    minimum working volume, since fluid below that is unreachable and every transfer would
    be surveyed as empty. That is the number the second-run budget is computed from.
    """
    per_rxn_vector = policy.vector_ul(vector_bp, vector_ng_per_ul)
    water = policy.mm_total_ul - policy.mm_fixed_ul - per_rxn_vector
    if water < 0:
        raise ValueError(
            f"a backbone at {vector_ng_per_ul} ng/uL needs {per_rxn_vector:.3f} uL to "
            f"deliver {policy.vector_fmol} fmol, which does not fit in the "
            f"{policy.mm_total_ul - policy.mm_fixed_ul:.3f} uL left in the mix. Concentrate "
            f"the miniprep.")
    used = policy.mm_total_ul * reactions
    load = used + policy.min_working_ul
    if load > policy.max_working_ul:
        raise ValueError(
            f"{reactions} reactions need {used:.1f} uL of mix, which with the "
            f"{policy.min_working_ul} uL the plate cannot reach is {load:.1f} uL against a "
            f"{policy.max_working_ul} uL well. Split this mix across wells.")
    return {"vector_ul": per_rxn_vector, "water_ul": water,
            "used_ul": used, "load_ul": load}

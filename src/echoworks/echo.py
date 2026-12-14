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
may repeat freely -- and did, on a real plate: one well name was given to two different
backbones, one carrying a C-terminal tag and one an N-terminal tag. Both took the same
terminal overhangs, so the wrong one still assembles, expresses and purifies, with the tag
on the wrong end. Nothing caught it because every other check reasons from the backbone
table and the plan, and none of them can see a pipetting instruction.

Here the mix is derived from the set of vectors the order actually names, and its wells are
allocated from that sorted set (``mix_plan``). There is no well name to type, so there is
nothing to type twice. That is the whole fix: the bad state is unrepresentable rather than
detected.

The constants are transcribed in the config from the lab's ECHO calculator
(its four-fragment, 2 uL sheet). Read that file's comments before changing a number here; several sit
against instrument limits rather than preferences, and each carries the arithmetic that
reproduces the workbook's own cells so the transcription can be re-checked without it.

**Water padding makes the draw constant within a formulation.**
``mm_nl`` draws the mix as the remainder to ``reaction_ul``, which is only coherent across
constructs that draw the same volume -- so every construct is first padded with water up to
the plate's largest insert (``pad_target_nl``). On the r09 plate that is four mix wells
rather than the twelve one-per-insert-total would need, which matters in reagent rather than
in correctness: each reagent well strands ``min_working_ul`` plus ``mix_headroom_ul`` of
enzyme it can never reach. ``check_mix_is_coherent`` remains as the guard that padding
actually happened.

An optional larger reaction size changes that rule only for plates that request
it. Each reaction must first fit on its own. Padding is then local to a backbone
and reaction size, so a large neighbour cannot move a small reaction to the
larger size. Insert and vector amounts stay at the original targets even when
the buffer and enzyme volumes grow.

**A backbone whose mix will not fit one well is split across several** (``mix_plan``), each
carrying the same recipe and the same headroom. Measured on a real plate, one backbone's 33
reactions needed 20 + 5 + 47.85 = 72.85 uL against a 65 uL well, so one well per backbone
could not complete even a single run -- and nothing said so, because a picklist is about
what is DRAWN and never about what is LOADED.
"""

from __future__ import annotations

import math
from collections import Counter
import re
from dataclasses import dataclass, field, replace
from decimal import Decimal
from typing import Any, Dict, List, Mapping, NamedTuple, Optional, Sequence, Tuple

# The mix sits on the SAME source plate as the eBlocks, in the row `EchoPolicy.reagent_row`
# names, and its transfers are rows of the SAME picklist.
#
# This was got wrong once and the correction is worth recording. The protocol reads
# "Centrifuge ECHO plates (MM and eBlocks)" and then names two transfer steps, which reads
# as two plates; the lab's actual picklist has one `Source Plate Name` for all 288 rows,
# with eBlocks in rows A-H and the mix in P1/P2/P3. Two steps, one plate. Splitting it into
# a second file would have had the bench load a plate that does not exist.
#
# The row and the well ceiling USED TO BE MODULE CONSTANTS here. They are policy fields, so
# they reach a lock: an order built when the row was P is otherwise indistinguishable from
# one built when it was O, and only one of those matches the plate in the freezer.


class _InsufficientSpace(ValueError):
    """Only these failures can be retried at a larger reaction volume."""


@dataclass(frozen=True)
class EchoPolicy:
    """Acoustic transfer constants. Every number the instrument or the mix imposes.

    Transfer constants have no defaults: an order built against the wrong droplet size
    is a well-formed picklist that the instrument rounds. Preparation excess falls back
    to zero only to preserve saved recipes from before it was recorded; new choices
    live in configuration and every resolved policy records the value.
    """

    droplet_nl: float
    fluid_calibration: str
    source_plate_type: str
    min_working_ul: float
    max_working_ul: float
    #: What a well still holds when the run ends, on top of ``min_working_ul``. Zero would
    #: land the last transfer exactly on the survey threshold.
    #:
    #: **A FLOOR for a mix well, the whole answer for the water well.** The mix carries
    #: enzyme in 50% glycerol and cannot be drawn as far down as an aqueous fluid, so a mix
    #: well's headroom is ``mix_headroom_for``; water gets this figure unmodified.
    mix_headroom_ul: float
    #: Which row of the source plate the mix and water wells sit in, and how many of them
    #: may be taken. Config rather than module constants so a lock records them.
    reagent_row: str
    max_reagent_wells: int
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
    #: **Every backbone this config can dose, and the three facts that dose it.**
    #: ``{code: {"enzyme": str, "bp": int|None, "ng_per_ul": float|None}}``.
    #:
    #: This replaced a ``dosing.vector_stock_ng_ul`` that carried only the concentration,
    #: while the enzyme lived in a separate design file and the length was read out of a
    #: pinned FASTA. Three facts about one tube, in three places, and only one of them
    #: reachable by somebody who has a plasmid and no design pipeline -- so a lab member
    #: could not describe their own backbone at all, and the numbers that dosed a plate
    #: could not be re-derived from the run's lock without also having the repo at the
    #: commit it was read at.
    #:
    #: All three are master-mix terms and nothing else: ``enzyme`` picks
    #: ``reagents.<enzyme>.u_per_ul``, and ``bp`` with ``ng_per_ul`` decide how much of the
    #: mix is vector and how much is water. **None of them moves a transfer volume**, which
    #: is exactly why a wrong one is invisible -- the picklist is byte-identical whatever
    #: they say -- and why ``null`` is a refusal rather than a hole to fall through.
    #:
    #: A ``default`` entry is honoured for ``bp``/``ng_per_ul`` lookups and is deliberately
    #: null in the shipped config: a backbone somebody adds must not inherit another lab's
    #: miniprep.
    backbones: Mapping[str, Mapping[str, Any]]
    #: Runs expected from one fill of the plate. Read only by the sufficiency check.
    intended_runs: int
    #: **µL of TE each eBlock is resuspended into. One number, and every use of it.**
    #:
    #: It is the concentration term -- a platemap's yield divided by this is the tube's
    #: ng/µL, which sets every transfer volume on the plate -- AND it is the well's load
    #: volume, which is what the sufficiency check and the plate map report. Those were two
    #: separate numbers (a ``--resuspension-ul`` flag and an ``eblock_load_ul`` config key)
    #: that were never compared, so a plate could be dosed for 25 µL while every check and
    #: every document said 40, and a 15 µL resuspension -- below ``min_working_ul``, so the
    #: instrument draws nothing from any eBlock well -- passed every check.
    #:
    #: Bounded by the plate when the policy is built, not when the plate is run.
    resuspension_ul: float
    #: **The mix's fixed components are PROPORTIONAL TO THE REACTION, not constants.** The
    #: worksheet computes buffer as ``B9/10`` and each enzyme as ``(units per uL of reaction
    #: / stock activity) * B9``, all in terms of the reaction volume -- so pinning the three
    #: volumes, as an earlier draft of this file did, silently keeps 2 uL doses in a 1 uL
    #: reaction and runs it at 2x buffer and 2x enzyme.
    #:
    #: Verified against both of a bench worksheet, which disagree on reaction volume and
    #: agree on these: at 2 uL the derivation gives buffer 0.200, BsaI 0.120, ligase 0.200
    #: -- the three numbers the 2 uL sheet states -- and at 1 uL it gives the halves the
    #: 1 uL sheet uses. That agreement is also what settles the enzyme-unit question this
    #: file previously recorded as unresolved: the worksheets' "Units / rxn" column is
    #: **per uL of reaction**, which is why 1.2 there is 2.4 U in a 2 uL reaction.
    buffer_stock_x: float
    #: Units of THE ASSEMBLY ENZYME per uL of reaction -- whichever enzyme the backbone
    #: names. Spelled ``bsai_u_per_ul_rxn`` until the enzyme became a parameter, which was
    #: a name asserting a fact about every plate that the `backbones:` block already
    #: contradicted -- a backbone cut with SapI. The unit target is the plate's; the VOLUME that
    #: delivers it is the tube's, via ``reagents.<enzyme>.u_per_ul``.
    assembly_u_per_ul_rxn: float
    t4_ligase_u_per_ul_rxn: float
    #: What fraction of each enzyme stock is glycerol -- 50% for both NEB enzymes. **The
    #: INPUT to the glycerol correction, where this used to be a pinned ``glycerol_pct``
    #: that was its output.** The mix's own glycerol content is derived
    #: (``mix_glycerol_pct``), because the mix volume is ``reaction_ul`` minus the padded
    #: insert and therefore a property of the plate: the same order at a 15 µL resuspension
    #: has a 1.477 µL mix and 10.8% glycerol where at 40 µL it has 1.000 µL and 16.0%. The
    #: pinned 20.0 was correct for the lab worksheet's 0.8 µL mix and for nothing here.
    enzyme_glycerol_pct: float
    #: The upper edge of the lab's correction table; ``glycerol_dead_ul`` refuses above it
    #: rather than extrapolating a fit that turns over at 30.6%.
    glycerol_table_max_pct: float
    #: Catalogue numbers and stock activities, carried uninterpreted so a substituted lot
    #: shows up in a lock. Only printed, never read by arithmetic.
    #:
    #: **There is no `cycling` here, and that is deliberate.** It used to be, and it was the
    #: one entry in this class that was not a transfer constant: nothing doses from it, no
    #: refusal consults it, and the ECHO never sees it -- a person sets a block and walks
    #: away. Worse, it was a single pinned incubation on a class that is plate-wide, so one
    #: number served constructs of one, three and four fragments at once, and the lab SOP
    #: says those want 20 minutes and four hours respectively. A config value that cannot be
    #: right for every row of the plate it governs is not a default; it is a wrong answer
    #: with a lock entry. The incubation is now rendered from the plate's own fragment
    #: counts -- see ``write._incubation_section``.
    reagents: Mapping[str, Any] = field(default_factory=dict)
    #: Type IIS enzymes this config declares, on top of the ones the package ships.
    #: ``{name: {recognition, spacer, overhang, adapter5?, adapter3?}}``. Read by
    #: ``fidelity.enzymes_from_config``; nothing here doses from it. Carried on the policy
    #: so a redefined geometry reaches the run's lock -- a plate cut by somebody's local
    #: BsmBI entry has to say so.
    enzymes: Mapping[str, Any] = field(default_factory=dict)
    #: ``{enabled: bool, enzyme: str|None}`` -- whether the one-pot assembly check runs and,
    #: if a plate is cut with one enzyme throughout, which. ``None`` means "use each
    #: backbone's own", which is the right answer for a plate carrying two backbones cut
    #: with two enzymes. **Recorded either way**, because a check that silently did not run
    #: is worse than one that was never written.
    fidelity: Mapping[str, Any] = field(default_factory=dict)
    #: Additional mix made in the preparation tube, never loaded into the source wells.
    #: Old locks omit this field and must retain their historical preparation amounts.
    preparation_excess_pct: float = 0.0
    #: The optional fallback volume must be explicitly requested. Absent on legacy plates.
    overflow_reaction_ul: Optional[float] = None

    _numeric_fields = (
        "droplet_nl", "min_working_ul", "max_working_ul", "mix_headroom_ul",
        "max_reagent_wells", "reaction_ul", "overflow_reaction_ul", "da_per_bp",
        "end_correction_da", "insert_fmol_per_ul_rxn", "vector_ratio", "eblock_stock_ng_ul",
        "intended_runs", "resuspension_ul", "buffer_stock_x", "assembly_u_per_ul_rxn",
        "t4_ligase_u_per_ul_rxn", "enzyme_glycerol_pct", "glycerol_table_max_pct",
        "preparation_excess_pct",
    )

    @staticmethod
    def _check_number(key: str, value: Any, *, positive: bool = False) -> None:
        # A NaN limit defeats both sides of a comparison. Check booleans before
        # numeric conversion, since float(True) is indistinguishable from 1.0.
        try:
            valid = not isinstance(value, bool) and math.isfinite(float(value))
        except (ValueError, TypeError, OverflowError):
            valid = False
        if not valid:
            raise ValueError(f"echo policy {key} must be a finite number")
        if positive and float(value) <= 0:
            raise ValueError(f"echo policy {key} must be positive")

    def __post_init__(self):
        if self.overflow_reaction_ul is None:
            return
        for key in self._numeric_fields:
            self._check_number(key, getattr(self, key), positive=key in {
                "da_per_bp", "vector_ratio", "eblock_stock_ng_ul", "insert_fmol_per_ul_rxn",
                "buffer_stock_x", "assembly_u_per_ul_rxn", "t4_ligase_u_per_ul_rxn"})
        for key in ("enzyme_glycerol_pct", "glycerol_table_max_pct"):
            if not 0 <= getattr(self, key) <= 100:
                raise ValueError(f"echo policy {key} must be a percentage between 0 and 100")
        if not 0 < self.reaction_ul < self.overflow_reaction_ul:
            raise ValueError("dosing.overflow_reaction_ul must be finite and larger than "
                             "the positive dosing.reaction_ul")
        if self.droplet_nl <= 0:
            raise ValueError("echo policy `droplet_nl` must be positive and finite")
        for key in ("reaction_ul", "overflow_reaction_ul"):
            drops = getattr(self, key) * 1000 / self.droplet_nl
            if round(drops) < 1 or not math.isclose(drops, round(drops), abs_tol=1e-9, rel_tol=0):
                raise ValueError(f"dosing.{key} must comprise a whole number of droplets")

    def at_volume(self, volume_ul: Optional[float]) -> "EchoPolicy":
        """Resolve a mix well's policy while keeping both DNA amounts fixed.

        Raising reaction_ul alone raises the insert dose in proportion and
        consumes the very space the fallback is intended to provide.
        """
        if volume_ul is None or volume_ul == self.reaction_ul:
            return self
        if volume_ul != self.overflow_reaction_ul:
            raise ValueError(f"unconfigured reaction volume {volume_ul} uL")
        return replace(self, reaction_ul=volume_ul, overflow_reaction_ul=None,
                       insert_fmol_per_ul_rxn=self.insert_fmol / volume_ul)

    def _stock_u_per_ul(self, reagent: str) -> float:
        """A reagent's stock activity, from ``reagents:``, or raise.

        Read rather than hardcoded so a substituted lot changes one config line, and
        refused rather than defaulted because a guessed activity is an enzyme dose nobody
        chose -- and one that every downstream number would report as ordinary.
        """
        # Keyed by the name `order.enzymes` and `vectors.yaml` use, which is what lets a
        # vector's own enzyme find its stock. It was keyed by catalogue name (`bsai_hfv2`)
        # until 2026-08-27, and that spelling is no longer read.
        table = dict(self.reagents or {})
        entry = table.get(reagent) or {}
        value = entry.get("u_per_ul")
        if value is None:
            raise ValueError(
                f"echo policy has no `reagents.{reagent}.u_per_ul`, so its volume in the "
                f"master mix cannot be computed. Add the stock activity to "
                f"the config rather than pinning a volume, which would stop "
                f"scaling with the reaction.\n"
                f"If {reagent!r} is an enzyme name, a backbone on this plate is cut with it "
                f"and no stock is recorded -- which is the refusal working. Dosing it off "
                f"another enzyme's stock is a mix that cannot cut the DNA it is mixed with, "
                f"and the plate comes back as no colonies.")
        if self.overflow_reaction_ul is not None:
            self._check_number(f"reagents.{reagent}.u_per_ul", value, positive=True)
        return float(value)

    def assembly_enzymes(self) -> List[str]:
        """Every assembly enzyme this config carries a stock activity for.

        The reagents block is keyed by the name ``order.enzymes`` uses, which is the same
        string the ``backbones:`` block gives a backbone -- so this is the set of
        enzymes a plate could be dosed for, and a vector naming anything else raises in
        ``_stock_u_per_ul`` rather than being dosed off somebody else's stock.

        ``t4_ligase`` is in the same block and is not one of these: it is in every mix
        whatever the backbone is cut with. It is excluded by name rather than by a flag
        because there is exactly one of it.
        """
        from .enzymes import ENZYMES

        return sorted(name for name in (self.reagents or {})
                      if name in ENZYMES and ENZYMES[name].assembly)

    def _backbone(self, code: str, field: str, what: str) -> Any:
        """One fact about one backbone, or a refusal that says what the number is for.

        **A named code whose value is null is a refusal, not a hole to fall through**, and
        it is how this config records a backbone nobody has measured. The distinction
        matters because the failure it prevents is silent in both directions: too little
        vector under-doses the ligation, too much over-doses it, and either way the mix is
        made, the plate cycles and the picklist is byte-identical. A number that was never
        measured is worse than no number, so ``null`` says so out loud and stops the run in
        front of whoever is preparing it.
        """
        table = self.backbones or {}
        for key in (code, "default"):
            entry = table.get(key)
            if entry is None:
                continue
            value = entry.get(field)
            if value is None:
                raise ValueError(
                    f"backbone {code!r} has no `{field}`, which is how this config records "
                    f"a backbone nobody has {what}. Add it under "
                    f"`backbones.{code}.{field}`. It decides the vector/water split in "
                    f"every mix well, and no transfer volume would show it was wrong."
                    + ("" if key == code else f" (matched via `default`, not {code!r}.)"))
            if self.overflow_reaction_ul is not None and field in ("bp", "ng_per_ul"):
                self._check_number(f"backbones.{key}.{field}", value, positive=True)
            return value
        raise ValueError(
            f"`backbones` names {sorted(k for k in table)} and not {code!r}, and has no "
            f"`default`. Add that backbone, with its assembly enzyme, its length in bp and "
            f"its miniprep concentration.")

    def vector_ng_per_ul(self, code: str) -> float:
        """This backbone's miniprep concentration, in ng/uL."""
        return float(self._backbone(code, "ng_per_ul", "quantified"))

    def vector_bp(self, code: str) -> int:
        """This backbone's length in bp, for the fmol the mix needs."""
        return int(self._backbone(code, "bp", "measured the length of"))

    def vector_enzyme(self, code: str) -> str:
        """The assembly enzyme this backbone is cut with.

        Never a fallback. A mix dosed with an enzyme that cannot cut its own vector gives no
        colonies and reads at the bench as a ligation that did not work.
        """
        return str(self._backbone(code, "enzyme", "said which enzyme cuts"))

    @property
    def buffer_ul(self) -> float:
        """1x buffer from an n-fold stock: the worksheet's ``=B9/10``."""
        return self.reaction_ul / self.buffer_stock_x

    def assembly_ul(self, enzyme: str) -> float:
        """Volume of THIS BACKBONE'S assembly enzyme in one reaction's worth of mix.

        **The enzyme is an argument, because it is a property of the vector.**
        ``backbones.<code>.enzyme`` gives each backbone its own, and one plate may carry a
        SapI backbone beside a shelf of BsaI ones. This used to be a ``bsai_ul`` property
        reading a pinned unit target against a pinned stock, so every mix on the plate was
        dosed BsaI whatever its backbone was cut with. ``mix_plan`` already splits the mix
        per backbone, so the grain was right and only the lookup was wrong: a SapI reaction
        got an enzyme that cannot cut its vector, no colonies, and nothing said so.

        The UNIT TARGET is one number for the plate and the VOLUME is not: units per uL of
        reaction is what the reaction wants, and how many uL deliver it is a property of
        the tube on the shelf.
        """
        return (self.assembly_u_per_ul_rxn
                / self._stock_u_per_ul(enzyme)) * self.reaction_ul

    def assembly_product(self, enzyme: str) -> str:
        """What to write on a bench document for this enzyme -- ``BsaI`` -> ``BsaI-HFv2``.

        The catalogue name and the enzyme name are different strings and only one of them
        joins to a vector table. ``reagents.<enzyme>.product`` carries the first; the key
        is the second.
        """
        entry = (self.reagents or {}).get(enzyme) or {}
        return str(entry.get("product") or enzyme)

    @property
    def t4_ligase_ul(self) -> float:
        return (self.t4_ligase_u_per_ul_rxn
                / self._stock_u_per_ul("t4_ligase")) * self.reaction_ul

    def mix_glycerol_pct(self, mix_ul: float, enzyme: str) -> float:
        """How much of one reaction's worth of mix is glycerol, as a percentage.

        The lab worksheet's ``D21 = 50*SUM(C18:C19)/SUM(C15:C19)`` -- the enzyme stocks are
        the only glycerol in the pot, so it is their volume times their glycerol fraction,
        over the mix. Buffer, vector and water are aqueous.

        **Derived, because the mix volume is a property of the plate.** ``mm_nl`` draws the
        mix as ``reaction_ul`` minus the padded insert, so it moves with the eBlock
        concentrations: this order at a 40 uL resuspension gives a 1.000 uL mix at 16.0%,
        and at 15 uL a 1.477 uL mix at 10.8%. A pinned percentage -- which is what
        ``glycerol_pct: 20.0`` was -- describes one plate and is silently wrong about the
        next one.
        """
        if mix_ul <= 0:
            raise ValueError(f"a mix of {mix_ul} uL has no composition")
        return (self.enzyme_glycerol_pct
                * (self.assembly_ul(enzyme) + self.t4_ligase_ul) / mix_ul)

    def glycerol_dead_ul(self, mix_ul: float, enzyme: str) -> float:
        """Extra uL a glycerol-bearing mix well cannot give up, on top of ``min_working_ul``.

        The lab worksheet's ``D25 = 0.49*g - 0.008*g^2``, which its ``D12`` adds to the
        well's dead volume:

            D12 = (20 + D25) * ROUNDUP(used / (65 - 20 - D25), 0) + used

        **uL, per mix well, and it never touches a transfer volume.** It says how much more
        mix has to be in the well for the last draw out of it to still be reachable; the
        droplets themselves are unchanged. That is what settles the units question this
        module used to record as open -- the correction table is uL, not percent, and the
        workbook does consult it.

        The fit turns over at ``g = 0.49/0.016 = 30.6%`` and then declines, which is an
        artefact of fitting a quadratic to a table that stops at 27.5%. Extrapolating past
        it would return a SMALLER correction for a MORE viscous mix, so it refuses instead:
        a mix that glycerol-rich is outside anything the lab has measured.
        """
        g = self.mix_glycerol_pct(mix_ul, enzyme)
        if g > self.glycerol_table_max_pct:
            raise _InsufficientSpace(
                f"a {mix_ul:.3f} uL mix is {g:.1f}% glycerol, past the "
                f"{self.glycerol_table_max_pct:g}% edge of the lab's correction table -- "
                f"and the fit turns over at 30.6%, so extrapolating would hand back a "
                f"smaller dead volume for a thicker fluid. The mix is small because the "
                f"padded insert is large; concentrate the eBlock stocks or raise "
                f"`reaction_ul`.")
        return 0.49 * g - 0.008 * g * g

    def mix_headroom_for(self, mix_ul: float, enzyme: str) -> float:
        """A MIX well's headroom: the configured floor or the glycerol term, whichever is larger.

        Two different reasons to leave fluid behind, and the well has to satisfy both.
        ``mix_headroom_ul`` is a margin somebody chose to keep the last transfer off the
        survey threshold. It is loaded into each well, so preparation losses need the
        separate ``preparation_excess_pct`` allowance in the tube. The glycerol
        term is what the fluid imposes. Taking the max rather than the sum is deliberate:
        they are the same fluid in the same well, not two volumes stacked.

        **The water well does not get this**, and calling it ``mix_`` is what says so.
        Water is aqueous; a correction for the enzymes' glycerol applied to it would strand
        reagent for no reason.
        """
        return max(self.mix_headroom_ul, self.glycerol_dead_ul(mix_ul, enzyme))

    def mm_fixed_ul(self, enzyme: str) -> float:
        """Buffer + assembly enzyme + ligase, for a mix serving a backbone cut with
        ``enzyme``. Derived, and kept out of ``to_params``: a sum emitted beside its own
        parts is a fourth number that can disagree with them.

        A method rather than a property since the enzyme entered: two backbones on one
        plate may be cut with two different enzymes whose stocks differ in activity, so
        this is per mix well and not per plate."""
        return self.buffer_ul + self.assembly_ul(enzyme) + self.t4_ligase_ul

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
        overflow = dosing.get("overflow_reaction_ul")
        if overflow is not None and (isinstance(overflow, bool)
                                     or not isinstance(overflow, (float, int))):
            raise ValueError("dosing.overflow_reaction_ul must be numeric")
        # Capture booleans before conversion, and nonfinite counts before int()
        # can raise an unlabelled OverflowError. __post_init__ also checks
        # policies constructed without this reader.
        if overflow is not None:
            for section in (instrument, source, dosing, mix):
                for key, value in section.items():
                    if key in cls._numeric_fields:
                        cls._check_number(key, value)
        policy = cls(
            droplet_nl=float(instrument["droplet_nl"]),
            fluid_calibration=str(instrument["fluid_calibration"]),
            source_plate_type=str(source["type"]),
            min_working_ul=float(source["min_working_ul"]),
            max_working_ul=float(source["max_working_ul"]),
            mix_headroom_ul=float(source["mix_headroom_ul"]),
            reagent_row=str(source["reagent_row"]),
            max_reagent_wells=int(source["max_reagent_wells"]),
            destination_plate_type=str(destination["type"]),
            reaction_ul=float(dosing["reaction_ul"]),
            overflow_reaction_ul=None if overflow is None else float(overflow),
            da_per_bp=float(dosing["da_per_bp"]),
            end_correction_da=float(dosing["end_correction_da"]),
            insert_fmol_per_ul_rxn=float(dosing["insert_fmol_per_ul_rxn"]),
            vector_ratio=float(dosing["vector_ratio"]),
            eblock_stock_ng_ul=float(dosing["eblock_stock_ng_ul"]),
            backbones={str(code): dict(entry or {})
                       for code, entry in (entry.get("backbones") or {}).items()},
            intended_runs=int(dosing["intended_runs"]),
            resuspension_ul=float(dosing["resuspension_ul"]),
            buffer_stock_x=float(mix["buffer_stock_x"]),
            assembly_u_per_ul_rxn=float(mix["assembly_u_per_ul_rxn"]),
            t4_ligase_u_per_ul_rxn=float(mix["t4_ligase_u_per_ul_rxn"]),
            enzyme_glycerol_pct=float(mix["enzyme_glycerol_pct"]),
            glycerol_table_max_pct=float(mix["glycerol_table_max_pct"]),
            reagents=dict(entry.get("reagents") or {}),
            enzymes=dict(entry.get("enzymes") or {}),
            fidelity=dict(entry.get("fidelity") or {}),
            preparation_excess_pct=float(mix.get("preparation_excess_pct", 0.0)),
        )
        # Retired transfer-key spellings remain unsupported. It briefly read four -- `eblock_load_ul`,
        # `bsai_u_per_ul_rxn`, an absent `enzyme_glycerol_pct`/`glycerol_table_max_pct`, and
        # a `cycling:` block it dropped. All four existed to let an order's OWN `echo` block
        # be read back, and that path is gone (`order.worksheet._emit`): the constants that
        # dose a plate are the ones in force when it is pipetted, so a policy is always
        # supplied and never recovered from the order. With nothing reading an old block,
        # tolerating its spellings was tolerance for a file this code no longer opens.
        # Preparation excess is different: saved worksheet recipes omitted it entirely,
        # and a historical recipe must not acquire today's tube allowance on replay.
        #
        # `order.plates.PlateLayout` still accepts its three retired keys and MUST, which is
        # the contrast worth keeping in view: `OAP_r09_order`'s lock carries
        # `insert_volume_nl`, `vector_volume_nl` and `vector_well` to this day, and that lock
        # IS still read on every re-emission. Compatibility is kept where a live order needs
        # it and dropped where nothing does -- not as a blanket policy in either direction.
        if policy.droplet_nl <= 0:
            raise ValueError("echo policy `droplet_nl` must be positive")
        if policy.buffer_stock_x <= 0:
            raise ValueError("echo policy `buffer_stock_x` must be positive")
        _check_preparation_excess(policy.preparation_excess_pct)
        # Per assembly enzyme, because `mm_fixed_ul` is: two backbones on one plate may be
        # cut with two enzymes whose stocks differ in activity. Checked over every enzyme
        # this config can price rather than over the plate's, which is not known here.
        for enzyme in policy.assembly_enzymes():
            fixed = policy.mm_fixed_ul(enzyme)
            if fixed >= policy.reaction_ul:
                raise ValueError(
                    f"buffer and enzymes total {fixed:.3f} uL for a {enzyme} reaction, "
                    f"before the vector, which does not fit in a {policy.reaction_ul} uL "
                    f"reaction")
        # **The resuspension volume is bounded by the plate, HERE**, in front of whoever is
        # preparing the run -- not at the instrument, and not by a downstream refusal that
        # blames something else.
        #
        # ONLY THE IRREDUCIBLE BOUNDS ARE HERE, and that is the point of this shape. Above
        # `max_working_ul` the well is overfilled -- how another group lost a run to 66 uL
        # of TE. At or under `min_working_ul` the ECHO surveys every eBlock well as empty
        # and the whole plate dispenses nothing. Neither depends on what is on the plate,
        # so both belong to the constants.
        #
        # **What is NOT here is the run-count floor**, and it used to be: a pinned
        # `min_resuspension_ul: 30`. That was a chosen number standing in for a derivable
        # one -- what a plate must hold is `min_working_ul + intended_runs * the worst
        # well's draw per run`, and the draw is a property of the plate, not of this file.
        # `verify_picklist` already computes exactly that against the emitted rows, per
        # well, which is both earlier than the bench and later than this. A constant here
        # could only ever be a guess at the answer that check already knows.
        if not (policy.min_working_ul < policy.resuspension_ul <= policy.max_working_ul):
            raise ValueError(
                f"`dosing.resuspension_ul` is {policy.resuspension_ul:g} uL and a "
                f"{policy.source_plate_type} well holds fluid it can reach only above "
                f"{policy.min_working_ul:g} uL and only up to {policy.max_working_ul:g} uL. "
                f"At or below the floor nothing dispenses at all; above the ceiling the "
                f"well is overfilled. This number is the tube's concentration as well as "
                f"its load volume, so it is pinned in the config rather than "
                f"typed per run: if this plate really wants a different volume, that is a "
                f"change to make there deliberately. Whether it is enough for "
                f"{policy.intended_runs} run(s) is decided per well by `verify_picklist`, "
                f"against the draws this plate actually asks for.")
        if policy.intended_runs < 1:
            raise ValueError(
                f"`dosing.intended_runs` is {policy.intended_runs} and a plate that is "
                f"never run needs no picklist")
        return policy

    def to_params(self) -> Dict[str, Any]:
        """The policy in the shape ``from_mapping`` reads.

        **Every key this class reads is emitted, and no key it derives is.**
        ``from_mapping(to_params())`` must return an equal policy -- that is the test
        any lock owes -- feed it back in and get the same run -- and a run whose lock
        fails it cannot be
        re-read by ``order.relayout``.
        """
        return {
            "instrument": {"droplet_nl": self.droplet_nl,
                           "fluid_calibration": self.fluid_calibration},
            "source_plate": {"type": self.source_plate_type,
                             "min_working_ul": self.min_working_ul,
                             "max_working_ul": self.max_working_ul,
                             "mix_headroom_ul": self.mix_headroom_ul,
                             "reagent_row": self.reagent_row,
                             "max_reagent_wells": self.max_reagent_wells},
            "destination_plate": {"type": self.destination_plate_type},
            "dosing": {"reaction_ul": self.reaction_ul,
                       **({"overflow_reaction_ul": self.overflow_reaction_ul}
                          if self.overflow_reaction_ul is not None else {}),
                       "da_per_bp": self.da_per_bp,
                       "end_correction_da": self.end_correction_da,
                       "insert_fmol_per_ul_rxn": self.insert_fmol_per_ul_rxn,
                       "vector_ratio": self.vector_ratio,
                       "eblock_stock_ng_ul": self.eblock_stock_ng_ul,
                       "intended_runs": self.intended_runs,
                       "resuspension_ul": self.resuspension_ul},
            "master_mix": {"buffer_stock_x": self.buffer_stock_x,
                           "assembly_u_per_ul_rxn": self.assembly_u_per_ul_rxn,
                           "t4_ligase_u_per_ul_rxn": self.t4_ligase_u_per_ul_rxn,
                           "enzyme_glycerol_pct": self.enzyme_glycerol_pct,
                           "glycerol_table_max_pct": self.glycerol_table_max_pct,
                           "preparation_excess_pct": self.preparation_excess_pct},
            "backbones": {code: dict(entry) for code, entry in (self.backbones or {}).items()},
            "reagents": dict(self.reagents),
            "enzymes": {k: dict(v) for k, v in (self.enzymes or {}).items()},
            "fidelity": dict(self.fidelity or {}),
        }

    # -- dosing -------------------------------------------------------------------------

    def fmol_per_ul(self, bp: int, ng_per_ul: float) -> float:
        """Molar concentration of a linear duplex.

        ``da_per_bp`` is 617.96, not the round 650 -- the two differ by 5%, enough to move
        a volume across a droplet boundary.

        ``end_correction_da`` (36.04) is the mass of the two free ends a linear duplex has
        and a circular one does not, and it is here because it is in a bench worksheet:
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

        The base volume determines the target. For a larger reaction
        ``at_volume`` adjusts the per-volume rate to preserve that target.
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
            raise _InsufficientSpace(
                f"a construct needs {insert_nl:.0f} nL of insert, which is already the "
                f"whole {self.reaction_ul} uL reaction, leaving nothing for buffer, "
                f"enzymes or backbone. Raise the reaction volume or concentrate the "
                f"eBlock stocks.")
        return self.snap(remainder)


def check_mix_is_coherent(vector_by_label: Mapping[str, str],
                          insert_nl: Mapping[str, float], *,
                          reaction_ul_by_label: Optional[Mapping[str, float]] = None) -> None:
    """Refuse a mix well serving constructs that do not draw the same volume from it.

    **The remainder rule is only coherent across constructs that share an insert total.**
    ``mm_nl`` makes each reaction up to ``reaction_ul`` by drawing ``reaction - inserts``
    of mix, and the mix has a fixed composition, so drawing twice the volume delivers twice
    the buffer, BsaI and ligase. Every reaction still lands on its nominal volume, which is
    what makes this invisible: on the r09 plate, insert totals of 225-1125 nL across 47
    constructs give mix draws of 875-1775 nL -- 1.09x to 2.22x the enzyme and buffer at the
    800 nL design point, with nothing downstream reporting it.

    Compare padded volumes within each formulation. One backbone can have
    two distinct draws when its reactions need different final volumes.
    """
    by_vector: Dict[Tuple[str, Optional[float]], Dict[float, List[str]]] = {}
    for label, code in vector_by_label.items():
        volume = round(float(insert_nl.get(label, 0.0)), 6)
        key = (str(code), reaction_ul_by_label[label] if reaction_ul_by_label else None)
        by_vector.setdefault(key, {}).setdefault(volume, []).append(label)

    for (code, _), bands in sorted(by_vector.items()):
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


def pad_target_nl(insert_nl: Mapping[str, float]) -> float:
    """Pad to the largest insert in the supplied group, plate-wide for fixed-volume runs.

    **This is what makes one mix serve a whole backbone.** Constructs differ in fragment
    count and fragment length, so their inserts differ -- 100 to 550 nL across the r09 plate
    at the shipped 2 uL reaction. Drawing the mix as the remainder to ``reaction_ul`` then
    hands the biggest insert the smallest mix, so the mix draw runs 1450-1900 nL and, since
    the mix has a fixed composition, buffer and enzyme swing **1.31x** across the plate with
    every reaction still landing on its nominal volume.

    (Read the swing off the MIX, not the insert: the inserts differ 5.5x and the doses do
    not, because the reaction volume is what the remainder is taken from. An earlier version
    of this docstring quoted the insert ratio as the dose ratio and overstated the defect by
    four-fold.)

    Topping every construct up to the largest insert with water fixes it at the source:
    insert + water is then constant, so the mix is constant, so the dose is constant. It
    costs one transfer per construct and one water well, and it is what lets the plate run
    on four mix wells rather than the twelve one-per-insert-total would need -- which
    matters because each reagent well strands ``min_working_ul`` plus ``mix_headroom_ul``
    of enzyme it can never reach.

    The largest rather than a round number, because padding *down* is not possible and any
    target above the largest wastes reaction volume the mix needs.
    """
    if not insert_nl:
        raise ValueError("no constructs, so there is no insert volume to pad up to")
    return max(float(v) for v in insert_nl.values())


def pad_nl(insert_nl: float, target_nl: float) -> float:
    """Water for one construct. Already a droplet multiple -- both operands are snapped."""
    pad = target_nl - insert_nl
    if pad < 0:
        raise ValueError(
            f"a construct's {insert_nl:.0f} nL insert exceeds the {target_nl:.0f} nL pad "
            f"target, which cannot happen if the target is the plate's maximum")
    return pad


def master_mix_recipe(policy: EchoPolicy, mix_nl: float, vector_bp: int,
                      vector_ng_per_ul: float, reactions: int,
                      enzyme: str, *, reaction_ul: Optional[float] = None) -> Dict[str, float]:
    """What to pipette for one backbone's mix, and how much of it to load.

    ``mix_nl`` is passed rather than read off the policy because **the mix volume is a
    property of the plate, not of the constants**: it is ``reaction_ul`` minus the padded
    insert, so it is only known once every construct's fragments have been dosed. A pinned
    total was what let the fixed components stop scaling with the reaction.

    ``water_ul`` is the balance after the fixed components and the vector, so a dilute
    backbone is compensated with less water rather than a larger reaction. It goes negative
    when the backbone is too dilute to fit its share in the space left, and that raises: a
    mix that cannot be made is a bench failure worth having before the plate is loaded.

    ``load_ul`` is what actually goes in the well -- the mix consumed plus the plate's
    minimum working volume, since fluid below that is unreachable and every transfer would
    be surveyed as empty. That is the number the second-run budget is computed from.
    """
    policy = policy.at_volume(reaction_ul)
    mix_ul = mix_nl / 1000.0
    fixed = policy.mm_fixed_ul(enzyme)
    per_rxn_vector = policy.vector_ul(vector_bp, vector_ng_per_ul)
    water = mix_ul - fixed - per_rxn_vector
    # A zero-water mix can give a negative floating-point residue. A reaction
    # whose volume is selected automatically must not grow on that account.
    if reaction_ul is not None and abs(water) < 1e-12:
        water = 0.0
    if water < 0:
        raise _InsufficientSpace(
            f"a backbone at {vector_ng_per_ul} ng/uL needs {per_rxn_vector:.3f} uL to "
            f"deliver {policy.vector_fmol} fmol, which does not fit in the "
            f"{mix_ul - fixed:.3f} uL left in a {mix_ul:.3f} uL mix.\n"
            f"The available mix volume is the reaction volume minus the padded insert.")
    used = mix_ul * reactions
    load = used + policy.min_working_ul
    if load > policy.max_working_ul:
        raise ValueError(
            f"{reactions} reactions need {used:.1f} uL of mix, which with the "
            f"{policy.min_working_ul} uL the plate cannot reach is {load:.1f} uL against a "
            f"{policy.max_working_ul} uL well. Split this mix across wells.")
    return {"vector_ul": per_rxn_vector, "water_ul": water, "buffer_ul": policy.buffer_ul,
            "assembly_ul": policy.assembly_ul(enzyme), "enzyme": enzyme,
            "t4_ligase_ul": policy.t4_ligase_ul, "used_ul": used, "load_ul": load}


def resolve_reactions(insert_nl: Mapping[str, float], vector_by_label: Mapping[str, str],
                      policy: EchoPolicy, enzyme_by_vector: Mapping[str, str]
                      ) -> Tuple[Dict[str, float], Dict[str, float], Dict[str, float]]:
    """Choose the smallest usable volume before any water padding.

    The largest member of each resulting group is itself a checked reaction.
    Padding up to that member gives the others exactly its draw and composition.
    This also keeps source-plate changes from altering a formulation.
    """
    if not insert_nl or set(insert_nl) != set(vector_by_label):
        raise ValueError("each reaction must have both insert transfers and a backbone")
    overflow = policy.at_volume(policy.overflow_reaction_ul)
    groups: Dict[Tuple[str, float], Dict[str, float]] = {}
    volumes = {}
    for label, amount in insert_nl.items():
        code = vector_by_label[label]
        enzyme = _enzyme_of(enzyme_by_vector, code)
        bp = policy.vector_bp(code)
        ng_ul = policy.vector_ng_per_ul(code)
        if not math.isfinite(ng_ul) or ng_ul <= 0:
            raise ValueError(f"{code}: the backbone concentration must be positive and finite")
        for candidate in (policy, overflow):
            try:
                draw = candidate.mm_nl(amount)
                master_mix_recipe(policy, draw, bp, ng_ul, 1, enzyme,
                                  reaction_ul=candidate.reaction_ul)
                candidate.glycerol_dead_ul(draw / 1000, enzyme)
            except _InsufficientSpace as exc:
                if candidate is overflow:
                    raise ValueError(f"{label} ({code}) does not fit at either "
                                     f"{policy.reaction_ul:g} or {overflow.reaction_ul:g} uL: "
                                     f"{exc}") from exc
            else:
                volumes[label] = candidate.reaction_ul
                groups.setdefault((code, candidate.reaction_ul), {})[label] = amount
                break

    pads, draws = {}, {}
    for (_, volume), amounts in groups.items():
        target = pad_target_nl(amounts)
        draw = policy.at_volume(volume).mm_nl(target)
        for label, amount in amounts.items():
            pads[label] = pad_nl(amount, target)
            draws[label] = draw
    return volumes, draws, pads


def well_name(value: str) -> str:
    """Canonical spelling of a physical coordinate, independent of the plate name.

    Vendor P02 and instrument P2 must compare equal before checking occupancy.
    The largest supported plate spans A1–P24. Smaller layouts have their own bounds.
    """
    match = re.fullmatch(r"([A-P])0*([1-9]|1[0-9]|2[0-4])", str(value).strip().upper())
    if not match:
        raise ValueError(f"invalid well coordinate: {value!r}")
    return match[1] + match[2]


class SourceWell(NamedTuple):
    """A well, and the plate it is on. **The unit of everything on the source side.**

    An ECHO matches ``Source Plate Name`` as a string against what the bench labelled the
    plate, so a bare well is only an address if exactly one plate is in play -- and that was
    an assumption, not a fact. It had already spread: reagent wells were chosen by avoiding a
    list of bare well names, ``verify_picklist`` counted a construct's transfers by asking
    whether a bare well was a reagent well, and ``picklist_parts`` simply refused a second
    plate because the reagent row was assigned once for the whole order. None of those were
    decisions anybody made; they were a missing field.

    With the plate carried, multi-plate stops being a special case -- reagents are assigned
    per plate, checks compare like with like, and the only refusal left is the physical one:
    a construct's fragments must be on ONE plate, because one reaction draws them together.

    ``plate`` is the plate's NAME, never an index. An order's own plate numbering is a
    proposal; the name is what is written on the tube rack.
    """

    plate: str
    well: str

    def __str__(self) -> str:
        return f"{self.plate}:{self.well}" if self.plate else self.well


@dataclass(frozen=True)
class MixWell:
    """One reagent well: which backbone it carries, which reactions it feeds, and its volumes."""

    well: str
    #: ``""`` for the water well, which carries no backbone.
    vector: str
    reactions: int
    draw_ul: float
    load_ul: float
    #: The plate this reagent is loaded onto. Reagents are hand-loaded into the reagent row
    #: of a SOURCE plate, so a plate whose eBlocks feed reactions needs its own.
    plate: str = ""
    #: The assembly enzyme this mix carries -- ``""`` for water. **Carried on the well, not
    #: looked up again downstream**: the enzyme is a property of the backbone
    #: (the ``backbones:`` block) and this well already knows its backbone, so the
    #: recipe and the instructions read it off the plan rather than re-deriving it. Two
    #: derivations of one fact is what this package keeps finding.
    enzyme: str = ""
    #: Water and legacy plans have no per-well volume override.
    reaction_ul: Optional[float] = None

    @property
    def is_water(self) -> bool:
        return not self.vector

    @property
    def at(self) -> SourceWell:
        return SourceWell(self.plate, self.well)


@dataclass(frozen=True)
class MixPlan:
    """Every reagent well across every source plate, and which one each construct draws from."""

    wells: Sequence[MixWell]
    #: ``{construct label: SourceWell}``. One entry per construct, always.
    mix_well_for: Mapping[str, SourceWell]
    #: ``{plate name: SourceWell}``. One water well PER PLATE: water is drawn into the same
    #: reaction as the eBlocks, and an ECHO cannot draw it from a plate it is not addressing.
    water_well_for: Mapping[str, SourceWell]
    #: Both maps cover every reaction when overflow is enabled, even if none needed it.
    reaction_ul_by_label: Mapping[str, float] = field(default_factory=dict)
    mix_nl_by_label: Mapping[str, float] = field(default_factory=dict)
    #: A picklist can be checked again after editing. Keep the original source
    #: and amount for each fragment and water draw independent of mutable rows.
    destination_plate: Optional[str] = None
    nonmix_by_label: Mapping[str, Tuple[Tuple[SourceWell, float], ...]] = field(default_factory=dict)

    def by_well(self, at: SourceWell) -> MixWell:
        for entry in self.wells:
            if entry.at == at:
                return entry
        raise KeyError(at)


def volume_records(plan: MixPlan, destinations_by_label: Mapping[str, str],
                   destination_plate: str) -> List[Dict[str, Any]]:
    """Lock volumes by physical destination so repeated products stay distinct."""
    volumes = plan.reaction_ul_by_label
    if not volumes:
        return []
    destinations = {label: well_name(well) for label, well in destinations_by_label.items()}
    if volumes.keys() != destinations.keys() or len(set(destinations.values())) != len(volumes):
        raise ValueError("reaction volumes must cover each destination exactly once")
    return [{"plate": destination_plate, "well": well, "volume_ul": volumes[label]}
            for label, well in destinations.items()]


@dataclass(frozen=True)
class RecipeRow:
    """One reagent well's recipe, at the volume that well is actually loaded to.

    **The one derivation of what goes into a mix well, because there are now two renderers
    of it** -- ``write._mix_recipe_section``'s table in the cloning instructions and the
    recipe column of ``figure.write_echo_summary``. Two renderings computing their own
    volumes is precisely this package's characteristic failure: both would be well formed,
    both would be plausible, and a person at the bench reading the picture while another
    reads the markdown would pipette two different mixes. So the arithmetic happens once
    here, ``worksheet.emit`` calls it once, and both renderers are handed the same list.

    Every volume is **already scaled to ``load_ul``** -- see ``recipe_rows``. These are
    the ingredients contained in the loaded aliquot, retained for saved records and maps.
    ``preparation_rows`` combines identical aliquots into a tube recipe with its own
    preparation allowance; it never replaces these well-sized amounts.

    ``water_ul`` and the rest are ``None`` for the water well (it holds water and needs no
    recipe) and for a backbone with no pinned map, which is a different thing and is what
    ``unpinned`` distinguishes: a row of ``None`` that reads as "nothing to load" would be
    a well the bench leaves empty.
    """

    at: SourceWell
    #: ``""`` for the water well.
    vector: str
    #: ``""`` for the water well. The assembly enzyme this backbone is cut with.
    enzyme: str
    reactions: int
    load_ul: float
    vector_bp: Optional[int] = None
    vector_ng_ul: Optional[float] = None
    water_ul: Optional[float] = None
    buffer_ul: Optional[float] = None
    vector_ul: Optional[float] = None
    assembly_ul: Optional[float] = None
    t4_ligase_ul: Optional[float] = None
    #: What to write on a bench document for ``enzyme`` -- ``BsaI`` -> ``NEB BsaI-HFv2``.
    assembly_product: str = ""
    buffer_stock_x: float = 0.0
    #: Distinguish two recipes carrying the same vector on a mixed-volume plate.
    reaction_ul: Optional[float] = None

    @property
    def is_water(self) -> bool:
        return not self.vector

    @property
    def unpinned(self) -> bool:
        """A backbone whose length is not pinned, so its vector/water split is unknown."""
        return not self.is_water and self.vector_bp is None

    def contents(self) -> str:
        """What the well holds, one phrase. The identity a bench label carries."""
        if self.is_water:
            return "water"
        if self.unpinned:
            return self.vector
        label = f"{self.vector} ({self.vector_bp} bp at {self.vector_ng_ul:g} ng/µL)"
        if self.reaction_ul is not None:
            label += f" for {self.reaction_ul:g} µL reactions"
        return label

    def components(self) -> List[Tuple[str, str, str]]:
        """``(column, what it is, µL)`` for each thing pipetted, in one fixed order.

        **The renderers share the formatting as well as the numbers.** Rounding is a
        choice, and the same volume printed to one decimal in the markdown and to two on
        the figure is a disagreement a reader has no way to resolve -- so the strings are
        made here and both sides print them verbatim. ``column`` is the stable key a table
        header is written against; ``what`` is the row-specific name (the backbone's code,
        the enzyme's catalogue product) that a label needs and a column header cannot
        carry.

        ``—`` is "this well needs none of it", ``?`` is "nobody can say", and they are
        different: the first is the water well, the second an unpinned backbone.
        """
        if self.is_water:
            return [(key, what, "—") for key, what in
                    (("water", "water"), ("buffer", f"{self.buffer_stock_x:g}x buffer"),
                     ("vector", "vector"), ("enzyme", "enzyme"), ("ligase", "T4 ligase"))]
        names = (("water", "water", self.water_ul),
                 ("buffer", f"{self.buffer_stock_x:g}x buffer", self.buffer_ul),
                 ("vector", self.vector, self.vector_ul),
                 ("enzyme", self.assembly_product, self.assembly_ul),
                 ("ligase", "T4 ligase", self.t4_ligase_ul))
        return [(key, what, "?" if volume is None else f"{volume:.1f}")
                for key, what, volume in names]


def recipe_rows(policy: EchoPolicy, plan: MixPlan, mix_nl: Optional[float],
                vector_bp: Mapping[str, Optional[int]]) -> List[RecipeRow]:
    """What to pipette into every reagent well on the plate, one row per well.

    **Scaled to the MIX PLAN's ``load_ul``, not to the recipe's own.** They are two answers
    to one question and differ by ``mix_headroom_ul``: ``master_mix_recipe`` adds only the
    dead volume the plate cannot reach, while ``mix_plan`` adds the headroom on top so the
    well does not finish the run sitting on the survey threshold. The picklist, ``wells.md``
    and both plate maps all use the plan's, so a recipe printed at the recipe's own figure
    makes a mix that ends at exactly ``min_working_ul`` and the last transfers out of it can
    be skipped. Measured on r09 shipment 1: 25.8 against 30.8 µL.

    ``vector_bp`` maps a backbone code to its pinned length, or to ``None`` where the repo
    pins no map for it. That is reported in place (``RecipeRow.unpinned``) rather than
    dropped, because a missing row reads as a well that needs nothing loaded into it.
    """
    rows: List[RecipeRow] = []
    for entry in plan.wells:
        common = dict(at=entry.at, vector=entry.vector, enzyme=entry.enzyme,
                      reactions=entry.reactions, load_ul=entry.load_ul,
                      buffer_stock_x=policy.buffer_stock_x, reaction_ul=entry.reaction_ul)
        if entry.is_water:
            rows.append(RecipeRow(**common))
            continue
        length = vector_bp.get(entry.vector)
        if entry.reaction_ul is not None and length != policy.vector_bp(entry.vector):
            raise ValueError(f"{entry.at}: {entry.vector} length differs from the volume plan")
        if not length:
            rows.append(RecipeRow(**common,
                                  assembly_product=policy.assembly_product(entry.enzyme)))
            continue
        ng_ul = policy.vector_ng_per_ul(entry.vector)
        draw_nl = (policy.snap(entry.draw_ul * 1000 / entry.reactions)
                   if entry.reaction_ul is not None else mix_nl)
        if draw_nl is None:
            raise ValueError(f"{entry.at}: missing master mix draw")
        recipe = master_mix_recipe(policy, draw_nl, int(length), ng_ul,
                                   entry.reactions, entry.enzyme, reaction_ul=entry.reaction_ul)
        # The recipe is per `mix_nl`-worth of mix; the well is loaded to `load_ul`. Scaling
        # every component by the same factor is what makes the row make the volume its own
        # load column names.
        scale = entry.load_ul / (draw_nl / 1000.0)
        rows.append(RecipeRow(
            **common, vector_bp=int(length), vector_ng_ul=ng_ul,
            water_ul=recipe["water_ul"] * scale, buffer_ul=recipe["buffer_ul"] * scale,
            vector_ul=recipe["vector_ul"] * scale,
            assembly_ul=recipe["assembly_ul"] * scale,
            t4_ligase_ul=recipe["t4_ligase_ul"] * scale,
            assembly_product=policy.assembly_product(entry.enzyme)))
    return rows


def _check_preparation_excess(excess_pct: float) -> None:
    if not math.isfinite(excess_pct) or excess_pct < 0:
        raise ValueError("master-mix preparation_excess_pct must be finite and non-negative")


_RECIPE_VOLUMES = ("water_ul", "buffer_ul", "vector_ul", "assembly_ul", "t4_ligase_ul")


@dataclass(frozen=True)
class MixPreparation:
    """One tube to prepare, followed by its unchanged source-well aliquots.

    Source wells retain their own dead volume and headroom. Preparation excess stays in
    this tube; counting it as a source-well load would either overfill a well or spend
    the allowance before the first transfer. ``wells`` preserves the original rows so
    saved well recipes and maps never acquire tube-sized volumes.
    """

    wells: Tuple[RecipeRow, ...]
    excess_pct: float

    @property
    def vector(self) -> str:
        return self.wells[0].vector

    @property
    def reaction_ul(self) -> Optional[float]:
        return self.wells[0].reaction_ul

    @property
    def enzyme(self) -> str:
        return self.wells[0].enzyme

    @property
    def assembly_product(self) -> str:
        return self.wells[0].assembly_product

    @property
    def vector_ng_ul(self) -> Optional[float]:
        return self.wells[0].vector_ng_ul

    @property
    def buffer_stock_x(self) -> float:
        return self.wells[0].buffer_stock_x

    @property
    def reactions(self) -> int:
        return sum(row.reactions for row in self.wells)

    @property
    def unpinned(self) -> bool:
        return self.wells[0].unpinned

    @property
    def load_ul(self) -> float:
        return math.fsum(row.load_ul for row in self.wells)

    @property
    def prepare_ul(self) -> float:
        return self.load_ul * (1 + self.excess_pct / 100)

    def contents(self) -> str:
        return self.wells[0].contents()

    def component_volumes(self) -> List[Optional[float]]:
        """Unrounded tube ingredients, in the same order as ``RecipeRow.components``."""
        factor = 1 + self.excess_pct / 100
        return [None if any(getattr(row, field) is None for row in self.wells)
                else math.fsum(getattr(row, field) for row in self.wells) * factor
                for field in _RECIPE_VOLUMES]

    def components(self) -> List[Tuple[str, str, str]]:
        """Tube volumes at 0.01 µL, with rounding shared by every renderer.

        Independent ingredient rounding can print less than the printed total. Assign
        the remaining hundredths to the largest fractional remainders instead, keeping
        every ingredient within 0.01 µL of its exact amount and the printed sum exact.
        This changes presentation only; dosing and saved per-well recipes stay exact.
        """
        names = self.wells[0].components()
        volumes = self.component_volumes()
        if any(value is None for value in volumes):
            return [(key, name, "?") for key, name, _ in names]
        if not math.isclose(math.fsum(volumes), self.prepare_ul, rel_tol=1e-10,
                            abs_tol=1e-9):
            raise ValueError("master-mix ingredients do not sum to the preparation volume")
        units = [value * 100 for value in volumes]
        rounded = [math.floor(value) for value in units]
        # Match the displayed total exactly: rounding the binary float after multiplying
        # by 100 can take the opposite half-tie from formatting it at two decimals.
        total_hundredths = int(Decimal(f"{self.prepare_ul:.2f}") * 100)
        remaining = total_hundredths - sum(rounded)
        rank = sorted(range(len(units)), key=lambda i: units[i] - rounded[i], reverse=True)
        for i in rank[:remaining]:
            rounded[i] += 1
        return [(key, name, f"{amount / 100:.2f}")
                for (key, name, _), amount in zip(names, rounded)]


def preparation_rows(recipes: Sequence[RecipeRow], excess_pct: float) -> List[MixPreparation]:
    """Group identical formulations into one preparation tube, across source wells.

    A backbone name alone is insufficient: enzyme, stock concentration and ingredient
    proportions must also match. Plain water wells are loaded directly and do not mint
    a master mix. The percentage is explicit so rendering a saved run cannot borrow
    today's allowance. Old policies record zero when no allowance was planned.
    """
    _check_preparation_excess(excess_pct)
    grouped: Dict[tuple, List[RecipeRow]] = {}
    for row in recipes:
        if row.is_water:
            continue
        if not math.isfinite(row.load_ul) or row.load_ul <= 0:
            raise ValueError(f"master-mix well {row.at} must have a positive finite load")
        # Equivalent floating-point scaling of two aliquots must not split one recipe.
        # Twelve decimal places is far below the precision of any recorded stock.
        fractions = tuple(None if getattr(row, field) is None else
                          round(getattr(row, field) / row.load_ul, 12)
                          for field in _RECIPE_VOLUMES)
        key = (row.vector, row.reaction_ul, row.enzyme, row.vector_bp, row.vector_ng_ul,
               row.assembly_product, row.buffer_stock_x, fractions)
        grouped.setdefault(key, []).append(row)
    return [MixPreparation(tuple(rows), excess_pct) for rows in grouped.values()]


def mix_plan(vector_by_label: Mapping[str, str], mix_nl: Optional[float], water_nl: Mapping[str, float],
             policy: EchoPolicy, enzyme_by_vector: Mapping[str, str],
             taken: Sequence[SourceWell] = (),
             plate_of: Optional[Mapping[str, str]] = None,
             overwrite_reagent_wells: bool = False, *,
             reaction_ul_by_label: Optional[Mapping[str, float]] = None,
             mix_nl_by_label: Optional[Mapping[str, float]] = None) -> MixPlan:
    """Lay out the reagent wells, splitting a backbone's mix across as many as it needs.

    **A well that would be asked to hold more than ``max_working_ul`` is split, not
    reported.** The volume a mix well must hold is
    ``min_working_ul + mix_headroom_ul + draws``: the plate cannot reach the first, the run
    must not eat into the second, and only the third does any work. On the r09 plate at a
    2 uL reaction that was 20 + 5 + 47.85 = 72.85 uL for one backbone against a 65 uL well -- so
    one well per backbone cannot complete even a single run, and nothing said so, because
    the picklist is about what is DRAWN and never about what is LOADED.

    Splitting divides that backbone's constructs between wells as evenly as the reaction
    count allows. Every well of a split mix carries the same recipe and the same headroom;
    they are aliquots of the same preparation tube, not separately prepared mixes.

    ``water_nl`` is each construct's pad, so the water well is sized from what is actually
    drawn rather than from a guess. It gets the same headroom for the same reason -- it is
    the last well to be surveyed on many transfers.

    ``plate_of`` maps each construct to the DNA source plate supplying its reagents.
    Reagents are laid out per plate, with one water well and as many mix wells per
    backbone as its draws require. For multi-pass reactions the caller selects the final
    fragment plate. Omitting the mapping puts everything on one unnamed plate, which is
    what an order-time feasibility check has.

    **``taken`` is every well that holds something, not every well that holds something of
    OURS.** It used to be the second, which is not a distinction the reagent row can afford
    to get wrong: a delivered plate is SHARED, and on the r09 shipment 272 of its tubes were
    on it against our 83. All 272 are read and joined against, and then only ours reached
    this function -- so a well in the reagent row holding another lab's eBlock was invisible,
    and the instructions would have had somebody pipette master mix into it. Verified
    reachable 2026-08-27 by putting a foreign tube in P1: every check passed.

    An occupied well is **stepped over**, not refused. The row is walked from column 1 and
    the first free well wins, so the layout is the bottom row filling left to right and a
    neighbour's tubes just shift it along. Refusal is for running out of row.

    ``overwrite_reagent_wells`` uses occupied wells anyway, and is for the one case the
    check cannot see: a plate somebody has already run, whose platemap still lists tubes
    that are spent. It is a thing a person types, and it reaches the lock.
    """
    volumes = dict(reaction_ul_by_label or {})
    draws = dict(mix_nl_by_label or {})
    if policy.overflow_reaction_ul is not None:
        if mix_nl is not None or set(volumes) != set(vector_by_label) or set(draws) != set(volumes):
            raise ValueError("overflow plans require a volume and mix draw for every reaction")
    elif volumes or draws or mix_nl is None:
        raise ValueError("a fixed-volume plan requires one master mix draw")

    plate_of = dict(plate_of or {})
    # Over the union, not just the labels with a backbone: the water well is sized from what
    # is DRAWN from it, and a construct with a pad draws whether or not a mix serves it.
    # Sizing from `vector_by_label` alone left a well planned at zero draw that the picklist
    # then drew from, and `verify_picklist`'s reagent branch only tests the LOAD.
    on_plate: Dict[str, List[str]] = {}
    for label in list(vector_by_label) + [k for k in water_nl if k not in vector_by_label]:
        on_plate.setdefault(plate_of.get(label, ""), []).append(label)

    wells: List[MixWell] = []
    assignment: Dict[str, SourceWell] = {}
    water_for: Dict[str, SourceWell] = {}

    # Occupied wells include third-party addresses that never passed through a Job.
    occupied = {SourceWell(plate, well_name(well)) for plate, well in taken}
    skipped: Dict[str, List[str]] = {}

    for plate in sorted(on_plate):
        index = 0

        def next_well(plate=plate) -> SourceWell:
            """The next FREE well of the reagent row, walking from column 1.

            First-fit rather than a fixed offset, because what is free is a property of the
            delivered plate and not of the order. A neighbour's tube in P1 moves the mix to
            P2; it does not silently share the well with them.
            """
            nonlocal index
            while True:
                index += 1
                if index > policy.max_reagent_wells:
                    raise ValueError(
                        f"the reagent row {policy.reagent_row} on "
                        f"{plate or 'the source plate'} is walked to column "
                        f"{policy.max_reagent_wells} and ran out of free wells"
                        + (f" ({len(skipped.get(plate, []))} of them already hold tubes: "
                           f"{', '.join(skipped.get(plate, [])[:6])})" if skipped.get(plate)
                           else "")
                        + ". Raise `max_reagent_wells`, lower `mix_headroom_ul`, split the "
                          "order, or pass `--overwrite-reagent-wells` if those tubes are "
                          "spent.")
                at = SourceWell(plate, f"{policy.reagent_row}{index}")
                if at not in occupied or overwrite_reagent_wells:
                    return at
                skipped.setdefault(plate, []).append(at.well)

        # All formulations share the same allocator. Separate calls per volume
        # could assign the same physical well twice or lose part of the water load.
        groups: Dict[Tuple[str, Optional[float]], List[str]] = {}
        for label in on_plate[plate]:
            if label in vector_by_label:
                key = (str(vector_by_label[label]), volumes.get(label))
                groups.setdefault(key, []).append(label)

        for (code, volume), members in sorted(groups.items()):
            labels = sorted(members)
            enzyme = _enzyme_of(enzyme_by_vector, code)
            draw_nl = draws[labels[0]] if draws else mix_nl
            if draws and any(draws[label] != draw_nl for label in labels):
                raise ValueError(f"{code}: reactions sharing a master mix require equal draws")
            local = policy.at_volume(volume)
            headroom = local.mix_headroom_for(draw_nl / 1000.0, enzyme)
            room = policy.max_working_ul - policy.min_working_ul - headroom
            if room <= 0:
                raise ValueError(
                    f"a {policy.max_working_ul} uL well cannot hold {policy.min_working_ul} uL "
                    f"of dead volume plus {headroom:.2f} uL of headroom for {code} "
                    f"and still dispense anything. Lower `mix_headroom_ul` or use a larger "
                    f"source plate.")
            needed = _ceil_div(len(labels) * draw_nl / 1000.0, room)
            needed = max(1, min(needed, len(labels)))
            # Contiguous blocks rather than round-robin: a person loading a plate reads a
            # cloning-instructions table, and "these twelve constructs, that well" is a block.
            size = _ceil_div(len(labels), needed)
            if volume is not None:
                # Each destination takes one whole draw. An aggregate volume
                # covering n wells can still need n+1 after discretisation.
                size = min(size, math.floor(room * 1000.0 / draw_nl))
                if size < 1:
                    raise ValueError(f"{code}: a reagent well cannot supply one whole mix draw")
            for start in range(0, len(labels), size):
                chunk = labels[start:start + size]
                at = next_well()
                draw = len(chunk) * draw_nl / 1000.0
                wells.append(MixWell(
                    well=at.well, plate=at.plate, vector=code, enzyme=enzyme,
                    reactions=len(chunk), draw_ul=draw, reaction_ul=volume,
                    load_ul=policy.min_working_ul + headroom + draw))
                for label in chunk:
                    assignment[label] = at

        pads = [water_nl.get(label, 0.0) for label in on_plate[plate]]
        water_draw = sum(pads) / 1000.0
        # No well where nothing draws water. One plate can set the padding target for the
        # whole order and need no padding itself, and a reagent well nobody draws from is a
        # slot spent and a line telling the bench to pipette 25 uL that does nothing.
        if water_draw <= 0:
            continue
        at = next_well()
        # `mix_headroom_ul`, NOT `mix_headroom`: the water well is water, and the glycerol
        # term above is about the enzymes' fluid, not about a reagent row.
        wells.append(MixWell(well=at.well, plate=at.plate, vector="",
                             reactions=sum(1 for v in pads if v > 0),
                             draw_ul=water_draw,
                             load_ul=policy.min_working_ul + policy.mix_headroom_ul
                             + water_draw))
        water_for[plate] = at

    clash = sorted(str(w) for w in {w.at for w in wells} & occupied)
    if clash and not overwrite_reagent_wells:
        # Unreachable while `next_well` steps over occupied wells, which is when an
        # assertion is cheapest: the thing it guards is somebody pipetting master mix onto
        # another lab's DNA, and every other check here reasons about volumes.
        raise ValueError(
            f"reagent well(s) {clash} are already occupied on the delivered plate and were "
            f"assigned anyway. This is a bug in `mix_plan`, not a bad plate.")
    for entry in wells:
        if entry.load_ul > policy.max_working_ul:
            raise ValueError(
                f"reagent well {entry.at} would have to hold {entry.load_ul:.1f} uL "
                f"against a {policy.max_working_ul} uL maximum, and splitting did not fix "
                f"it. This is a bug in `mix_plan`, not a bad plate.")
    return MixPlan(wells=tuple(wells), mix_well_for=assignment,
                   water_well_for=water_for, reaction_ul_by_label=volumes,
                   mix_nl_by_label=draws)


def _enzyme_of(enzyme_by_vector: Mapping[str, str], code: str) -> str:
    """Which enzyme a backbone is cut with, or refuse.

    Never a fallback. The whole defect this replaces was a plate-wide BsaI standing in for
    whatever the vector actually named, so a default here would restore it wearing a
    different spelling -- and the symptom is a mix that cannot cut the DNA it is mixed
    with, which reads at the bench as a ligation that did not work.
    """
    enzyme = str(enzyme_by_vector.get(code) or "")
    if not enzyme:
        raise ValueError(
            f"nothing says which assembly enzyme backbone {code!r} is cut with, and the "
            f"mix for it cannot be dosed without one. It is `enzyme:` on that vector in "
            f"the `backbones:` block; pass it through rather than assuming, because "
            f"the assumption is a mix that cannot cut its own insert.")
    return enzyme


def _ceil_div(value: float, by: float) -> int:
    return max(1, int(math.ceil(value / by)))


def verify_picklist(rows: Sequence[Mapping[str, Any]], plan: MixPlan,
                    fragments_per_label: Mapping[str, int],
                    destinations_by_label: Mapping[str, str], policy: EchoPolicy, *,
                    source_plate: str, source_well: str, destination_well: str,
                    transfer_volume: str, pass_order: Sequence[str] = (),
                    destination_plate: Optional[str] = None) -> None:
    """Everything checkable about a finished picklist, before anybody pipettes from it.

    These run on the EMITTED ROWS, not on the arithmetic that produced them. That is the
    point: the volumes are already guaranteed by construction, and construction is exactly
    what changes. Each of these was reachable at some point in this module's history and
    none of them would have announced itself -- a picklist is a well-formed CSV whatever is
    wrong with it, and every well it names exists.

    **Every comparison is on ``(plate, well)``.** It used to be on the bare well, which is an
    address only while one plate is in play: two plates, and an eBlock sitting in P1 of the
    second is counted as a master-mix transfer, so a reaction reports one mix when it has
    none. That is a plate of empty vectors and it verifies clean.

    ``pass_order`` names the source plates in the order the bench mounts them, and changes
    check 4 from "one plate per reaction" to "the mix lands on the last of them". Empty --
    a single-pass plate, which is nearly every plate -- keeps the stricter form.
    """
    if destination_plate is None:
        from .plates import DESTINATION_PLATE
        destination_plate = DESTINATION_PLATE

    problems: List[str] = []
    by_dest: Dict[str, List[Tuple[SourceWell, float]]] = {}
    draw: Dict[SourceWell, float] = {}
    off_grid = 0
    for row in rows:
        dest = str(row[destination_well])
        if (plan.destination_plate is not None
                and row.get(destination_plate) != plan.destination_plate):
            problems.append(f"{dest}: expected destination plate {plan.destination_plate!r}, "
                            f"got {row.get(destination_plate)!r}")
        raw = row.get(transfer_volume)
        try:
            amount = float(raw)
        except (TypeError, ValueError, OverflowError) as exc:
            raise ValueError(f"{dest}: invalid transfer volume {raw!r}") from exc
        if isinstance(raw, bool) or not math.isfinite(amount) or amount <= 0:
            raise ValueError(f"{dest}: transfer volume must be positive and finite")
        source = SourceWell(str(row[source_plate]), str(row[source_well]))
        by_dest.setdefault(dest, []).append((source, amount))
        draw[source] = draw.get(source, 0.0) + amount / 1000.0
        if amount % policy.droplet_nl != 0:
            off_grid += 1

    rank = {name: i for i, name in enumerate(pass_order)}
    mix_wells = {w.at for w in plan.wells if not w.is_water}
    reagent_wells = {w.at: w for w in plan.wells}
    if policy.overflow_reaction_ul is not None:
        labels = set(destinations_by_label)
        if (set(plan.reaction_ul_by_label) != labels or set(plan.mix_nl_by_label) != labels
                or set(plan.mix_well_for) != labels):
            raise ValueError("the plan needs a volume and master mix for every destination")
    if destinations_by_label or policy.overflow_reaction_ul is not None:
        if (by_dest.keys() != set(destinations_by_label.values())
                or len({well_name(w) for w in by_dest}) != len(destinations_by_label)):
            problems.append("picklist destinations differ from the planned wells")

    for label, dest in destinations_by_label.items():
        volume = plan.reaction_ul_by_label.get(label, policy.reaction_ul)
        group = by_dest.get(dest, [])
        if not group:
            problems.append(f"{label}: no transfers at all into {dest}")
            continue

        # 1. exactly one mix transfer -- none is a reaction with no enzyme or backbone,
        #    two is a double dose, and both still produce a plausible plate.
        mixes = [(source, nl) for source, nl in group if source in mix_wells]
        if len(mixes) != 1:
            problems.append(f"{label}: {len(mixes)} master-mix transfers into {dest}, "
                            f"expected exactly 1")
        elif plan.reaction_ul_by_label:
            # Two different formulations can have identical draws. A correct
            # total therefore says nothing about which source well was used.
            where, draw_nl = mixes[0]
            if where != plan.mix_well_for[label] or reagent_wells[where].reaction_ul != volume:
                problems.append(f"{label}: {dest} draws the wrong master mix from {where}")
            if not math.isclose(draw_nl, plan.mix_nl_by_label[label], rel_tol=0, abs_tol=1e-6):
                problems.append(f"{label}: {dest} has the wrong master mix draw")

        # 2. never two DIFFERENT mixes -- two backbones into one reaction. Unreachable
        #    today, which is when an assertion is cheapest.
        if len({source for source, _ in mixes}) > 1:
            problems.append(f"{label}: {dest} draws from more than one master mix")

        # 3. every fragment present. A short reaction does not circularise, so it comes
        #    back as no colonies -- indistinguishable from a bad ligation.
        want = fragments_per_label.get(label)
        got = [source for source, _ in group if source not in reagent_wells]
        if want is not None and len(got) != want:
            problems.append(f"{label}: {len(got)} eBlock transfers into {dest}, "
                            f"expected {want}")
        if plan.nonmix_by_label:
            # Compare multisets so reordered rows are harmless but an extra
            # copy or a compensating change between two transfers is detected.
            actual = Counter((source, nl) for source, nl in group if source not in mix_wells)
            if actual != Counter(plan.nonmix_by_label.get(label, ())):
                problems.append(f"{label}: {dest} fragment or water transfers differ from plan")

        # 4. WHERE THE TRANSFERS SIT ACROSS PLATES. An ECHO draws from one source plate at
        #    a time, so a fragment or a mix on a plate the run is not addressing is simply
        #    not delivered -- and every check above still passes, because a mix from the
        #    WRONG plate's reagent row is still a well in `mix_wells`. This is the check the
        #    emitted-rows layer did not gain when the source well grew a plate.
        on_plates = {source.plate for source, _ in group}
        if not pass_order:
            if len(on_plates) > 1:
                problems.append(f"{label}: {dest} draws from source plates "
                                f"{sorted(on_plates)}, and one reaction is filled in one pass")
        else:
            # With a declared plate swap the reaction MAY span plates, and what has to hold
            # instead is that the mix is drawn on the last pass the well is touched on.
            # Until it lands the well is fragments in buffer: no enzyme, no ligase, no
            # backbone, so a run stopped halfway leaves it dead rather than short. Mix
            # first and a half-run plate cycles what it has and gives colonies, which is
            # the failure the one-plate rule exists to prevent -- so this is not a weaker
            # check, it is the same check for a plate that is filled in two goes.
            unranked = sorted(name for name in on_plates if name not in rank)
            if unranked:
                problems.append(f"{label}: {dest} draws from {unranked}, which the pass "
                                f"order does not name")
            else:
                fragment_pass = max((rank[source.plate] for source in got), default=None)
                mix_pass = min((rank[source.plate] for source, _ in mixes), default=None)
                if plan.reaction_ul_by_label and fragment_pass is not None and any(
                        rank[source.plate] != fragment_pass
                        for source, _ in group if source in reagent_wells):
                    problems.append(f"{label}: {dest} must draw reagents on its final fragment pass")
                if (fragment_pass is not None and mix_pass is not None
                        and mix_pass < fragment_pass):
                    problems.append(
                        f"{label}: {dest} is given its master mix on pass {mix_pass + 1} "
                        f"({pass_order[mix_pass]}) and its last fragment on pass "
                        f"{fragment_pass + 1} ({pass_order[fragment_pass]}), so the well "
                        f"can cycle while it is still short")

        # 5. the reaction lands on its nominal volume, read off the rows themselves.
        total = sum(nl for _, nl in group)
        if abs(total - volume * 1000.0) > 1e-6:
            problems.append(f"{label}: {dest} totals {total:.0f} nL, expected "
                            f"{volume * 1000:.0f}")

    # 6. droplets, over every row rather than per construct.
    if off_grid:
        problems.append(f"{off_grid} transfer(s) are not a whole "
                        f"{policy.droplet_nl:g} nL droplet")

    # 7. sufficiency: what each well is asked for over the intended runs, against what it
    #    can actually give up. This is the check whose absence let a 72.85 uL mix be
    #    emitted into a 65 uL well and reported as fine.
    for well, per_run in draw.items():
        if well in reagent_wells:
            entry = reagent_wells[well]
            if entry.load_ul > policy.max_working_ul:
                problems.append(f"reagent well {well} must hold {entry.load_ul:.1f} uL "
                                f"against a {policy.max_working_ul:.0f} uL maximum")
            # **The draw the rows actually ask for, against what the well can give up.**
            # Until this existed the reagent branch tested only the LOAD -- a number the
            # plan computed from its own reaction count -- so a well was checked against
            # what `mix_plan` intended to put in it and never against what the emitted rows
            # take out. The two agree only while the planner and the row emitter agree, and
            # they have already diverged once, for the water well (see `mix_plan`).
            #
            # ONE run, deliberately, where an eBlock well below is checked for
            # `intended_runs`. A reagent well is loaded to one run's draw plus dead volume
            # and headroom; the mix is made fresh because it carries enzyme, so a second
            # run means making it again rather than drawing it down twice. The asymmetry
            # is the intent, and stating it here is what stops it reading as an oversight.
            #
            # **THE HEADROOM IS SUBTRACTED, AND RECOMPUTED HERE RATHER THAN READ OFF THE
            # PLAN.** Both halves matter and the check is worthless without either.
            #
            # Not subtracting it made this branch VACUOUS: `mix_plan` sets
            # `load_ul = min_working + headroom + draw`, so `load - min_working` is
            # `headroom + draw` and `draw > headroom + draw` is false for every plate that
            # can be built. It could not have caught the flat `mix_headroom_ul: 5` standing
            # in for the 5.79 uL a 16.0%-glycerol mix actually needs -- the defect that put
            # 0.79 uL of every r09 mix well out of reach, most of a reaction on the two
            # small ones.
            #
            # And recomputed, because the point is to disagree with the planner. Reading
            # `entry`'s own headroom back would compare `mix_plan` against itself and pass
            # whatever it used; deriving it from the policy and this well's own per-reaction
            # mix volume is a second opinion, which is the only kind of check worth running
            # on emitted rows. A mix well loaded against a stale headroom now fails here.
            #
            # Water is aqueous and takes the configured floor: `draw_ul / reactions` is a
            # mix volume for a mix well (`len(chunk) * mix_nl` over `len(chunk)`, so splits
            # give the same answer as an unsplit well) and a MEAN PAD for the water well,
            # which is not a fluid volume and must never reach `mix_headroom_for`.
            local = policy.at_volume(entry.reaction_ul)
            headroom = (policy.mix_headroom_ul if entry.is_water
                        else local.mix_headroom_for(entry.draw_ul / entry.reactions,
                                                    entry.enzyme))
            usable = entry.load_ul - policy.min_working_ul - headroom
            if per_run > usable + 1e-9:
                problems.append(
                    f"reagent well {well} is loaded to {entry.load_ul:.1f} uL, of which "
                    f"{policy.min_working_ul:g} uL cannot be reached and {headroom:.2f} uL "
                    f"is the headroom it must finish holding, leaving {usable:.2f} uL "
                    f"drawable -- and the picklist draws {per_run:.2f} uL from it")
            continue
        # `policy.resuspension_ul` and NOT a parameter. It was a parameter, and the caller
        # passed `policy.eblock_load_ul` -- a config key that meant the load volume while a
        # driver flag independently meant the resuspension volume and set every transfer
        # above. One number now, so this compares the plate against itself.
        # **THIS is the run-count floor, and it is derived rather than pinned.** What a
        # tube must hold is the dead volume the plate cannot reach plus what the run
        # actually draws out of it, times the number of runs -- and the draw is a property
        # of this plate, known only here. `echo.yaml` carried a `min_resuspension_ul: 30`
        # for a while, which was a guess at this answer written down in the one place that
        # cannot see the draws.
        needed = policy.min_working_ul + per_run * policy.intended_runs
        if needed > policy.resuspension_ul:
            problems.append(
                f"eBlock well {well} draws {per_run:.3f} uL/run, so "
                f"{policy.intended_runs} run(s) need {needed:.1f} uL in the tube "
                f"({policy.min_working_ul:g} uL the plate cannot reach + "
                f"{per_run * policy.intended_runs:.1f} uL drawn) and "
                f"`dosing.resuspension_ul` is {policy.resuspension_ul:.1f} uL. "
                # **THE REMEDY IS ONLY OFFERED WHERE THE PLATE CAN TAKE IT.** Above
                # `max_working_ul` the well is overfilled, and `EchoPolicy.from_mapping`
                # refuses that volume at construction -- so "resuspend into 68 uL" on a 65 uL
                # plate is advice that cannot be followed, and following it as far as it goes
                # is 66 uL of TE into a 65 uL well, the failure that cost another group a
                # run. A refusal that names an impossible fix reads as a fix.
                #
                # ROUNDED UP where it IS offered. `:.0f` rounds to nearest, so a well needing
                # 24.5 was told to resuspend into 24 -- a volume that fails this same check on
                # the next run. A remedy that does not remedy is worse than no number.
                + (f"Resuspend into at least {math.ceil(needed)} uL, or lower "
                   f"`dosing.intended_runs`"
                   if math.ceil(needed) <= policy.max_working_ul else
                   f"No resuspension volume fixes this: {math.ceil(needed)} uL is more than "
                   f"the {policy.max_working_ul:g} uL a {policy.source_plate_type} well "
                   f"holds. Lower `dosing.intended_runs`, or dose less per run -- this well "
                   f"is drawn hard because its eBlock is dilute or its fragment is long"))

    if problems:
        raise ValueError("the picklist does not verify:\n  " + "\n  ".join(problems[:20]))

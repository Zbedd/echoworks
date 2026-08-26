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

Here the mix is derived from the set of vectors the order actually names, and its wells are
allocated from that sorted set (``mix_plan``). There is no well name to type, so there is
nothing to type twice. That is the whole fix: the bad state is unrepresentable rather than
detected.

The constants are transcribed in ``configs/order/echo.yaml`` from the lab's ECHO calculator
(the "4 Fragments - 2 uL" sheet of the GGA calculations workbook, which is unpublished and
not in the repo). Read that file's comments before changing a number here; several sit
against instrument limits rather than preferences, and each carries the arithmetic that
reproduces the workbook's own cells so the transcription can be re-checked without it.

**How many mixes a plate needs: one per backbone, and water is what makes that possible.**
``mm_nl`` draws the mix as the remainder to ``reaction_ul``, which is only coherent across
constructs that draw the same volume -- so every construct is first padded with water up to
the plate's largest insert (``pad_target_nl``). On the r09 plate that is four mix wells
rather than the twelve one-per-insert-total would need, which matters in reagent rather than
in correctness: each reagent well strands ``min_working_ul`` plus ``mix_headroom_ul`` of
enzyme it can never reach. ``check_mix_is_coherent`` remains as the guard that padding
actually happened.

**A backbone whose mix will not fit one well is split across several** (``mix_plan``), each
carrying the same recipe and the same headroom. LM1371's 33 reactions on r09 need
20 + 5 + 47.85 = 72.85 uL against a 65 uL well, so one well per backbone cannot complete even
a single run -- and nothing said so, because a picklist is about what is DRAWN and never
about what is LOADED.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Dict, List, Mapping, NamedTuple, Optional, Sequence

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
    #: What a mix well still holds when the run ends, on top of ``min_working_ul``. Zero
    #: would land the last transfer exactly on the survey threshold.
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
    #: The backbone miniprep, assumed. A scalar serves every backbone; a mapping gives one
    #: per code. Unlike a well, a concentration MAY legitimately repeat, so a mapping here
    #: carries none of the risk ``vector_well`` did.
    vector_stock_ng_ul: Any
    #: Runs expected from one fill, and how much the bench loads each eBlock well. Read
    #: only by the sufficiency checks -- neither ever changes a transfer volume.
    intended_runs: int
    eblock_load_ul: float
    #: **The mix's fixed components are PROPORTIONAL TO THE REACTION, not constants.** The
    #: worksheet computes buffer as ``B9/10`` and each enzyme as ``(units per uL of reaction
    #: / stock activity) * B9``, all in terms of the reaction volume -- so pinning the three
    #: volumes, as an earlier draft of this file did, silently keeps 2 uL doses in a 1 uL
    #: reaction and runs it at 2x buffer and 2x enzyme.
    #:
    #: Verified against both of the lab's worksheets, which disagree on reaction volume and
    #: agree on these: at 2 uL the derivation gives buffer 0.200, BsaI 0.120, ligase 0.200
    #: -- the three numbers the 2 uL sheet states -- and at 1 uL it gives the halves the
    #: 1 uL sheet uses. That agreement is also what settles the enzyme-unit question this
    #: file previously recorded as unresolved: the worksheets' "Units / rxn" column is
    #: **per uL of reaction**, which is why 1.2 there is 2.4 U in a 2 uL reaction.
    buffer_stock_x: float
    bsai_u_per_ul_rxn: float
    t4_ligase_u_per_ul_rxn: float
    #: Recorded, never applied. Glycerol-bearing fluid transfers differently under acoustic
    #: dispensing than the aqueous calibration assumes, but the worksheet's correction table
    #: has ambiguous units (``configs/order/echo.yaml``), and a correction applied in the
    #: wrong unit is a volume error that looks like a volume.
    mm_glycerol_pct: float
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

    def _stock_u_per_ul(self, reagent: str) -> float:
        """A reagent's stock activity, from ``reagents:``, or raise.

        Read rather than hardcoded so a substituted lot changes one config line, and
        refused rather than defaulted because a guessed activity is an enzyme dose nobody
        chose -- and one that every downstream number would report as ordinary.
        """
        entry = (self.reagents or {}).get(reagent) or {}
        value = entry.get("u_per_ul")
        if value is None:
            raise ValueError(
                f"echo policy has no `reagents.{reagent}.u_per_ul`, so its volume in the "
                f"master mix cannot be computed. Add the stock activity rather than "
                f"pinning a volume, which would stop scaling with the reaction.")
        return float(value)

    def vector_ng_per_ul(self, code: str) -> float:
        """This backbone's miniprep concentration.

        A scalar serves every backbone; a mapping may name one per code, with ``default``
        as the fallback. A missing code with no default raises rather than guessing -- the
        concentration decides how much of the mix is vector, so a guess is a backbone dose
        nobody chose and one that no transfer volume would reveal.

        **A named code whose value is null is a refusal, not a hole to fall through**, and
        it is how this config records a backbone nobody has quantified. The distinction
        matters because the failure it prevents is silent in both directions: too little
        vector under-doses the ligation, too much over-doses it, and either way the mix is
        made, the plate cycles and the picklist is byte-identical. A number that was never
        measured is worse than no number, so ``null`` says so out loud and stops the run in
        front of whoever is preparing it.
        """
        stock = self.vector_stock_ng_ul
        if not isinstance(stock, Mapping):
            return float(stock)
        for key in (code, "default"):
            if key in stock:
                value = stock[key]
                if value is None:
                    raise ValueError(
                        f"`vector_stock_ng_ul` names {code!r} with no value, which is how "
                        f"this config records a backbone whose miniprep has not been "
                        f"quantified. Nanodrop it and put the number in "
                        f"`configs/order/echo.yaml`, or point `--echo-config` at a copy "
                        f"carrying today's preps. It decides the vector/water split in "
                        f"every mix well; no transfer volume would show it was wrong."
                        + ("" if key == code else f" (matched via `default`, not {code!r}.)"))
                return float(value)
        raise ValueError(
            f"`vector_stock_ng_ul` names {sorted(stock)} and not {code!r}, and has no "
            f"`default`. Add the miniprep concentration for that backbone.")

    @property
    def buffer_ul(self) -> float:
        """1x buffer from an n-fold stock: the worksheet's ``=B9/10``."""
        return self.reaction_ul / self.buffer_stock_x

    @property
    def bsai_ul(self) -> float:
        return (self.bsai_u_per_ul_rxn / self._stock_u_per_ul("bsai_hfv2")) * self.reaction_ul

    @property
    def t4_ligase_ul(self) -> float:
        return (self.t4_ligase_u_per_ul_rxn
                / self._stock_u_per_ul("t4_ligase")) * self.reaction_ul

    @property
    def mm_fixed_ul(self) -> float:
        """Buffer + BsaI + ligase. Derived, and kept out of ``to_params``: a sum emitted
        beside its own parts is a fourth number that can disagree with them."""
        return self.buffer_ul + self.bsai_ul + self.t4_ligase_ul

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
            mix_headroom_ul=float(source["mix_headroom_ul"]),
            reagent_row=str(source["reagent_row"]),
            max_reagent_wells=int(source["max_reagent_wells"]),
            destination_plate_type=str(destination["type"]),
            reaction_ul=float(dosing["reaction_ul"]),
            da_per_bp=float(dosing["da_per_bp"]),
            end_correction_da=float(dosing["end_correction_da"]),
            insert_fmol_per_ul_rxn=float(dosing["insert_fmol_per_ul_rxn"]),
            vector_ratio=float(dosing["vector_ratio"]),
            eblock_stock_ng_ul=float(dosing["eblock_stock_ng_ul"]),
            vector_stock_ng_ul=(dict(dosing["vector_stock_ng_ul"])
                                if isinstance(dosing["vector_stock_ng_ul"], Mapping)
                                else float(dosing["vector_stock_ng_ul"])),
            intended_runs=int(dosing["intended_runs"]),
            eblock_load_ul=float(dosing["eblock_load_ul"]),
            buffer_stock_x=float(mix["buffer_stock_x"]),
            bsai_u_per_ul_rxn=float(mix["bsai_u_per_ul_rxn"]),
            t4_ligase_u_per_ul_rxn=float(mix["t4_ligase_u_per_ul_rxn"]),
            mm_glycerol_pct=float(mix["glycerol_pct"]),
            reagents=dict(entry.get("reagents") or {}),
        )
        # A `cycling:` block in `entry` is READ AND DROPPED, not refused. Every lock written
        # before the incubation moved out of the config carries one, and every one of those
        # orders is still re-emitted from its own lock; refusing would mean a placed plate
        # could no longer have a worksheet built for it. It does not reach `to_params`, so
        # it never propagates into a new lock.
        if policy.droplet_nl <= 0:
            raise ValueError("echo policy `droplet_nl` must be positive")
        if policy.buffer_stock_x <= 0:
            raise ValueError("echo policy `buffer_stock_x` must be positive")
        if policy.mm_fixed_ul >= policy.reaction_ul:
            raise ValueError(
                f"buffer and enzymes total {policy.mm_fixed_ul:.3f} uL before the vector, "
                f"which does not fit in a {policy.reaction_ul} uL reaction")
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
                             "max_working_ul": self.max_working_ul,
                             "mix_headroom_ul": self.mix_headroom_ul,
                             "reagent_row": self.reagent_row,
                             "max_reagent_wells": self.max_reagent_wells},
            "destination_plate": {"type": self.destination_plate_type},
            "dosing": {"reaction_ul": self.reaction_ul,
                       "da_per_bp": self.da_per_bp,
                       "end_correction_da": self.end_correction_da,
                       "insert_fmol_per_ul_rxn": self.insert_fmol_per_ul_rxn,
                       "vector_ratio": self.vector_ratio,
                       "eblock_stock_ng_ul": self.eblock_stock_ng_ul,
                       "vector_stock_ng_ul": (dict(self.vector_stock_ng_ul)
                                              if isinstance(self.vector_stock_ng_ul, Mapping)
                                              else self.vector_stock_ng_ul),
                       "intended_runs": self.intended_runs,
                       "eblock_load_ul": self.eblock_load_ul},
            "master_mix": {"buffer_stock_x": self.buffer_stock_x,
                           "bsai_u_per_ul_rxn": self.bsai_u_per_ul_rxn,
                           "t4_ligase_u_per_ul_rxn": self.t4_ligase_u_per_ul_rxn,
                           "glycerol_pct": self.mm_glycerol_pct},
            "reagents": dict(self.reagents),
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

    **Resolved 2026-08-16 by water padding rather than by binning** (``docs/TODO.md`` 11b):
    ``plates.picklist`` tops every construct up to the plate's largest insert before this
    runs, so the volumes it compares are equal by construction. This is kept as the guard
    that the padding happened -- the failure it describes is silent, so the check outlives
    the scheme it was written to block.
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


def pad_target_nl(insert_nl: Mapping[str, float]) -> float:
    """The insert volume every construct is padded up to: the largest on the plate.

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
                      vector_ng_per_ul: float, reactions: int) -> Dict[str, float]:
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
    mix_ul = mix_nl / 1000.0
    per_rxn_vector = policy.vector_ul(vector_bp, vector_ng_per_ul)
    water = mix_ul - policy.mm_fixed_ul - per_rxn_vector
    if water < 0:
        raise ValueError(
            f"a backbone at {vector_ng_per_ul} ng/uL needs {per_rxn_vector:.3f} uL to "
            f"deliver {policy.vector_fmol} fmol, which does not fit in the "
            f"{mix_ul - policy.mm_fixed_ul:.3f} uL left in a {mix_ul:.3f} uL mix. "
            f"Concentrate the miniprep, or raise the reaction volume.")
    used = mix_ul * reactions
    load = used + policy.min_working_ul
    if load > policy.max_working_ul:
        raise ValueError(
            f"{reactions} reactions need {used:.1f} uL of mix, which with the "
            f"{policy.min_working_ul} uL the plate cannot reach is {load:.1f} uL against a "
            f"{policy.max_working_ul} uL well. Split this mix across wells.")
    return {"vector_ul": per_rxn_vector, "water_ul": water, "buffer_ul": policy.buffer_ul,
            "bsai_ul": policy.bsai_ul, "t4_ligase_ul": policy.t4_ligase_ul,
            "used_ul": used, "load_ul": load}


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

    def by_well(self, at: SourceWell) -> MixWell:
        for entry in self.wells:
            if entry.at == at:
                return entry
        raise KeyError(at)


def mix_plan(vector_by_label: Mapping[str, str], mix_nl: float, water_nl: Mapping[str, float],
             policy: EchoPolicy, taken: Sequence[SourceWell] = (),
             plate_of: Optional[Mapping[str, str]] = None) -> MixPlan:
    """Lay out the reagent wells, splitting a backbone's mix across as many as it needs.

    **A well that would be asked to hold more than ``max_working_ul`` is split, not
    reported.** The volume a mix well must hold is
    ``min_working_ul + mix_headroom_ul + draws``: the plate cannot reach the first, the run
    must not eat into the second, and only the third does any work. On the r09 plate at a
    2 uL reaction that is 20 + 5 + 47.85 = 72.85 uL for LM1371 against a 65 uL well -- so
    one well per backbone cannot complete even a single run, and nothing said so, because
    the picklist is about what is DRAWN and never about what is LOADED.

    Splitting divides that backbone's constructs between wells as evenly as the reaction
    count allows. Every well of a split mix carries the same recipe and the same headroom;
    they are the same mix in two tubes, not two mixes.

    ``water_nl`` is each construct's pad, so the water well is sized from what is actually
    drawn rather than from a guess. It gets the same headroom for the same reason -- it is
    the last well to be surveyed on many transfers.

    ``plate_of`` maps each construct to the source plate its fragments are on, and reagents
    are laid out **per plate**: one water well and one mix well per backbone on each plate
    that has reactions. That is not a convenience -- a reaction draws its eBlocks and its
    mix into one destination well in one pass, so a mix on a plate the run is not addressing
    is a reaction with no enzyme. Omitting it puts everything on one unnamed plate, which is
    what an order-time feasibility check has.
    """
    capacity = policy.max_working_ul - policy.min_working_ul - policy.mix_headroom_ul
    if capacity <= 0:
        raise ValueError(
            f"a {policy.max_working_ul} uL well cannot hold {policy.min_working_ul} uL of "
            f"dead volume plus {policy.mix_headroom_ul} uL of headroom and still dispense "
            f"anything. Lower `mix_headroom_ul` or use a larger source plate.")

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

    for plate in sorted(on_plate):
        index = 0

        def next_well(plate=plate) -> SourceWell:
            nonlocal index
            index += 1
            if index > policy.max_reagent_wells:
                raise ValueError(
                    f"the reagent row {policy.reagent_row} on "
                    f"{plate or 'the source plate'} is allowed "
                    f"{policy.max_reagent_wells} wells and this plate needs more. Raise "
                    f"`max_reagent_wells`, lower `mix_headroom_ul`, or split the order.")
            return SourceWell(plate, f"{policy.reagent_row}{index}")

        by_vector: Dict[str, List[str]] = {}
        for label in on_plate[plate]:
            if label in vector_by_label:
                by_vector.setdefault(str(vector_by_label[label]), []).append(label)

        for code in sorted(by_vector):
            labels = sorted(by_vector[code])
            needed = _ceil_div(len(labels) * mix_nl / 1000.0, capacity)
            needed = max(1, min(needed, len(labels)))
            # Contiguous blocks rather than round-robin: a person loading a plate reads a
            # cloning-instructions table, and "these twelve constructs, that well" is a block.
            size = _ceil_div(len(labels), needed)
            for start in range(0, len(labels), size):
                chunk = labels[start:start + size]
                at = next_well()
                draw = len(chunk) * mix_nl / 1000.0
                wells.append(MixWell(
                    well=at.well, plate=at.plate, vector=code, reactions=len(chunk),
                    draw_ul=draw,
                    load_ul=policy.min_working_ul + policy.mix_headroom_ul + draw))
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
        wells.append(MixWell(well=at.well, plate=at.plate, vector="",
                             reactions=sum(1 for v in pads if v > 0),
                             draw_ul=water_draw,
                             load_ul=policy.min_working_ul + policy.mix_headroom_ul + water_draw))
        water_for[plate] = at

    clash = sorted(str(w) for w in {w.at for w in wells} & set(taken))
    if clash:
        raise ValueError(
            f"reagent well(s) {clash} already hold an eBlock. The reagents share the "
            f"synthesised plate; split the order across two source plates.")
    for entry in wells:
        if entry.load_ul > policy.max_working_ul:
            raise ValueError(
                f"reagent well {entry.at} would have to hold {entry.load_ul:.1f} uL "
                f"against a {policy.max_working_ul} uL maximum, and splitting did not fix "
                f"it. This is a bug in `mix_plan`, not a bad plate.")
    return MixPlan(wells=tuple(wells), mix_well_for=assignment,
                   water_well_for=water_for)


def _ceil_div(value: float, by: float) -> int:
    import math

    return max(1, int(math.ceil(value / by)))


def verify_picklist(rows: Sequence[Mapping[str, Any]], plan: MixPlan,
                    fragments_per_label: Mapping[str, int],
                    destinations_by_label: Mapping[str, str], policy: EchoPolicy, *,
                    source_plate: str, source_well: str, destination_well: str,
                    transfer_volume: str, eblock_load_ul: float) -> None:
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
    """
    problems: List[str] = []
    by_dest: Dict[str, List[Mapping[str, Any]]] = {}
    for row in rows:
        by_dest.setdefault(str(row[destination_well]), []).append(row)

    def at(row) -> SourceWell:
        return SourceWell(str(row[source_plate]), str(row[source_well]))

    mix_wells = {w.at for w in plan.wells if not w.is_water}
    reagent_wells = {w.at for w in plan.wells}

    for label, dest in destinations_by_label.items():
        group = by_dest.get(dest, [])
        if not group:
            problems.append(f"{label}: no transfers at all into {dest}")
            continue

        # 1. exactly one mix transfer -- none is a reaction with no enzyme or backbone,
        #    two is a double dose, and both still produce a plausible plate.
        mixes = [r for r in group if at(r) in mix_wells]
        if len(mixes) != 1:
            problems.append(f"{label}: {len(mixes)} master-mix transfers into {dest}, "
                            f"expected exactly 1")

        # 2. never two DIFFERENT mixes -- two backbones into one reaction. Unreachable
        #    today, which is when an assertion is cheapest.
        if len({at(r) for r in mixes}) > 1:
            problems.append(f"{label}: {dest} draws from more than one master mix")

        # 3. every fragment present. A short reaction does not circularise, so it comes
        #    back as no colonies -- indistinguishable from a bad ligation.
        want = fragments_per_label.get(label)
        got = [r for r in group if at(r) not in reagent_wells]
        if want is not None and len(got) != want:
            problems.append(f"{label}: {len(got)} eBlock transfers into {dest}, "
                            f"expected {want}")

        # 4. ONE SOURCE PLATE per reaction. An ECHO draws a destination well's transfers
        #    in one pass, so a fragment or a mix on a plate the pass is not addressing is
        #    simply not delivered -- and every check above still passes, because a mix from
        #    the WRONG plate's reagent row is still a well in `mix_wells`. This is the check
        #    the emitted-rows layer did not gain when the source well grew a plate.
        on_plates = {at(r).plate for r in group}
        if len(on_plates) > 1:
            problems.append(f"{label}: {dest} draws from source plates "
                            f"{sorted(on_plates)}, and one reaction is filled in one pass")

        # 5. the reaction lands on its nominal volume, read off the rows themselves.
        total = sum(float(r[transfer_volume]) for r in group)
        if abs(total - policy.reaction_ul * 1000.0) > 1e-6:
            problems.append(f"{label}: {dest} totals {total:.0f} nL, expected "
                            f"{policy.reaction_ul * 1000:.0f}")

    # 6. droplets, over every row rather than per construct.
    bad = [r for r in rows if float(r[transfer_volume]) % policy.droplet_nl != 0]
    if bad:
        problems.append(f"{len(bad)} transfer(s) are not a whole "
                        f"{policy.droplet_nl:g} nL droplet")

    # 7. sufficiency: what each well is asked for over the intended runs, against what it
    #    can actually give up. This is the check whose absence let a 72.85 uL mix be
    #    emitted into a 65 uL well and reported as fine.
    draw: Dict[SourceWell, float] = {}
    for row in rows:
        draw[at(row)] = draw.get(at(row), 0.0) + float(row[transfer_volume]) / 1000.0
    for well, per_run in sorted(draw.items()):
        if well in reagent_wells:
            entry = plan.by_well(well)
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
            usable = entry.load_ul - policy.min_working_ul
            if per_run > usable + 1e-9:
                problems.append(
                    f"reagent well {well} is loaded to {entry.load_ul:.1f} uL, of which "
                    f"{usable:.1f} uL sits above the {policy.min_working_ul:g} uL the "
                    f"plate cannot reach, and the picklist draws {per_run:.1f} uL from it")
            continue
        needed = policy.min_working_ul + per_run * policy.intended_runs
        if needed > eblock_load_ul:
            problems.append(
                f"eBlock well {well} draws {per_run:.3f} uL/run, so "
                f"{policy.intended_runs} runs need {needed:.1f} uL loaded and the plate "
                f"is filled to {eblock_load_ul:.1f} uL")

    if problems:
        raise ValueError("the picklist does not verify:\n  " + "\n  ".join(problems[:20]))

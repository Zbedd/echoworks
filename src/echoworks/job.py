"""The one thing both front doors agree on: DNA in wells, and which pieces go in which tube.

A ``Job`` is what ``echoworks.build`` consumes, and it is the *only* thing it consumes.
Two very different callers produce one:

* ``echoworks_io.read`` -- a lab member's source sheet, recipe and config;
* ``protease_redesign.order.echo_adaptor`` -- a bought order's parquet, its lock, and the
  sequence join against the platemap that came back.

Neither is privileged and neither imports the other. **Both are outside this package's
core**, which is what keeps a vendor renaming a column from being able to reach the
arithmetic: by the time anything here runs, there is no file and no column, only tubes.

## Why a dataclass rather than a widening argument list

``plates.picklist_parts`` already takes placements, three mappings, a destination plate, a
policy, an occupancy list and two flags. Every caller assembled those separately, and two
call sites assembling nine arguments is how they end up assembling them *differently* --
which is this repo's characteristic failure with the volumes left intact. One frozen object
makes the assembly happen once and makes "what does a run need?" answerable by reading a
class instead of a signature.

It also makes the seam **checkable**. ``__post_init__`` refuses a job that could not be
built, and those refusals matter more than they look, because they replace something the
lab's door does not have. An order joins its tubes to the delivered platemap **by sequence**
(``order.worksheet.match``) -- the DNA *is* the tube, so a name that moved cannot mislead it.
A lab member has only names, and a name is a string somebody typed. So the refusals below
are the standalone door's substitute for that join, and they are deliberately strict: a
recipe naming a tube that is not on the sheet is a reaction that would be dosed short, cycle
anyway and give colonies.

## What is deliberately NOT in here

**Concentration is per tube and may be absent.** ``Tube.ng_per_ul`` of ``None`` means "dose
this off the config's assumed stock", which is a real state -- a platemap with no yield
column is a real shipment -- but it is one somebody has to choose out loud, so ``build``
reports it rather than silently averaging or defaulting. Measured on r09 shipment 1, the
assumption was wrong for 55 of 73 delivered tubes.

**Fragment ORDER inside a reaction is carried and not used for dosing.** Each fragment is
dosed to its own fmol target from its own length, so the order changes nothing about the
volumes. It is kept because it is how a person reads a recipe, and because a future
fidelity check needs to know which end is which.

**``notes`` is opaque and is never interpreted.** It is how a caller gets something into the
bench documents that this package has no business understanding -- the capping route for an
OaAEP1 order, an internal cut site, a warning about a substrate. It is excluded from
``dosing_key`` for exactly that reason: it changes no volume, so two jobs differing only in
notes describe the same plate.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

from .echo import EchoPolicy, SourceWell, well_name
from .plates import Placement


class JobError(ValueError):
    """A job that cannot be built. Every one of these is a plate that would be wrong."""


@dataclass(frozen=True)
class Tube:
    """One physical well of DNA, as it exists now -- not as anybody proposed it.

    ``plate`` is the plate's **name**, the string written on the rack and matched by the
    instrument against its deck, never an index. An order's own plate numbering is a
    proposal that the vendor overwrote; on both r09 shipments every single tube moved.
    """

    name: str
    plate: str
    well: str
    bp: int
    #: ``None`` means "no measurement" -- dose from ``EchoPolicy.eblock_stock_ng_ul`` and
    #: say so. Not a default: a tube dosed off an assumption nobody chose is the whole
    #: class of defect this package exists to prevent.
    ng_per_ul: Optional[float] = None
    #: The DNA, where the caller has it. **Optional, and nothing here doses from it** --
    #: ``bp`` is what sets a volume, and a source sheet may carry a length and no sequence.
    #: It is carried because a caller that HAS the bases should not have to hand them
    #: separately to whatever draws a plate map or writes a table, and because a future
    #: fidelity check digests them. Checked against ``bp`` when both are present, since two
    #: statements of one fact that nothing compares is how they come to disagree.
    sequence: Optional[str] = None

    def __post_init__(self):
        object.__setattr__(self, "well", well_name(self.well))

    @property
    def at(self) -> SourceWell:
        return SourceWell(self.plate, self.well)


@dataclass(frozen=True)
class Reaction:
    """One assembly, in one destination well. **Never two constructs in one tube.**

    Overhangs are properties of the junction rather than of the design, so pooling two
    designs cut at the same boundaries yields chimeras nobody asked for. One reaction per
    row, and ``destination`` is unique across a job.
    """

    label: str
    destination: str
    backbone: str
    #: Tube names, in the order a person reads them. Dosing does not depend on the order --
    #: each fragment gets its own fmol from its own length -- but a recipe does.
    fragments: Tuple[str, ...]

    def __post_init__(self):
        object.__setattr__(self, "destination", well_name(self.destination))


@dataclass(frozen=True)
class Backbone:
    """A vector, reduced to the three things that dose a reaction.

    **``bp`` and ``ng_per_ul`` decide the recipe and never a transfer**, which is precisely
    why a wrong value here is invisible: every row of the picklist is byte-identical
    whatever the backbone concentration is, and only the mix well's water/vector split
    moves. ``None`` for either is a refusal when this backbone is used, not a fallback --
    see ``EchoPolicy.vector_ng_per_ul`` for the same argument at the config layer.
    """

    code: str
    enzyme: str
    bp: Optional[int] = None
    ng_per_ul: Optional[float] = None


@dataclass(frozen=True)
class Job:
    """Everything one plate's worth of pipetting is computed from."""

    tubes: Tuple[Tube, ...]
    reactions: Tuple[Reaction, ...]
    backbones: Mapping[str, Backbone]
    policy: EchoPolicy
    destination_plate: str
    #: Every well of the source plates that holds *something*, ours or anyone else's. A
    #: delivered plate is shared -- 272 tubes on r09's against our 83 -- and the reagent row
    #: is a physical part of it, so a neighbour's tube in P1 is a well the mix must not be
    #: pipetted into. Our own tubes are added automatically; this is for everything else.
    occupied: Tuple[SourceWell, ...] = ()
    overwrite_reagent_wells: bool = False
    #: The source plates in the order the bench mounts them, and the only thing that lets a
    #: reaction draw fragments from more than one. **Empty means one pass**, and a reaction
    #: whose fragments are on two plates is then refused below -- which is right wherever
    #: the plates are a proposal rather than a rack somebody is holding.
    #:
    #: Declared and never inferred: nothing in a set of tubes says which plate goes on
    #: first, and the answer decides which pass every master mix is drawn on. It is in
    #: ``dosing_key`` for that reason -- it moves no droplet and it moves every reagent.
    pass_order: Tuple[str, ...] = ()
    #: Rendered verbatim into the bench documents, never interpreted. See the module
    #: docstring for why it is excluded from ``dosing_key``.
    notes: Mapping[str, Any] = field(default_factory=dict)

    def __post_init__(self) -> None:
        problems: List[str] = []

        by_name: Dict[str, Tube] = {}
        for tube in self.tubes:
            if tube.name in by_name:
                # The standalone door's substitute for the sequence join: two rows under one
                # name cannot be told apart, and a recipe naming that tube would draw from
                # whichever the reader happened to keep.
                problems.append(f"two tubes are both called {tube.name!r} "
                                f"({by_name[tube.name].at} and {tube.at})")
            by_name[tube.name] = tube
            if tube.bp <= 0:
                problems.append(f"tube {tube.name!r} is {tube.bp} bp, which cannot be dosed")
            if tube.ng_per_ul is not None and tube.ng_per_ul <= 0:
                problems.append(f"tube {tube.name!r} is at {tube.ng_per_ul} ng/uL")
            if tube.sequence is not None and len(tube.sequence) != tube.bp:
                problems.append(
                    f"tube {tube.name!r} says {tube.bp} bp and carries "
                    f"{len(tube.sequence)} bases. One of them is wrong, and the volume "
                    f"would be dosed from the other.")

        at_well: Dict[SourceWell, str] = {}
        for tube in self.tubes:
            if tube.at in at_well and at_well[tube.at] != tube.name:
                problems.append(f"{tube.at} holds both {at_well[tube.at]!r} and "
                                f"{tube.name!r}, and one well holds one tube")
            at_well[tube.at] = tube.name

        seen_label, seen_dest = {}, {}
        for reaction in self.reactions:
            if reaction.label in seen_label:
                problems.append(f"two reactions are both called {reaction.label!r}")
            seen_label[reaction.label] = reaction
            if reaction.destination in seen_dest:
                problems.append(
                    f"{reaction.label!r} and {seen_dest[reaction.destination]!r} are both "
                    f"assembled in {reaction.destination} -- one reaction per well, "
                    f"never two")
            seen_dest[reaction.destination] = reaction.label

            if not reaction.fragments:
                problems.append(f"reaction {reaction.label!r} names no fragments")
            missing = [f for f in reaction.fragments if f not in by_name]
            if missing:
                # The refusal that matters most on the lab's door. A fragment nobody can
                # find is a reaction dosed short, and a short Golden Gate still cycles and
                # still gives colonies -- it comes back days later as a bad ligation.
                problems.append(
                    f"reaction {reaction.label!r} needs {missing}, which no row of the "
                    f"source sheet names")
            if reaction.backbone not in self.backbones:
                problems.append(
                    f"reaction {reaction.label!r} is assembled into backbone "
                    f"{reaction.backbone!r}, which is not in the backbone table "
                    f"({sorted(self.backbones)})")

            plates = {by_name[f].plate for f in reaction.fragments if f in by_name}
            if len(plates) > 1 and not self.pass_order:
                # An ECHO fills a destination well from one source plate at a time, so
                # without a declared plate swap a fragment on another plate is simply not
                # delivered -- and every volume check downstream still passes. `pass_order`
                # is how a caller says the swap is intended; see `plates.picklist_parts`
                # for why the mix is then drawn on the last pass and not the first.
                problems.append(
                    f"reaction {reaction.label!r} draws fragments from {sorted(plates)}, "
                    f"and one reaction is filled in one pass from one plate. Declare a "
                    f"`pass_order` to fill it across a plate swap instead.")

        for code, backbone in self.backbones.items():
            if not backbone.enzyme:
                problems.append(
                    f"backbone {code!r} names no assembly enzyme. The mix is made per "
                    f"backbone, and dosing it off another backbone's enzyme is a mix that "
                    f"cannot cut the DNA it is mixed with -- no colonies, and "
                    f"indistinguishable from a bad ligation.")

        if self.pass_order:
            # Through `plates.rank_passes`, the same check `picklist_parts` makes -- a job
            # that passed here and was refused there would be a plate whose two doors
            # disagree about what a legal pass order is.
            from .plates import rank_passes
            try:
                rank_passes([t.plate for t in self.tubes], self.pass_order)
            except ValueError as exc:
                problems.append(str(exc))

        if not self.reactions:
            problems.append("a job with no reactions has nothing to pipette")

        if problems:
            # The whole batch is collected and only the LISTING is clipped, with the
            # remainder counted -- a silently truncated list makes a sixty-problem sheet
            # look like a twenty-problem one, and somebody fixes twenty and runs again.
            more = ("" if len(problems) <= 20 else
                    f"\n  ... and {len(problems) - 20} more")
            raise JobError("this job cannot be built:\n  "
                           + "\n  ".join(problems[:20]) + more)

    # -- the shapes `plates.picklist_parts` asks for ------------------------------------
    #
    # Derived here rather than by each caller, so the assembly happens once. Two call sites
    # building nine arguments separately is how they come to build them differently.

    @property
    def tube_by_name(self) -> Dict[str, Tube]:
        return {tube.name: tube for tube in self.tubes}

    @property
    def plate_index(self) -> Dict[str, int]:
        """``{plate name: 1-based index}``, in sorted order.

        ``Placement`` carries both an index and a name because an order proposes the first
        and the vendor assigns the second. A job only ever has real plates, so the index is
        derived and means nothing beyond "which of these plates" -- ``plates.source_well_of``
        prefers the name wherever there is one, which here is always.
        """
        return {name: i for i, name in enumerate(sorted({t.plate for t in self.tubes}), 1)}

    def placements(self) -> List[Placement]:
        """One row per reaction-fragment, sharing a well wherever they share a tube.

        Not one row per tube: a table at tube grain could not say which reactions a tube
        feeds without a second table to join against, and every check downstream is per
        reaction.
        """
        index, by_name = self.plate_index, self.tube_by_name
        out: List[Placement] = []
        for reaction in self.reactions:
            for position, name in enumerate(reaction.fragments):
                tube = by_name[name]
                out.append(Placement(
                    plate=index[tube.plate], well=tube.well, name=tube.name,
                    # The real bases where the caller had them. Nothing on this path reads
                    # anything but the LENGTH -- `picklist_parts` doses from
                    # `len(placement.sequence)` -- so a job built from a sheet that carries
                    # only a length still dispenses correctly. The placeholder is `N`
                    # rather than `A` so that anything which did start reading bases would
                    # produce obvious nonsense rather than a plausible ORF.
                    sequence=tube.sequence if tube.sequence is not None else "N" * tube.bp,
                    construct=reaction.label,
                    fragment_index=position, plate_name=tube.plate))
        return out

    def destinations(self) -> Dict[str, str]:
        return {r.label: r.destination for r in self.reactions}

    def vector_by_label(self) -> Dict[str, str]:
        return {r.label: r.backbone for r in self.reactions}

    def enzyme_by_vector(self) -> Dict[str, str]:
        return {code: b.enzyme for code, b in self.backbones.items()}

    def source_names(self) -> Dict[int, str]:
        return {i: name for name, i in self.plate_index.items()}

    def concentrations(self) -> Dict[SourceWell, float]:
        """``{well: ng/uL}`` for every tube that carries a measurement.

        A tube with none is simply absent, and ``picklist_parts`` falls back to the policy's
        assumed stock for it. **A partially measured plate is not refused here**, because
        the refusal belongs where somebody can act on it: ``echoworks_io`` refuses a sheet
        that is half measured, and an adaptor that means to dose off the assumption says so
        by handing over tubes with no concentration at all.
        """
        return {t.at: float(t.ng_per_ul) for t in self.tubes if t.ng_per_ul is not None}

    @property
    def measured(self) -> bool:
        """Whether every tube carries a measurement. Reported, never inferred around."""
        return all(t.ng_per_ul is not None for t in self.tubes)

    def fragment_counts(self) -> Dict[int, int]:
        """``{fragments per reaction: how many reactions}`` -- this plate's histogram.

        The incubation is per reaction and not per plate: the SOP gives a single insert
        twenty minutes and a four-fragment assembly hours, so a plate carrying both would be
        wrong at one of them whatever one number said. This is what the instructions renderer
        needs, and the only thing it ever needed from a caller's constructs.
        """
        sizes: Dict[int, int] = {}
        for reaction in self.reactions:
            sizes[len(reaction.fragments)] = sizes.get(len(reaction.fragments), 0) + 1
        return sizes

    def all_occupied(self) -> List[SourceWell]:
        """Our tubes plus everything else declared to be on those plates."""
        return sorted({t.at for t in self.tubes} | set(self.occupied))

    # -- what did not arrive --------------------------------------------------------------

    def without(self, missing: Sequence[str]) -> Tuple["Job", Dict[str, Tuple[str, ...]]]:
        """This plate minus every reaction that draws on a tube that never came.

        Returns the reduced job and ``{reaction label: the tubes it lost}``, so a caller can
        say in the bench documents which reactions are absent and why. **Reporting that is
        not optional in spirit**: a plate silently short of six reactions looks exactly like
        a plate somebody chose to build small.

        ## The failure is a TUBE and the exclusion is a REACTION

        Identical DNA is bought once, so one tube feeds as many reactions as share it -- on
        the r09 plate, twelve at the worst well. One synthesis failure therefore takes all
        twelve with it, and this is where that fans out.

        **A reaction missing one fragment is dropped whole, never dosed short.** Emitting its
        other transfers would leave a destination well partly filled, and a partly filled
        Golden Gate reaction still cycles, still ligates what it has and still gives
        colonies -- so at the bench it is indistinguishable from one that worked. That is the
        same argument the one-plate-per-reaction refusal makes, arrived at from the other
        side.

        ## Every name must resolve

        A token naming no tube on this plate is a refusal, not a skip. A typo that silently
        matched nothing would build the whole plate *including* the reaction that cannot be
        built -- the exact failure the list exists to prevent, reached by the mechanism meant
        to prevent it.

        **Tubes are kept even when nothing draws on them any more.** A well that fed only
        dropped reactions is still physically on the plate, and the reagent row has to walk
        around it; removing it here would have the mix pipetted onto somebody's DNA.
        """
        names = [str(n).strip() for n in missing if str(n).strip()]
        if not names:
            return self, {}

        known = set(self.tube_by_name)
        unknown = sorted({n for n in names if n not in known})
        if unknown:
            raise JobError(
                f"{len(unknown)} name(s) in the undelivered list are not on this plate: "
                f"{unknown[:6]}. Every one must resolve, because a token that matched "
                f"nothing would leave its reaction in the plate -- which is the failure the "
                f"list is for. Check the spelling against the source sheet's `name` column.")

        dead = set(names)
        casualties: Dict[str, Tuple[str, ...]] = {}
        keep = []
        for reaction in self.reactions:
            lost = tuple(dict.fromkeys(f for f in reaction.fragments if f in dead))
            if lost:
                casualties[reaction.label] = lost
            else:
                keep.append(reaction)

        if not keep:
            raise JobError(
                f"every reaction on this plate draws on one of the {len(dead)} undelivered "
                f"tube(s), so there is nothing left to build. Nothing is emitted: a folder "
                f"holding documents for no reactions reads as one that ran.")

        from dataclasses import replace

        return replace(self, reactions=tuple(keep)), casualties

        # -- the round trip ------------------------------------------------------------------

    def dosing_key(self) -> tuple:
        """Everything a run is reproducible from, canonically ordered.

        A deliberate SUPERSET of "what moves a droplet": it also carries the fragment order
        within a reaction and the backbone's ``bp``/``ng_per_ul``, none of which changes a
        transfer volume. They are in because they change the master-mix recipe and the bench
        documents, and the invariant below is about a run being reproducible, not only about
        the picklist. ``notes`` is the one thing left out, because it changes neither.

        **This is the equality the round-trip invariant asserts.** ``scripts/worksheet.py``
        writes a job out through ``echoworks_io``, reads it back, and compares this -- so a
        campaign round that runs is a campaign round that proved the lab's three-file
        contract can carry everything the plate needed. The first time it fails, it names
        exactly which field the contract cannot express, which is the point.

        ``notes`` is absent by design (see the module docstring), and so is
        ``Backbone.code``, which is already the key it is stored under.
        """
        return (
            # `sequence` is absent: `bp` is what doses, and a sheet carrying a length
            # and no bases must round-trip equal to one carrying both.
            tuple(sorted((t.name, t.plate, t.well, t.bp, t.ng_per_ul) for t in self.tubes)),
            tuple(sorted((r.label, r.destination, r.backbone, tuple(r.fragments))
                         for r in self.reactions)),
            tuple(sorted((code, b.enzyme, b.bp, b.ng_per_ul)
                         for code, b in self.backbones.items())),
            _canonical(self.policy.to_params()),
            self.destination_plate,
            tuple(sorted((w.plate, w.well) for w in self.occupied)),
            self.overwrite_reagent_wells,
            # NOT sorted, unlike everything above it: the order IS the fact. Sorting it
            # would make a job that mounts the remade plate second compare equal to one
            # that mounts it first, and those are two plates -- the mix is drawn on the
            # last pass, so they put the reagents on different plates.
            tuple(self.pass_order),
        )


def _canonical(value: Any) -> Any:
    """A mapping as a hashable, order-independent tuple, all the way down.

    The policy round-trips through YAML, where a mapping has no order and an int may come
    back as a float. Comparing ``to_params()`` dicts directly would report a difference for
    either, which is a round-trip failure that means nothing -- and a meaningless failure in
    an invariant is how the invariant gets switched off.
    """
    if isinstance(value, Mapping):
        return tuple(sorted((str(k), _canonical(v)) for k, v in value.items()))
    if isinstance(value, (list, tuple)):
        return tuple(_canonical(v) for v in value)
    if isinstance(value, bool):
        return value
    if isinstance(value, (int, float)):
        return float(value)
    return value


def job_from_parts(tubes: Sequence[Tube], reactions: Sequence[Reaction],
                   backbones: Sequence[Backbone], policy: EchoPolicy,
                   destination_plate: str, **kwargs: Any) -> Job:
    """Convenience constructor: sequences in, a validated ``Job`` out.

    Exists so a caller never has to know that ``backbones`` is stored keyed by code -- the
    one piece of shape in this module that is not obvious from the class it belongs to.
    """
    return Job(tubes=tuple(tubes), reactions=tuple(reactions),
               backbones={b.code: b for b in backbones}, policy=policy,
               destination_plate=destination_plate, **kwargs)

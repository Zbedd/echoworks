"""Will this plate assemble? Asked of the DNA, not of the plan.

Every other check in this package reasons about volumes: how much of each fragment moves,
whether a mix well can give up what the rows draw, whether a reaction lands on its nominal
total. All of them pass for a plate whose fragments cannot ligate to each other at all --
the picklist is well-formed, the instrument dispenses, the block cycles, and the answer
arrives days later as no colonies, indistinguishable from a bad ligation.

This module closes that gap by **digesting the actual bases** with the enzyme the reaction
uses and asking whether the pieces form one circle. It is the only thing here that reads
DNA rather than lengths.

## Why it reads DNA and not a design

A spec-level check -- "are these two declared overhangs the same junction?" -- catches a
design mistake and is worth having where a design exists. It cannot catch a recoder leaving
an internal site in, a mis-pasted adapter, a spacer off by one, or a tube that was
synthesised from the wrong order line. Those are properties of the molecule, and by the time
a plate is being pipetted the molecule is the only thing there is.

## What it does NOT do

**It has no ligation-fidelity model.** Real Golden Gate mis-ligates between *similar*
overhangs at rates that depend on the ligase, the cycling and the set as a whole, and the
published matrices for that are vendor data this package does not ship. So this answers the
categorical question -- do these ends match, exactly, in the order the recipe names -- and
says nothing about the probability of the wrong product. A mismatch-tolerant model would
need a pinned matrix as a data file, and it would be a different function beside this one.

**It checks FRAGMENTS, not vectors.** ``digest`` takes the outermost pair of sites and
refuses more than one per strand, which is right for an eBlock flanked by two adapters and
wrong for a backbone, whose two sites point outward around a cassette that is being cut
*out*. A vector is excised, not excerpted. Nothing here should be pointed at one.

**It is off unless asked for.** ``fidelity.enabled`` in the config, and the run's lock
records whether it ran -- because a check that silently did not run is worse than one that
was never written.
"""

from __future__ import annotations

from typing import Dict, List, Mapping, Optional, Sequence, Tuple

from .enzymes import Enzyme
from .overhangs import conflicting_pairs, revcomp


class FidelityError(ValueError):
    """A plate whose DNA cannot assemble as the recipe says it should."""


def digest(dna: str, enzyme: Enzyme) -> Tuple[str, str, str]:
    """One fragment cut by its enzyme: ``(left overhang, insert, right overhang)``.

    ``insert`` **includes** both overhangs, because that is what ligates -- an overhang
    belongs to the fragment on both sides of a junction, and stripping it here would make
    ``ligate`` put it back from somewhere.

    The two cuts are found from opposite ends. On the 5' adapter the site reads on the sense
    strand and the cut is ``spacer`` bases past it; on the 3' adapter the site reads on the
    other strand, so the sense-strand cut is ``spacer`` bases *before* the reverse
    complement. Getting that asymmetry backwards shifts the insert by the spacer and yields
    a frame-shifted ORF that still translates.

    ``enzyme.overhang`` is read off the enzyme and never written as a literal. BsaI leaves
    four bases and SapI leaves three; code that hard-codes four builds SapI junctions one
    base too long, takes its adapters from the right table and its split from the wrong one,
    and nothing compares them.
    """
    seq = dna.upper()
    site = enzyme.recognition.upper()
    rc = revcomp(site)
    left = seq.find(site)
    right = seq.rfind(rc)
    if left < 0 or right < 0:
        raise FidelityError(
            f"{enzyme.name} site missing: found the sense site={left >= 0}, the reverse "
            f"complement={right >= 0}. A fragment needs one of each -- the two adapters.")
    # `find`/`rfind` take the outermost pair, which is right for the two adapters and wrong
    # for anything else: a third site inside the insert would be SPANNED rather than cut,
    # and the piece returned would be missing an interior fragment while still carrying the
    # correct overhangs at both ends -- so it ligates, it translates, and it is short.
    if seq.count(site) != 1 or seq.count(rc) != 1:
        raise FidelityError(
            f"{enzyme.name} must cut this fragment exactly once per strand -- one site per "
            f"adapter -- but it carries {seq.count(site)} x {site} and {seq.count(rc)} x "
            f"{rc}. An internal site cannot be excised and the insert is not recoverable.")
    start = left + len(site) + enzyme.spacer
    end = right - enzyme.spacer
    if start >= end:
        raise FidelityError(
            f"{enzyme.name} cuts cross over at {start} >= {end}: the two sites are too "
            f"close together to leave an insert between them.")
    insert = seq[start:end]
    return insert[:enzyme.overhang], insert, insert[-enzyme.overhang:]


def ligate(inserts: Sequence[str], overhang: int) -> str:
    """Join digested inserts in order, checking each seam.

    Each insert carries the shared overhang at both ends, so joining means dropping the
    leading copy from every insert after the first. A mismatched seam raises: it means the
    fragments as ordered cannot assemble in the intended order, which is the whole failure
    this module exists to catch, and returning a spliced sequence anyway would hide it.
    """
    if not inserts:
        raise FidelityError("nothing to ligate")
    joined = inserts[0]
    for following in inserts[1:]:
        if joined[-overhang:] != following[:overhang]:
            raise FidelityError(
                f"seam mismatch: {joined[-overhang:]} cannot join {following[:overhang]}")
        joined += following[overhang:]
    return joined


def check_reaction(label: str, fragments: Sequence[Tuple[str, str]], enzyme: Enzyme,
                   backbone_ends: Optional[Tuple[str, str]] = None) -> List[str]:
    """Everything checkable about one reaction's DNA. Returns problems; never raises.

    ``fragments`` is ``[(tube name, dna), ...]`` **in the order the recipe names them**,
    because that order is the intended assembly and a set of ends that forms *a* circle in
    some other order is a different construct.

    ``backbone_ends`` is the vector's ``(left, right)`` **bare overhangs**, sense-strand,
    exactly ``enzyme.overhang`` bases each. Given, the circle is closed through the backbone
    and a fragment that cannot ligate into it is caught; omitted, only the
    fragment-to-fragment seams are checked, which is the honest answer when nobody has told
    us what the vector's ends are.

    **Bare, and the distinction is not pedantry.** A vector table may record a sticky end
    with context around it -- this repo's own records ``ggttcc`` for a BsaI backbone whose
    overhang is the last four of that -- and comparing six bases against four reports a
    mismatch on a plate that assembles perfectly well. Trimming is the caller's job because
    only the caller knows what its table means; anything trimmed here would be a guess about
    somebody else's file format.

    Problems are collected rather than thrown one at a time (``## Failure policy``): a plate
    with four bad reactions should report four, not the first.
    """
    problems: List[str] = []
    cut: List[Tuple[str, str, str, str]] = []
    for name, dna in fragments:
        try:
            left, insert, right = digest(dna, enzyme)
        except FidelityError as exc:
            problems.append(f"{label}/{name}: {exc}")
            continue
        cut.append((name, left, insert, right))

    if len(cut) != len(fragments):
        # A fragment that would not digest makes every seam below meaningless -- the next
        # one along would be compared against the wrong neighbour and reported as a
        # mismatch it is not responsible for.
        return problems

    # 1. Two DISTINCT junctions that are the same junction.
    #
    # **The junctions of an n-fragment assembly are n+1, not 2n**: the left end of the
    # first fragment, then the right end of each. Fragment i's right end and fragment
    # i+1's left end are ONE junction seen from both sides -- they are supposed to be
    # equal, and step 2 below is what checks that they are. Comparing every end against
    # every other end reports each internal junction as clashing with itself, which is
    # exactly what it did on the first real plate it was pointed at: 3 of the r09
    # substrates came back "CTGC conflicts with CTGC" for a boundary that was correct.
    #
    # In sense-strand spelling AGGA and TCCT are the SAME junction, which is why
    # `overhangs.conflicting_pairs` is the only place this is decided -- stated once it is
    # obvious, restated at a call site it is the mistake that ships.
    labelled = [(f"{cut[0][0]} left", cut[0][1])]
    labelled += [(f"{name} right", right) for name, _, _, right in cut]
    for first, second, reason in conflicting_pairs(labelled):
        problems.append(
            f"{label}: {first} and {second} are the same junction ({reason}). The fragments "
            f"between them can swap places or drop out, and the plasmid that results is a "
            f"plausible one of the wrong composition.")

    # 2. The intended order actually ligates.
    try:
        ligate([insert for _, _, insert, _ in cut], enzyme.overhang)
    except FidelityError as exc:
        problems.append(f"{label}: {exc}")

    # 3. The circle closes through the backbone, where the caller knows its ends.
    if backbone_ends is not None and cut:
        want_left, want_right = (e.upper() for e in backbone_ends)
        first_left, last_right = cut[0][1], cut[-1][3]
        if first_left != want_left:
            problems.append(
                f"{label}: the first fragment presents {first_left} and the backbone's "
                f"N-terminal end is {want_left}. The insert cannot ligate into the vector, "
                f"so the reaction yields backbone only.")
        if last_right != want_right:
            problems.append(
                f"{label}: the last fragment presents {last_right} and the backbone's "
                f"C-terminal end is {want_right}. The insert cannot ligate into the vector, "
                f"so the reaction yields backbone only.")
    return problems


def check_job(job, enzymes: Mapping[str, Enzyme],
              backbone_ends: Optional[Mapping[str, Tuple[str, str]]] = None) -> List[str]:
    """Every reaction on a plate, against the enzyme its own backbone names.

    **Per backbone, not per plate.** A plate may carry two backbones cut with two enzymes --
    ``echo.mix_plan`` already makes one mix each for exactly that reason -- so digesting the
    whole plate with the first construct's enzyme would be the same defect one layer up.

    Returns the problems; the caller decides how loudly to report them. A reaction whose
    tubes carry no sequence is **skipped and said so**: a job built from a source sheet that
    had only lengths cannot be checked this way, and silently returning "no problems" for it
    would be a green result that means nothing.
    """
    by_name = job.tube_by_name
    ends = dict(backbone_ends or {})
    problems: List[str] = []
    unchecked: List[str] = []

    for reaction in job.reactions:
        backbone = job.backbones.get(reaction.backbone)
        name = backbone.enzyme if backbone else ""
        enzyme = enzymes.get(name)
        if enzyme is None:
            problems.append(
                f"{reaction.label}: backbone {reaction.backbone!r} is cut with {name!r} and "
                f"no enzyme by that name is defined. Add it to the config's `enzymes:` "
                f"block with its recognition site and cut geometry.")
            continue
        pieces = [(n, by_name[n].sequence) for n in reaction.fragments if n in by_name]
        if any(dna is None for _, dna in pieces) or len(pieces) != len(reaction.fragments):
            unchecked.append(reaction.label)
            continue
        problems += check_reaction(reaction.label, pieces, enzyme, ends.get(reaction.backbone))

    if unchecked:
        problems.append(
            f"{len(unchecked)} reaction(s) carry no DNA and were not checked, e.g. "
            f"{sorted(unchecked)[:4]}. A source sheet with lengths and no sequences cannot "
            f"be checked for assembly; this is reported rather than passed silently.")
    return problems


def enzymes_from_config(entry: Mapping) -> Dict[str, Enzyme]:
    """The enzyme table a config declares, on top of the ones this package ships.

    ``enzymes:`` in the config is a mapping of name to geometry::

        enzymes:
          BsaI: {recognition: GGTCTC, spacer: 1, overhang: 4,
                 adapter5: atactacGGTCTCa, adapter3: tGAGACCgtagtat}

    **Declared rather than hard-coded, because an enzyme is a fact about somebody's freezer
    as much as about the world.** The package ships the two this lab uses; a lab with BsmBI
    or BbsI adds an entry rather than waiting for a release. A name given here replaces the
    shipped one of the same name, which is how a corrected geometry takes effect without a
    fork -- and every value reaches the run's lock, so a plate cut by a redefined enzyme says
    so.

    ``overhang`` is the LENGTH of the overhang, and it is required for exactly the reason
    ``enzymes.Enzyme`` exists: BsaI leaves four bases and SapI leaves three, and a caller
    that assumes four builds SapI junctions one base too long.
    """
    from .enzymes import ENZYMES

    table: Dict[str, Enzyme] = dict(ENZYMES)
    for name, declared in (entry or {}).items():
        declared = dict(declared or {})
        missing = [k for k in ("recognition", "spacer", "overhang") if k not in declared]
        if missing:
            raise FidelityError(
                f"enzyme {name!r} is declared without {missing}. `recognition` is the site, "
                f"`spacer` is how many bases lie between the site and the cut, and "
                f"`overhang` is how many bases the overhang is -- three for SapI, four for "
                f"BsaI. None of them can be guessed from the others.")
        table[str(name)] = Enzyme(
            name=str(name), recognition=str(declared["recognition"]).upper(),
            spacer=int(declared["spacer"]), overhang=int(declared["overhang"]),
            adapter5=str(declared.get("adapter5", "")),
            adapter3=str(declared.get("adapter3", "")))
    return table

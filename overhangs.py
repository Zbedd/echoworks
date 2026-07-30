"""Overhang algebra: the one place "these two overhangs conflict" is decided.

An overhang is written **sense-strand** here -- the way a vector's name writes it
(``LM0627_MSG-AGGA-promoter-ccdb-TTCC-SNAC-his``) and the way an eBlock reads left to
right. That choice is the whole reason this is a module rather than four lines at a call
site: two Golden Gate ends anneal when their single-stranded overhangs are reverse
complements, so in sense-strand spelling the junctions ``AGGA`` and ``TCCT`` are *the
same junction*, and so are ``TTCC`` and ``GGAA``. Stated once, that is obvious. Restated
at each call site, it is the mistake that ships.

It did ship. ``JohnBercow.py`` picks a fragment's internal overhang from a nine-member
pool commented "ONLY FOR LM VECTORS!!!", and two of those nine -- ``AGGA`` and ``GGAA``
-- are the LM0627 vector's own two junctions in the two spellings above. Pick either and
a fragment can ligate into the vector's terminal slot instead of its own; the order
spreadsheet, the plate map and the cloning instructions all render that as an ordinary
successful design. ``conflicts`` is the predicate that would have caught it, which is why
nothing in this package is allowed to compare two overhangs any other way.

Nothing here knows about proteins, enzymes or vectors. It is k-mers and one predicate.
Judgements that depend on a threshold -- is this GC content acceptable, is this run of
identical bases too long -- are *measured* here and *decided* in ``validate``, because a
threshold is a policy and policies belong where they can be read off a config.
"""

from __future__ import annotations

from typing import Iterable, List, Sequence, Tuple

#: Translation table for complementing. Lower case is deliberately absent: everything
#: here normalises to upper case first, so a lower-case base is a caller that skipped
#: ``normalise`` and should fail loudly rather than pass through uncomplemented.
_COMPLEMENT = str.maketrans("ACGT", "TGCA")

BASES = frozenset("ACGT")


def normalise(overhang: str) -> str:
    """Upper-cased and alphabet-checked, or ``ValueError``.

    Every other function here calls this first. An overhang arrives from a hand-written
    YAML spec, so the realistic corruptions are a lower-case paste, a stray space, and a
    ``U`` from someone thinking in RNA -- and the last of those is the dangerous one:
    ``revcomp`` would leave a ``U`` untranslated and return a string that still looks
    like an overhang.
    """
    text = str(overhang).strip().upper()
    if not text:
        raise ValueError("overhang is empty")
    unknown = sorted(set(text) - BASES)
    if unknown:
        raise ValueError(
            f"overhang {overhang!r} contains {unknown} -- overhangs are unambiguous DNA "
            f"over {sorted(BASES)}. An ambiguity code cannot be checked for conflicts, "
            f"because it stands for several overhangs with different partners.")
    return text


def revcomp(seq: str) -> str:
    """Reverse complement, 5'->3'.

    The partner an overhang anneals to. Not a general sequence utility -- it upper-cases,
    so it is safe on the spellings this package traffics in and wrong on anything with
    ambiguity codes, which ``normalise`` has already refused.
    """
    return str(seq).upper().translate(_COMPLEMENT)[::-1]


def is_palindromic(overhang: str) -> bool:
    """Whether an overhang is its own reverse complement, and so ligates to itself.

    A palindromic overhang is compatible with **every** copy of itself in the tube,
    including the other end of its own fragment. That gives circularised single
    fragments and head-to-head dimers, and the reaction still produces colonies -- just
    not the ones asked for. Only even-length overhangs can be palindromic, so this is
    always ``False`` for SapI's three.
    """
    oh = normalise(overhang)
    return oh == revcomp(oh)


def conflicts(a: str, b: str) -> bool:
    """Whether two junctions are the same junction.

    True when the two overhangs are equal *or* reverse complements. Both spellings
    describe one annealing pair, so two junctions related either way compete for the same
    partner and the fragments between them can swap places.

    This is deliberately a hard, sequence-level predicate with no fidelity model in it.
    Mismatch ligation between *different* overhangs is a matter of degree and belongs to
    ``fidelity``; being the same junction twice is not a matter of degree.
    """
    a, b = normalise(a), normalise(b)
    return a == b or a == revcomp(b)


def conflicting_pairs(labelled: Sequence[Tuple[str, str]]) -> List[Tuple[str, str, str]]:
    """Every conflicting pair in a set, as ``(label_a, label_b, reason)``.

    Takes ``(label, overhang)`` rather than bare overhangs because the answer a person
    needs is *which two junctions*, not that a clash exists somewhere. Returns every pair
    rather than the first: a report that stops at one clash sends someone round the loop
    once per clash, and CLAUDE.md ## Failure policy asks for the whole batch.
    """
    found: List[Tuple[str, str, str]] = []
    for i, (label_a, oh_a) in enumerate(labelled):
        for label_b, oh_b in labelled[i + 1:]:
            a, b = normalise(oh_a), normalise(oh_b)
            if a == b:
                found.append((label_a, label_b, f"both are {a}"))
            elif a == revcomp(b):
                found.append((label_a, label_b, f"{a} is the reverse complement of {b}"))
    return found


def gc_fraction(overhang: str) -> float:
    """Fraction of G+C. Measured, not judged -- ``validate`` owns the thresholds."""
    oh = normalise(overhang)
    return sum(base in "GC" for base in oh) / len(oh)


def longest_run(overhang: str) -> int:
    """Length of the longest run of one base.

    ``AAAA`` and ``TTTT`` ligate poorly and cross-ligate with each other's neighbours;
    the run length is the cheap proxy. Reported as a number so the threshold stays in
    config where it can be argued with.
    """
    oh = normalise(overhang)
    best = run = 1
    for previous, current in zip(oh, oh[1:]):
        run = run + 1 if current == previous else 1
        best = max(best, run)
    return best


def unique_junctions(overhangs: Iterable[str]) -> List[str]:
    """One representative per junction, collapsing an overhang with its complement.

    Used where a *count* of distinct junctions is wanted -- how many ends a reaction
    really has. Counting the raw strings would call ``AGGA`` and ``TCCT`` two junctions
    and report a four-fragment assembly as having one more end than it does.
    """
    seen: List[str] = []
    for overhang in overhangs:
        oh = normalise(overhang)
        if not any(conflicts(oh, kept) for kept in seen):
            seen.append(oh)
    return seen

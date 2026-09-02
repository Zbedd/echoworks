"""Type IIS enzymes as data, because the overhang is not always four bases long.

``JohnBercow.py`` keeps its enzymes in three separate dicts -- ``avoid_seq``,
``gg_adapters``, ``cuts`` -- and then hard-codes ``4`` in the code that splits a gene
(``sticky_4bp``, ``dna_seq[best+4:]``). For BsaI that is right. For SapI, whose overhang
is **three** bases, the same code silently builds junctions one base too long: the
adapters come out of the SapI entry, the split does not, and nothing compares them. That
is why the overhang length lives on the enzyme here and every consumer reads it off the
object rather than writing a literal.

**Adapters are stored as the lab's literals, not generated.** They could be derived --
``atactac`` + recognition + one spacer base is the pattern both entries follow -- but
deriving them would mean this package and the script the lab already orders from could
drift apart without anything failing, and the flanking bases are arbitrary padding whose
only job is to give the enzyme somewhere to sit. So they are copied verbatim and
``Enzyme.check`` asserts the structure instead: recognition present, at the right offset,
leaving the declared overhang length. A new enzyme must arrive with its adapters.

The enzyme table is knowledge about the world, like a codon table, so it lives in ``src``
rather than in a config file: a data file's schema is knowledge, not a preference. What
belongs in a config is which enzyme a *vector* uses, and that is in ``configs/order/``.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict

from .overhangs import revcomp


@dataclass(frozen=True)
class Enzyme:
    """One Type IIS enzyme and the adapter pair that presents it to a fragment.

    ``spacer`` is the number of bases between the recognition site and the cut on the
    strand carrying it -- the ``1`` in BsaI's ``GGTCTC(1/5)``. ``overhang`` is the length
    of the 5' overhang left behind, which is the difference between the two numbers in
    that notation and the thing a caller must never assume.
    """

    name: str
    recognition: str
    spacer: int
    overhang: int
    adapter5: str
    adapter3: str

    @property
    def sites(self) -> tuple:
        """Both spellings of the recognition site, for the avoid list.

        A site on either strand is cut, so removing only the sense spelling from a
        codon-optimised ORF leaves half the sites in place.
        """
        return (self.recognition, revcomp(self.recognition))

    @property
    def assembly(self) -> bool:
        """Whether this enzyme cuts a fragment out of a vector, or only inside an ORF.

        The distinction is carried by the adapters, not named separately, because an
        enzyme with no adapters has no way to present a fragment to a backbone: it is one
        we *embed* a recessed site for -- BsmBI just before the design terminus -- and cut
        an eBlock with in isolation, never in a Golden Gate pot. So ``assembly`` is exactly
        "has adapters", and the two facts cannot drift because they are one field.

        Two things read it. ``Vector.resolve_enzyme`` refuses a non-assembly enzyme, so a
        vector can never be cut with one; and ``reserved_sites`` collects every non-assembly
        enzyme's site so ``recode`` and ``_padding`` avoid it everywhere except the one
        window a construct deliberately encodes it in.
        """
        return bool(self.adapter5 and self.adapter3)

    def check(self) -> None:
        """Assert the adapters really present this enzyme, or raise.

        Called at import for every shipped entry. The failure this prevents is an adapter
        pasted from the wrong row: the resulting eBlock is synthesisable, orderable and
        uncuttable, and nothing downstream of the order looks at it again until the
        cloning fails weeks later.

        An enzyme with **no adapters** is a deliberate, separate thing -- an internal-cut
        enzyme (see ``assembly``) -- and there is nothing to assert about adapters it does
        not carry, so the structural checks below are skipped for it. Its geometry is not
        unchecked: ``order.crosscheck`` still verifies its ``spacer`` and ``overhang``
        against REBASE, which is the half that decides where a cut lands. Half-declared
        adapters (one present, one empty) are the real mistake and still raise.
        """
        if not self.adapter5 and not self.adapter3:
            return
        if not (self.adapter5 and self.adapter3):
            raise ValueError(
                f"{self.name}: has one adapter and not the other. Either it is an assembly "
                f"enzyme and needs both, or an internal-cut enzyme and needs neither.")
        five = self.adapter5.upper()
        three = self.adapter3.upper()
        site = self.recognition.upper()
        rc = revcomp(site)

        # Positional, not `find()`. A second accidental copy of the site earlier in the
        # flank would satisfy a find() while the cut landed somewhere else entirely.
        if five[-(len(site) + self.spacer):len(five) - self.spacer] != site:
            raise ValueError(
                f"{self.name}: 5' adapter {self.adapter5!r} does not carry {site} exactly "
                f"{self.spacer} base(s) from its 3' end, so the cut would not land where "
                f"the overhang is expected")
        if three[self.spacer:self.spacer + len(rc)] != rc:
            raise ValueError(
                f"{self.name}: 3' adapter {self.adapter3!r} does not carry {rc} exactly "
                f"{self.spacer} base(s) from its 5' end")


#: The two enzymes this lab's entry vectors actually use, with the adapters
#: ``JohnBercow.py`` orders with today. Verbatim, so an eBlock built here is the same
#: molecule as one built there -- ``tests/test_order.py`` pins that.
ENZYMES: Dict[str, Enzyme] = {
    "BsaI": Enzyme(
        name="BsaI",
        recognition="GGTCTC",
        spacer=1,
        overhang=4,
        adapter5="atactacggtctca",
        adapter3="cgagaccgtaatgc",
    ),
    "SapI": Enzyme(
        name="SapI",
        recognition="GCTCTTC",
        spacer=1,
        overhang=3,
        adapter5="atactacgctcttcg",
        adapter3="cgaagagcgtaatgc",
    ),
    # An internal-cut enzyme, not an assembly one: no adapters, so it can never present a
    # fragment to a vector (``Vector.resolve_enzyme`` refuses it). It exists in the table
    # for two reasons. First, a construct may embed a recessed BsmBI site just before its
    # design terminus so the finished eBlock can be trimmed to a `CGAT` overhang and a wild
    # -type prodomain ligated on -- that site is spelled in ``order.internal_cut`` and its
    # overhang geometry has to agree with what BsmBI actually leaves. Second, precisely
    # because it is never an assembly enzyme, an incidental BsmBI site anywhere ELSE is
    # pure liability, so ``reserved_sites`` lists it and ``recode``/``_padding`` avoid it
    # everywhere but that one deliberate window. `spacer`/`overhang` are checked against
    # REBASE by ``order.crosscheck`` like every other row -- BsmBI is CGTCTC(1/5), a 5'
    # four-base overhang, the same geometry as BsaI on a different recognition site.
    "BsmBI": Enzyme(
        name="BsmBI",
        recognition="CGTCTC",
        spacer=1,
        overhang=4,
        adapter5="",
        adapter3="",
    ),
}

for _enzyme in ENZYMES.values():
    _enzyme.check()
del _enzyme


def reserved() -> Dict[str, Enzyme]:
    """The internal-cut enzymes -- every table entry with no adapters.

    "Reserved" is a role read straight off the table: an enzyme with no adapters is one we
    only ever cut with in isolation, so leaving its site anywhere an order does not intend
    is a latent extra cut. ``recode`` iterates these to avoid each globally while carving
    out the one window a construct deliberately encodes it in. A new internal-cut enzyme
    added to ``ENZYMES`` is covered without touching ``recode``.
    """
    return {name: enzyme for name, enzyme in ENZYMES.items() if not enzyme.assembly}


def reserved_sites() -> tuple:
    """Every reserved enzyme's recognition site, both strands.

    What ``_padding`` keeps out of the filler it draws. Padding is cut away during
    assembly, so a reserved site there never reaches the plasmid -- but it is present in
    the intact eBlock, which is exactly what a BsmBI pre-trim digests, so it must be
    screened out anyway.
    """
    return tuple(site for enzyme in reserved().values() for site in enzyme.sites)


def get(name: str) -> Enzyme:
    """An enzyme by name, or ``KeyError`` naming the ones that exist.

    Unknown enzymes raise rather than defaulting to BsaI. A default here would mean a
    typo in a vector's config silently orders BsaI adapters for a SapI vector, which
    assembles into nothing and reads as a failed cloning rather than a bad order.
    """
    try:
        return ENZYMES[name]
    except KeyError:
        raise KeyError(
            f"unknown enzyme {name!r}; this build knows {sorted(ENZYMES)}. Adding one "
            f"means supplying its adapters, not just its recognition site.") from None

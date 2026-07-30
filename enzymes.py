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
rather than ``configs`` (CLAUDE.md ## Layout: a data file's schema is knowledge). What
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

    def check(self) -> None:
        """Assert the adapters really present this enzyme, or raise.

        Called at import for every shipped entry. The failure this prevents is an adapter
        pasted from the wrong row: the resulting eBlock is synthesisable, orderable and
        uncuttable, and nothing downstream of the order looks at it again until the
        cloning fails weeks later.
        """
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
}

for _enzyme in ENZYMES.values():
    _enzyme.check()
del _enzyme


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

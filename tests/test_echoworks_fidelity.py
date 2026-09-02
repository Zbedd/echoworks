"""Will the plate assemble? Asked of real DNA, including a plate that really was made.

``echoworks.fidelity`` is the only thing in the package that reads bases rather than
lengths, and it exists to catch what no volume check can: a recoder that left an internal
site in, an adapter pasted wrong, a spacer off by one, a tube synthesised from the wrong
order line. Every one of those produces a well-formed picklist, a plate that cycles, and no
colonies days later.

So the tests come in two kinds. The refusals are driven with constructed DNA, because a
deliberate defect is the only way to prove a check fires. The positive case is
``OAP_r09_order`` -- 73 delivered tubes, real eBlocks, three backbones -- because a check
that only ever passes on DNA written to make it pass is not evidence about anything.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pytest
import yaml

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO / "src"))

from echoworks import fidelity  # noqa: E402
from echoworks.enzymes import Enzyme  # noqa: E402


#: **The package's OWN example, not the repo's config.** This is a test of the package, so it
#: must run wherever the package does -- and it read `configs/order/echo.yaml` until
#: 2026-09-02, which meant the suite silently depended on a file belonging to one particular
#: consumer. It was only noticed by trying to run this suite with that consumer absent.
CONFIG = yaml.safe_load(
    (REPO / "src" / "echoworks" / "echo.example.yaml").read_text())


@pytest.fixture(scope="module")
def enzymes():
    return fidelity.enzymes_from_config(CONFIG.get("enzymes"))


# -- the config-declared enzyme table ----------------------------------------------------

def test_the_shipped_config_declares_the_enzymes_it_doses_with(enzymes):
    """The config's `enzymes:` block is the extension point, and BsaI must be in it."""
    assert "BsaI" in enzymes and "SapI" in enzymes
    assert enzymes["BsaI"].recognition == "GGTCTC"
    # THE POINT OF THE TABLE. SapI leaves three bases and BsaI four; code that hard-codes
    # four builds SapI junctions one base too long, takes its adapters from the right table
    # and its split from the wrong one, and nothing compares them.
    assert enzymes["BsaI"].overhang == 4
    assert enzymes["SapI"].overhang == 3


def test_a_lab_can_add_an_enzyme_without_touching_the_package(enzymes):
    """A lab with BsmBI adds four lines of YAML rather than waiting for a release."""
    table = fidelity.enzymes_from_config(
        {"AarI": {"recognition": "CACCTGC", "spacer": 4, "overhang": 4}})
    assert table["AarI"].recognition == "CACCTGC"
    assert table["AarI"].overhang == 4
    # and the shipped ones survive alongside it
    assert "BsaI" in table


def test_a_declared_enzyme_overrides_the_shipped_one_of_the_same_name():
    """How a corrected geometry takes effect without a fork -- and it reaches the lock."""
    table = fidelity.enzymes_from_config(
        {"BsaI": {"recognition": "GGTCTC", "spacer": 1, "overhang": 5}})
    assert table["BsaI"].overhang == 5


def test_an_enzyme_declared_without_its_geometry_is_refused():
    """None of the three can be guessed from the others, so none may be omitted."""
    with pytest.raises(fidelity.FidelityError, match=r"spacer"):
        fidelity.enzymes_from_config({"BsmBI": {"recognition": "CGTCTC"}})


# -- digest, on constructed DNA ----------------------------------------------------------

BSAI = Enzyme(name="BsaI", recognition="GGTCTC", spacer=1, overhang=4,
              adapter5="atactacGGTCTCa", adapter3="tGAGACCgtagtat")


def _fragment(left: str, body: str, right: str) -> str:
    """An eBlock: 5' adapter, left overhang, body, right overhang, 3' adapter."""
    return f"ATACTACGGTCTCA{left}{body}{right}TGAGACCGTAGTAT"


def test_a_clean_fragment_digests_to_its_two_overhangs():
    left, insert, right = fidelity.digest(_fragment("AGGA", "AAACCCGGGTTT", "TTCC"), BSAI)
    assert (left, right) == ("AGGA", "TTCC")
    assert insert.startswith("AGGA") and insert.endswith("TTCC"), \
        "the insert must CARRY both overhangs -- that is what ligates"


def test_an_internal_site_is_refused_rather_than_spanned():
    """The defect this catches is silent in the worst possible way.

    `find`/`rfind` take the outermost pair, so a third site inside the insert would be
    SPANNED rather than cut: the piece returned carries the correct overhangs at both ends,
    so it ligates, it translates, and it is short by whatever lay between.
    """
    with pytest.raises(fidelity.FidelityError, match="exactly once per strand"):
        fidelity.digest(_fragment("AGGA", "AAAGGTCTCAAA", "TTCC"), BSAI)


def test_a_fragment_with_no_site_is_refused():
    with pytest.raises(fidelity.FidelityError, match="site missing"):
        fidelity.digest("AAAACCCCGGGGTTTT", BSAI)


# -- whole reactions ---------------------------------------------------------------------

def test_a_three_fragment_reaction_that_assembles_reports_nothing():
    pieces = [("a", _fragment("AGGA", "AAAA", "CTCA")),
              ("b", _fragment("CTCA", "CCCC", "GTGC")),
              ("c", _fragment("GTGC", "GGGG", "TTCC"))]
    assert fidelity.check_reaction("ok", pieces, BSAI, ("AGGA", "TTCC")) == []


def test_two_ends_that_are_the_same_junction_are_reported():
    """In sense-strand spelling AGGA and TCCT are the SAME junction.

    Stated once it is obvious; restated at a call site it is the mistake that ships, which
    is why `overhangs.conflicting_pairs` is the only place this is decided.
    """
    pieces = [("a", _fragment("AGGA", "AAAA", "CTCA")),
              ("b", _fragment("CTCA", "CCCC", "TCCT"))]
    problems = fidelity.check_reaction("clash", pieces, BSAI)
    assert any("same junction" in p for p in problems), problems


def test_fragments_that_cannot_ligate_in_the_stated_order_are_reported():
    pieces = [("a", _fragment("AGGA", "AAAA", "CTCA")),
              ("b", _fragment("GTGC", "CCCC", "TTCC"))]
    problems = fidelity.check_reaction("gap", pieces, BSAI)
    assert any("seam mismatch" in p for p in problems), problems


def test_an_insert_that_cannot_enter_its_backbone_is_reported():
    """A reaction that yields backbone only, and whose picklist is perfect."""
    pieces = [("a", _fragment("TATG", "AAAA", "TAAT"))]
    problems = fidelity.check_reaction("wrong-vector", pieces, BSAI, ("AGGA", "TTCC"))
    assert any("cannot ligate into the vector" in p for p in problems), problems


def test_a_reaction_with_no_dna_is_reported_and_not_passed_silently():
    """A source sheet carrying lengths and no sequences cannot be checked this way.

    Returning "no problems" for it would be a green result that means nothing, which is the
    one outcome worse than a refusal.
    """
    from echoworks.echo import EchoPolicy
    from echoworks.job import Backbone, Job, Reaction, Tube

    policy = EchoPolicy.from_mapping(CONFIG)
    job = Job(tubes=(Tube("a", "P", "A1", 400, 20.0),),
              reactions=(Reaction("x", "B1", "LM0627", ("a",)),),
              backbones={"LM0627": Backbone("LM0627", "BsaI", 5698, 126.0)},
              policy=policy, destination_plate="PCR96-1")
    problems = fidelity.check_job(job, fidelity.enzymes_from_config(CONFIG.get("enzymes")))
    assert any("carry no DNA and were not checked" in p for p in problems), problems


# -- the plate that was actually made -----------------------------------------------------

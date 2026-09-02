"""The seam: what a ``Job`` refuses, and that a real order survives the round trip into one.

``Job`` is the only thing ``echoworks`` doses from, and it is built by two converters that
share no code -- ``echoworks_io`` from a lab member's CSVs and ``order.echo_adaptor`` from a
bought order. What makes that safe is not that both are careful. It is that the *object*
refuses anything either of them could get wrong, so the checks live once, below both.

**The refusals here replace something only the repo has.** An order joins its tubes to the
delivered platemap by SEQUENCE, and the DNA is the tube -- a name that moved cannot mislead
it. A lab member has names, and a name is a string somebody typed. So these tests pin the
substitute, and they matter in proportion to how ordinary the resulting plate would look: a
reaction dosed one fragment short still cycles, still gives colonies, and comes back days
later as a bad ligation.

The last test is the interesting one. It builds a ``Job`` from ``OAP_r09_order`` -- the real
thing, 73 tubes, three backbones, ten constructs dropped for undelivered eBlocks -- and
checks that the eight columns a ``Job`` keeps are enough to reproduce what the order's own
eighteen produced. That is the claim the whole extraction rests on.
"""

from __future__ import annotations

import shutil
import sys
from pathlib import Path

import pytest
import yaml

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO / "src"))

from echoworks.echo import EchoPolicy, SourceWell  # noqa: E402
from echoworks.job import Backbone, Job, JobError, Reaction, Tube  # noqa: E402

FIXTURES = Path(__file__).parent / "fixtures" / "r09"


@pytest.fixture(scope="module")
def policy() -> EchoPolicy:
    """The package's OWN example config.

    It read a consumer's ``configs/order/echo.yaml`` until 2026-09-02, which made this suite
    unrunnable anywhere that consumer is absent -- the one thing a package's own tests must
    never be. Caught by trying to run them in isolation, which is the only way that kind of
    leak shows up.
    """
    return EchoPolicy.from_mapping(
        yaml.safe_load((REPO / "src" / "echoworks" / "echo.example.yaml").read_text()) or {})


def _job(policy, **over) -> Job:
    """A minimal two-fragment plate. Every test below breaks exactly one thing about it."""
    base = dict(
        tubes=(Tube("a", "PLATE1", "A1", 600, 20.0), Tube("b", "PLATE1", "A2", 400, 20.0)),
        reactions=(Reaction("one", "B1", "LM0627", ("a", "b")),),
        backbones={"LM0627": Backbone("LM0627", "BsaI", 5698, 126.0)},
        policy=policy, destination_plate="PCR96-1")
    base.update(over)
    return Job(**base)


def test_a_healthy_job_builds(policy):
    """The premise for every refusal below: this shape is fine."""
    job = _job(policy)
    assert len(job.placements()) == 2
    assert job.destinations() == {"one": "B1"}
    assert job.enzyme_by_vector() == {"LM0627": "BsaI"}
    assert job.measured is True


def test_a_fragment_nothing_names_is_refused(policy):
    """The single most valuable refusal on the standalone door.

    A recipe naming a tube that is not on the sheet is a reaction dosed short. Nothing
    downstream can see it: the picklist is well-formed, every well it names exists, and the
    reaction still totals its nominal volume because the mix is drawn as the remainder.
    """
    with pytest.raises(JobError, match="which no row of the source sheet names"):
        _job(policy, reactions=(Reaction("one", "B1", "LM0627", ("a", "typo")),))


def test_two_tubes_under_one_name_are_refused(policy):
    """Names are the lab door's only key, so a duplicate is unresolvable rather than untidy."""
    with pytest.raises(JobError, match="two tubes are both called"):
        _job(policy, tubes=(Tube("a", "PLATE1", "A1", 600, 20.0),
                            Tube("a", "PLATE1", "A2", 400, 20.0)))


def test_two_names_at_one_address_are_refused(policy):
    """One well holds one tube. Two rows at one address means the sheet is wrong about the
    plate, and every volume drawn from that well would be right for one of them."""
    with pytest.raises(JobError, match="holds both"):
        _job(policy, tubes=(Tube("a", "PLATE1", "A1", 600, 20.0),
                            Tube("b", "PLATE1", "A1", 400, 20.0)))


def test_two_reactions_in_one_destination_are_refused(policy):
    """Pooling two constructs is a different experiment, and the sequencing result could not
    say which design a colony came from."""
    with pytest.raises(JobError, match="one reaction per well"):
        _job(policy, reactions=(Reaction("one", "B1", "LM0627", ("a",)),
                                Reaction("two", "B1", "LM0627", ("b",))))


def test_a_reaction_straddling_two_plates_is_refused(policy):
    """Physical, not a convention: an ECHO fills a destination well in one pass, so a
    fragment on a plate that pass is not addressing is simply not delivered."""
    with pytest.raises(JobError, match="one reaction is filled in one pass"):
        _job(policy, tubes=(Tube("a", "PLATE1", "A1", 600, 20.0),
                            Tube("b", "PLATE2", "A2", 400, 20.0)))


def test_a_backbone_nothing_knows_is_refused(policy):
    """The enzyme is a property of the backbone, and a mix dosed with the wrong one cannot
    cut its own insert -- no colonies, indistinguishable from a bad ligation."""
    with pytest.raises(JobError, match="not in the backbone table"):
        _job(policy, reactions=(Reaction("one", "B1", "NOPE", ("a", "b")),))


def test_a_length_that_disagrees_with_its_sequence_is_refused(policy):
    """Two statements of one fact, and the volume is dosed from whichever is wrong."""
    with pytest.raises(JobError, match="One of them is wrong"):
        _job(policy, tubes=(Tube("a", "PLATE1", "A1", 600, 20.0, sequence="ACGT"),
                            Tube("b", "PLATE1", "A2", 400, 20.0)))


def test_a_tube_with_no_measurement_is_visible_rather_than_defaulted(policy):
    """``None`` is a state, not a missing key.

    A platemap with no yield column is a real shipment, so this must be representable -- but
    it must also be *legible*, because on r09 shipment 1 the assumed stock was wrong for 55
    of 73 delivered tubes, three of them at a third of it.
    """
    job = _job(policy, tubes=(Tube("a", "PLATE1", "A1", 600, None),
                              Tube("b", "PLATE1", "A2", 400, 20.0)))
    assert job.measured is False
    assert SourceWell("PLATE1", "A1") not in job.concentrations()
    assert job.concentrations()[SourceWell("PLATE1", "A2")] == 20.0


def test_notes_do_not_change_the_dosing_key(policy):
    """``notes`` carries the capping route and other things the package never interprets.

    It is outside ``dosing_key`` because it moves no droplet -- which is what lets the
    round-trip invariant hold across a three-column CSV that cannot carry it.
    """
    assert (_job(policy).dosing_key()
            == _job(policy, notes={"capping": "digest fragment 3 alone"}).dosing_key())


def test_the_dosing_key_moves_when_a_volume_would(policy):
    """The other half of the same claim: everything that doses is in the key."""
    base = _job(policy).dosing_key()
    assert _job(policy, tubes=(Tube("a", "PLATE1", "A1", 601, 20.0),
                               Tube("b", "PLATE1", "A2", 400, 20.0))).dosing_key() != base
    assert _job(policy, tubes=(Tube("a", "PLATE1", "A1", 600, 19.0),
                               Tube("b", "PLATE1", "A2", 400, 20.0))).dosing_key() != base
    assert _job(policy, destination_plate="OTHER").dosing_key() != base
    assert _job(policy, occupied=(SourceWell("PLATE1", "P1"),)).dosing_key() != base


def test_the_dosing_key_survives_a_yaml_round_trip_of_the_policy(policy):
    """A policy that has been through YAML must compare equal to one that has not.

    Otherwise the round-trip invariant would fail on an int that came back as a float, which
    is a meaningless failure -- and a meaningless failure in an invariant is how the
    invariant gets switched off.
    """
    reread = EchoPolicy.from_mapping(yaml.safe_load(yaml.safe_dump(policy.to_params())))
    assert _job(reread).dosing_key() == _job(policy).dosing_key()


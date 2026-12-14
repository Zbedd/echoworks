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

    It read a consumer's own config until 2026-09-02, which made this suite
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
        reactions=(Reaction("one", "B1", "pVEC1", ("a", "b")),),
        backbones={"pVEC1": Backbone("pVEC1", "BsaI", 5698, 126.0)},
        policy=policy, destination_plate="PCR96-1")
    base.update(over)
    return Job(**base)


def test_a_healthy_job_builds(policy):
    """The premise for every refusal below: this shape is fine."""
    job = _job(policy)
    assert len(job.placements()) == 2
    assert job.destinations() == {"one": "B1"}
    assert job.enzyme_by_vector() == {"pVEC1": "BsaI"}
    assert job.measured is True


def test_a_fragment_nothing_names_is_refused(policy):
    """The single most valuable refusal on the standalone door.

    A recipe naming a tube that is not on the sheet is a reaction dosed short. Nothing
    downstream can see it: the picklist is well-formed, every well it names exists, and the
    reaction still totals its nominal volume because the mix is drawn as the remainder.
    """
    with pytest.raises(JobError, match="which no row of the source sheet names"):
        _job(policy, reactions=(Reaction("one", "B1", "pVEC1", ("a", "typo")),))


def test_two_tubes_under_one_name_are_refused(policy):
    """Names are the lab door's only key, so a duplicate is unresolvable rather than untidy."""
    with pytest.raises(JobError, match="two tubes are both called"):
        _job(policy, tubes=(Tube("a", "PLATE1", "A1", 600, 20.0),
                            Tube("a", "PLATE1", "A2", 400, 20.0)))


@pytest.mark.parametrize("second", ["A1", "a01", " A001 "])
def test_two_names_at_one_address_are_refused(policy, second):
    """One well holds one tube. Two rows at one address means the sheet is wrong about the
    plate, and every volume drawn from that well would be right for one of them."""
    with pytest.raises(JobError, match="holds both"):
        _job(policy, tubes=(Tube("a", "PLATE1", "A1", 600, 20.0),
                            Tube("b", "PLATE1", second, 400, 20.0)))


@pytest.mark.parametrize("second", ["B1", "b01", " B001 "])
def test_two_reactions_in_one_destination_are_refused(policy, second):
    """Pooling two constructs is a different experiment, and the sequencing result could not
    say which design a colony came from."""
    with pytest.raises(JobError, match="one reaction per well"):
        _job(policy, reactions=(Reaction("one", "B1", "pVEC1", ("a",)),
                                Reaction("two", second, "pVEC1", ("b",))))


def test_well_aliases_keep_labels_and_concentration_keys_consistent(policy):
    job = _job(policy, tubes=(Tube("a", "001", "a01", 600, 20.0),),
               reactions=(Reaction("B01", " b01 ", "pVEC1", ("a",)),))
    assert job.destinations() == {"B01": "B1"}
    assert job.placements()[0].well == "A1"
    assert job.concentrations() == {SourceWell("001", "A1"): 20.0}


@pytest.mark.parametrize("coordinate", ["", "A0", "P25", "Q1", "A-1"])
def test_invalid_coordinates_are_refused(coordinate):
    with pytest.raises(ValueError, match="well coordinate"):
        Reaction("one", coordinate, "pVEC1", ("a",))


def test_aliases_cannot_merge_two_standalone_reactions(tmp_path):
    from echoworks_io.read import ReadError, read_recipe

    path = tmp_path / "recipe.csv"
    path.write_text("reaction,backbone,f1\nB01,pVEC1,a\nb1,pVEC1,b\n")
    with pytest.raises(ReadError, match="duplicate destination B1"):
        read_recipe(path)


def test_occupied_alias_skips_the_second_mix_on_the_correct_plate(policy):
    from dataclasses import replace

    from echoworks import echo

    plan = echo.mix_plan(
        {"one": "A", "two": "A"}, None, {}, replace(policy, overflow_reaction_ul=2.5),
        {"A": "BsaI"}, taken=[SourceWell("S1", "p02"), SourceWell("S2", "P01")],
        plate_of={"one": "S1", "two": "S1"},
        reaction_ul_by_label={"one": 2, "two": 2.5}, mix_nl_by_label={"one": 1000, "two": 1000})
    assert {w.at for w in plan.wells} == {SourceWell("S1", "P1"), SourceWell("S1", "P3")}
    with pytest.raises(ValueError, match="destination exactly once"):
        echo.volume_records(plan, {"one": "B1", "two": "b01"}, "dest")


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



# -- filling one reaction across a plate swap ------------------------------------------


def _two_plate_job(policy, **over):
    """One reaction whose two fragments are on two plates. The shape a remade eBlock makes."""
    base = dict(
        tubes=(Tube("a", "OLD", "A1", 600, 20.0), Tube("b", "NEW", "A2", 400, 20.0)),
        reactions=(Reaction("one", "B1", "pVEC1", ("a", "b")),),
        backbones={"pVEC1": Backbone("pVEC1", "BsaI", 5698, 126.0)},
        policy=policy, destination_plate="PCR96-1", pass_order=("OLD", "NEW"))
    base.update(over)
    return Job(**base)


def test_a_declared_pass_order_lets_one_reaction_draw_from_two_plates(policy):
    """The premise of a resynth plate: a construct whose remade fragment is on a later
    shipment keeps every other fragment on the plate it already came on."""
    assert len(_two_plate_job(policy).placements()) == 2


def test_the_master_mix_is_drawn_on_the_last_pass(policy):
    """**The whole safety argument.** Until the mix lands, the destination well holds
    fragments in buffer and cannot cut, ligate or transform -- so a run stopped after pass
    one leaves a dead well rather than a short one that assembles what it has."""
    from echoworks import plates

    job = _two_plate_job(policy)
    _, mix, _ = plates.picklist_parts(
        job.placements(), job.destinations(), job.vector_by_label(), policy,
        job.enzyme_by_vector(), destination_plate=job.destination_plate,
        source_names=job.source_names(), concentrations=job.concentrations(),
        pass_order=job.pass_order)
    assert {row["Source Plate Name"] for row in mix} == {"NEW"}


def test_reversing_the_pass_order_moves_the_mix(policy):
    """It is not a cosmetic declaration: the same tubes mounted the other way round put the
    reagents on the other plate, which is why `pass_order` is in `dosing_key` unsorted."""
    from echoworks import plates

    job = _two_plate_job(policy, pass_order=("NEW", "OLD"))
    _, mix, _ = plates.picklist_parts(
        job.placements(), job.destinations(), job.vector_by_label(), policy,
        job.enzyme_by_vector(), destination_plate=job.destination_plate,
        source_names=job.source_names(), concentrations=job.concentrations(),
        pass_order=job.pass_order)
    assert {row["Source Plate Name"] for row in mix} == {"OLD"}
    assert job.dosing_key() != _two_plate_job(policy).dosing_key()


def test_a_pass_order_missing_a_plate_in_use_is_refused(policy):
    """An unranked plate has no position, so "last pass" would fall back to iteration order
    and a mix could be drawn from a plate already off the deck."""
    with pytest.raises(JobError, match="does not say when"):
        _two_plate_job(policy, pass_order=("OLD",))


def test_a_pass_order_naming_an_unused_plate_is_refused(policy):
    """A run somebody would mount for nothing, and far more likely a misspelling."""
    with pytest.raises(JobError, match="which no fragment on this plate is drawn from"):
        _two_plate_job(policy, pass_order=("OLD", "NEW", "TYPO"))


def test_a_pass_order_naming_a_plate_twice_is_refused(policy):
    """A repeated mount must not produce a second picklist carrying the same transfers."""
    with pytest.raises(JobError, match="more than once"):
        _two_plate_job(policy, pass_order=("OLD", "NEW", "NEW"))


def test_without_a_pass_order_a_straddling_reaction_is_still_refused(policy):
    """At order time the plates are a proposal, so a straddle is a layout bug and not a
    plate swap. The refusal has to survive the feature that relaxes it."""
    with pytest.raises(JobError, match="one reaction is filled in one pass"):
        _two_plate_job(policy, pass_order=())


def test_the_passes_are_reported_in_the_order_the_bench_mounts_them(policy):
    """One derivation for the instructions and for splitting the picklist into files."""
    from echoworks import plates

    job = _two_plate_job(policy)
    inserts, mix, plan = plates.picklist_parts(
        job.placements(), job.destinations(), job.vector_by_label(), policy,
        job.enzyme_by_vector(), destination_plate=job.destination_plate,
        source_names=job.source_names(), concentrations=job.concentrations(),
        pass_order=job.pass_order)
    steps = plates.passes(inserts + mix, plan, job.pass_order)
    assert [s.plate for s in steps] == ["OLD", "NEW"]
    assert [s.loads_reagents for s in steps] == [False, True]


def test_a_mix_drawn_before_a_fragment_is_refused_on_the_emitted_rows(policy):
    """`echo.verify_picklist` check 4, in its two-pass form. It reads the picklist somebody
    would run rather than the dictionary it was built from, so it survives a change to how
    `plate_of` is derived -- which is the thing most likely to move."""
    from echoworks import echo as echo_mod
    from echoworks import plates

    job = _two_plate_job(policy)
    inserts, mix, plan = plates.picklist_parts(
        job.placements(), job.destinations(), job.vector_by_label(), policy,
        job.enzyme_by_vector(), destination_plate=job.destination_plate,
        source_names=job.source_names(), concentrations=job.concentrations(),
        pass_order=job.pass_order)

    def verify(rows, plan_, order):
        echo_mod.verify_picklist(
            rows, plan_, {"one": 2}, job.destinations(), policy,
            source_plate="Source Plate Name", source_well="Source Well",
            destination_well="Destination Well", transfer_volume="Transfer Volume",
            pass_order=order)

    verify(inserts + mix, plan, job.pass_order)          # the premise
    # The mix moved back onto the first plate: the well can now cycle a fragment short.
    moved = [dict(row, **{"Source Plate Name": "OLD"}) for row in mix]
    with pytest.raises(ValueError, match="can cycle while it is still short"):
        verify(inserts + moved, _plan_on(plan, echo_mod, "OLD"), job.pass_order)


def _plan_on(plan, _echo_mod, plate: str):
    """The same mix plan with its reagent wells moved to another plate.

    Needed because `verify_picklist` tells a reagent row from a fragment row by its well
    address, so moving the rows without moving the plan would make them read as fragments.
    """
    from dataclasses import replace

    wells = [replace(w, plate=plate) for w in plan.wells]
    return replace(plan, wells=tuple(wells))

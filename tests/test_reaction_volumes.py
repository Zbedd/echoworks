"""Verify reaction sizes by physical destination, independently of planner arithmetic.

The fixture gives one nL per input base at the base DNA target. A test can
read the expected transfers off the input lengths, including when a reaction
grows. The same vector can have several formulations on the same source plate.
"""

from dataclasses import replace
from pathlib import Path

import pytest
import yaml

from echoworks import echo, plates


@pytest.fixture
def policy():
    params = yaml.safe_load((Path(echo.__file__).parent / "echo.example.yaml").read_text())
    params["dosing"].update(
        reaction_ul=2, overflow_reaction_ul=2.5, insert_fmol_per_ul_rxn=5,
        da_per_bp=1000, end_correction_da=0, eblock_stock_ng_ul=10, vector_ratio=2,
    )
    params["backbones"] = {
        "A": {"enzyme": "BsaI", "bp": 1000, "ng_per_ul": 100.0},
        "B": {"enzyme": "BsaI", "bp": 1000, "ng_per_ul": 25.0},
    }
    return echo.EchoPolicy.from_mapping(params)


def _plate(policy, labels, *, occupied=()):
    # Multiple lengths for a label denote distinct source plates in pass order.
    placements = [plates.Placement(j, f"A{i}", f"{label}_{j}", "A" * length, label, j)
                  for i, (label, lengths) in enumerate(labels.items(), 1)
                  for j, length in enumerate(lengths, 1)]
    destinations = {label: f"B{i}" for i, label in enumerate(labels, 1)}
    vectors = {label: label[0] for label in labels}
    sources = {p.plate: f"S{p.plate}" for p in placements}
    passes = tuple(sources.values()) if len(sources) > 1 else ()
    return plates.picklist_parts(
        placements, destinations, vectors, policy, {"A": "BsaI", "B": "BsaI"},
        source_names=sources, destination_plate="DEST", pass_order=passes, occupied=occupied,
    )


def test_direct_measurements_match_physical_addresses_before_falling_back(policy):
    placement = plates.Placement(1, "a01", "tube", "A" * 500, "one", 0, "source")
    measured = {echo.SourceWell("source", "A1"): 20}
    inserts, _, _ = plates.picklist_parts(
        [placement], {"one": "B1"}, {"one": "A"}, policy, {"A": "BsaI"},
        source_names={}, destination_plate="dest", concentrations=measured)
    assert inserts[0][plates.SOURCE_WELL] == "A1"
    assert inserts[0][plates.TRANSFER_VOLUME] == 250
    measured[echo.SourceWell("source", "A01")] = 10
    with pytest.raises(ValueError, match="duplicate concentration"):
        plates.pad_target_for([placement], policy, measured)


def test_policy_round_trip_and_legacy_scalar_records(policy):
    assert echo.EchoPolicy.from_mapping(policy.to_params()) == policy
    legacy = replace(policy, overflow_reaction_ul=None)
    assert "overflow_reaction_ul" not in legacy.to_params()["dosing"]
    assert echo.EchoPolicy.from_mapping(legacy.to_params()) == legacy
    labels = {"A1": [500], "B1": [1000]}
    _, mixes, plan = _plate(legacy, labels)
    assert [r[plates.TRANSFER_VOLUME] for r in mixes] == [1000, 1000]
    assert plan.reaction_ul_by_label == plan.mix_nl_by_label == {}
    assert echo.volume_records(plan, {"A1": "B1", "B1": "B2"}, "DEST") == []
    _, mixes, plan = _plate(policy, labels)
    assert [r[plates.TRANSFER_VOLUME] for r in mixes] == [1500, 1000]
    assert echo.volume_records(plan, {"A1": "B1", "B1": "B2"}, "DEST") == [
        {"plate": "DEST", "well": "B1", "volume_ul": 2},
        {"plate": "DEST", "well": "B2", "volume_ul": 2},
    ]
    with pytest.raises(ValueError, match="destination"):
        echo.volume_records(plan, {"A1": "B1"}, "DEST")


@pytest.mark.parametrize("value", [2, 1.5, float("nan"), float("inf"), 2.51, True, "unknown"])
def test_invalid_overflow_never_reaches_a_plate(policy, value):
    params = policy.to_params()
    params["dosing"]["overflow_reaction_ul"] = value
    with pytest.raises(ValueError, match="overflow_reaction_ul"):
        echo.EchoPolicy.from_mapping(params)


@pytest.mark.parametrize("section,key,value", [
    ("dosing", "reaction_ul", True),
    ("dosing", "intended_runs", True),
    ("dosing", "vector_ratio", -1),
    ("instrument", "droplet_nl", True),
    ("source_plate", "max_working_ul", float("inf")),
    ("master_mix", "enzyme_glycerol_pct", float("nan")),
    ("master_mix", "enzyme_glycerol_pct", -1),
    ("master_mix", "glycerol_table_max_pct", float("nan")),
    ("master_mix", "buffer_stock_x", float("inf")),
])
def test_invalid_numbers_cannot_disable_volume_checks(policy, section, key, value):
    params = policy.to_params()
    params[section][key] = value
    with pytest.raises(ValueError, match=key):
        echo.EchoPolicy.from_mapping(params)
    with pytest.raises(ValueError, match=key):
        replace(policy, **{key: value})


@pytest.mark.parametrize("section,name,key,value", [
    ("reagents", "BsaI", "u_per_ul", float("nan")),
    ("reagents", "BsaI", "u_per_ul", 0),
    ("reagents", "t4_ligase", "u_per_ul", True),
    ("backbones", "A", "ng_per_ul", True),
    ("backbones", "A", "bp", float("inf")),
])
def test_invalid_nested_numeric_inputs(policy, section, name, key, value):
    params = policy.to_params()
    params[section][name][key] = value
    with pytest.raises(ValueError, match=key):
        _plate(echo.EchoPolicy.from_mapping(params), {"A1": [500]})


def test_volume_choice_checks_vector_and_glycerol_before_padding(policy):
    # 0.575 fits the 0.52 fixed + 0.05 vector but 0.16 / 0.575 exceeds the
    # glycerol limit. B needs 0.20 of vector while A only needs 0.05.
    _, _, plan = _plate(policy, {
        "A1": [1400], "A2": [1425], "B1": [1275], "B2": [1300], "A3": [1300],
    })
    assert plan.reaction_ul_by_label == {
        "A1": 2, "A2": 2.5, "B1": 2, "B2": 2.5, "A3": 2,
    }
    assert plan.mix_nl_by_label == {
        "A1": 600, "A2": 1075, "B1": 725, "B2": 1200, "A3": 600,
    }
    with pytest.raises(ValueError, match="A4.*does not fit.*glycerol"):
        _plate(policy, {"A4": [1775]})
    with pytest.raises(ValueError, match="A4.*does not fit"):
        _plate(policy, {"A4": [2700]})
    with pytest.raises(ValueError, match="ng_per_ul"):
        _plate(replace(policy, backbones={"A": {"bp": 1000}}), {"A4": [700]})


def test_zero_water_is_an_exact_fit_and_recipe_uses_the_planned_length(policy):
    # 0.60 - 0.52 - 0.08 is zero even when floating-point subtraction disagrees.
    policy = replace(policy, backbones={"A": {**policy.backbones["A"], "ng_per_ul": 62.5}})
    _, _, plan = _plate(policy, {"A1": [1400]})
    assert plan.reaction_ul_by_label == {"A1": 2}
    assert echo.recipe_rows(policy, plan, None, {"A": 1000})[0].water_ul == 0
    with pytest.raises(ValueError, match="length differs"):
        echo.recipe_rows(policy, plan, None, {"A": 1001})


def test_shared_allocator_reserves_one_water_and_keeps_final_pass(policy):
    labels = {"A1": [1000], "A2": [1150], "A3": [1500], "A4": [1700],
              "A5": [500, 500], "A6": [500, 1000]}
    inserts, mixes, plan = _plate(policy, labels, occupied=[echo.SourceWell("S1", "P1")])
    assert plan.reaction_ul_by_label == {
        "A1": 2, "A2": 2, "A3": 2.5, "A4": 2.5, "A5": 2, "A6": 2.5,
    }
    assert len({w.at for w in plan.wells}) == len(plan.wells) == 6
    assert echo.SourceWell("S1", "P1") not in {w.at for w in plan.wells}
    assert {w.plate: w.draw_ul for w in plan.wells if w.is_water} == {"S1": .35, "S2": .35}
    assert [r[plates.TRANSFER_VOLUME] for r in mixes] == [850, 850, 800, 800, 850, 800]
    assert [r[plates.SOURCE_PLATE] for r in mixes] == ["S1"] * 4 + ["S2"] * 2
    water = [r for r in inserts if r[plates.SOURCE_WELL].startswith("P")]
    assert [r[plates.SOURCE_PLATE] for r in water] == ["S1", "S1", "S2", "S2"]
    dna = [r[plates.TRANSFER_VOLUME] for r in inserts if r not in water]
    assert dna == [length for lengths in labels.values() for length in lengths]

    # Exchange equal water draws across passes. Totals and source budgets
    # are still correct, but both destinations draw on the wrong pass.
    water[0][plates.DESTINATION_WELL], water[2][plates.DESTINATION_WELL] = (
        water[2][plates.DESTINATION_WELL], water[0][plates.DESTINATION_WELL])
    with pytest.raises(ValueError, match="final fragment pass"):
        echo.verify_picklist(
            inserts + mixes, plan, {k: len(v) for k, v in labels.items()},
            {k: f"B{i}" for i, k in enumerate(labels, 1)}, policy, pass_order=("S1", "S2"),
            source_plate=plates.SOURCE_PLATE, source_well=plates.SOURCE_WELL,
            destination_well=plates.DESTINATION_WELL, transfer_volume=plates.TRANSFER_VOLUME,
        )

    recipes = echo.recipe_rows(policy, plan, None, {"A": 1000})
    tubes = echo.preparation_rows(recipes, 0)
    assert sorted(t.reaction_ul for t in tubes) == [2, 2.5]
    assert all(f"for {t.reaction_ul:g} µL reactions" in t.contents() for t in tubes)
    for row in recipes:
        if row.is_water:
            continue
        well = plan.by_well(row.at)
        draw = well.draw_ul / well.reactions
        # Reconstruct the dose the destination sees from each source recipe.
        fraction = draw / row.load_ul
        assert row.vector_ul * fraction == pytest.approx(.05)
        assert row.buffer_ul * fraction == pytest.approx(.1 * well.reaction_ul)
        assert row.assembly_ul * fraction == pytest.approx(.06 * well.reaction_ul)
        assert row.t4_ligase_ul * fraction == pytest.approx(.1 * well.reaction_ul)
        glycerol = 8 * well.reaction_ul / draw
        dead = max(5, .49 * glycerol - .008 * glycerol**2)
        assert row.load_ul == pytest.approx(policy.min_working_ul + dead + well.draw_ul)


def test_same_draw_is_not_permission_to_exchange_mix_wells(policy):
    labels = {"A1": [1000], "A2": [1500]}
    inserts, mixes, plan = _plate(policy, labels)
    assert list(plan.mix_nl_by_label.values()) == [1000, 1000]

    def verify(rows):
        echo.verify_picklist(
            rows, plan, {"A1": 1, "A2": 1}, {"A1": "B1", "A2": "B2"}, policy,
            source_plate=plates.SOURCE_PLATE, source_well=plates.SOURCE_WELL,
            destination_well=plates.DESTINATION_WELL, transfer_volume=plates.TRANSFER_VOLUME,
        )

    verify(inserts + mixes)
    with pytest.raises(ValueError, match="wrong master mix from"):
        verify(inserts + [{**r, plates.SOURCE_WELL: other[plates.SOURCE_WELL]}
                          for r, other in zip(mixes, reversed(mixes))])
    with pytest.raises(ValueError, match="wrong master mix draw"):
        verify([{**inserts[0], plates.TRANSFER_VOLUME: 1025}, inserts[1],
                {**mixes[0], plates.TRANSFER_VOLUME: 975}, mixes[1]])
    with pytest.raises(ValueError, match="B1 totals 2500 nL, expected 2000"):
        verify([{**r, plates.DESTINATION_WELL: other[plates.DESTINATION_WELL]}
                for r, other in zip(inserts, reversed(inserts))] + mixes)


def test_split_mix_capacity_preserves_formulations(policy):
    # Two source wells can hold 3.2 nominal draws in aggregate, but each can
    # supply only one whole 1.5 uL draw. Three reactions require three wells.
    policy = replace(policy, max_working_ul=27.4, resuspension_ul=26)
    _, mixes, plan = _plate(policy, {"A1": [500], "A2": [500], "A3": [500]})
    assert len({r[plates.SOURCE_WELL] for r in mixes}) == 3
    assert all(w.load_ul <= 27.4 for w in plan.wells)
    assert len(echo.preparation_rows(echo.recipe_rows(policy, plan, None, {"A": 1000}), 0)) == 1


def test_recheck_each_source_even_when_destination_totals_still_match(policy):
    labels = {"A1": [1000], "A2": [1200], "A3": [1500]}
    inserts, mixes, plan = _plate(policy, labels)
    first, second, third, water = inserts

    def verify(rows):
        echo.verify_picklist(
            rows, plan, dict.fromkeys(labels, 1), {"A1": "B1", "A2": "B2", "A3": "B3"},
            policy, source_plate=plates.SOURCE_PLATE, source_well=plates.SOURCE_WELL,
            destination_well=plates.DESTINATION_WELL, transfer_volume=plates.TRANSFER_VOLUME,
        )

    verify(mixes + inserts[::-1])
    with pytest.raises(ValueError, match="destination plate"):
        verify([{**r, plates.DESTINATION_PLATE: "OTHER"} for r in inserts + mixes])
    with pytest.raises(ValueError, match="B1.*fragment or water"):
        verify([{**first, plates.SOURCE_WELL: second[plates.SOURCE_WELL]},
                second, third, water] + mixes)
    with pytest.raises(ValueError, match="B1.*fragment or water"):
        verify(inserts[:3] + [{**water, plates.TRANSFER_VOLUME: 100}] * 2 + mixes)
    for bad in (0, -25, float("inf"), float("nan")):
        with pytest.raises(ValueError, match="positive and finite"):
            verify(inserts[:3] + [{**water, plates.TRANSFER_VOLUME: bad}] + mixes)

    # Mutating the emitter's rows must not mutate the reference on the plan.
    first[plates.TRANSFER_VOLUME] += 25
    water[plates.TRANSFER_VOLUME] -= 25
    with pytest.raises(ValueError, match="B1.*fragment or water"):
        verify(inserts + mixes)


def test_a_missing_placement_cannot_silently_remove_a_destination(policy):
    one = plates.Placement(1, "A1", "first", "A" * 500, "first", 0)
    with pytest.raises(ValueError, match="every destination"):
        plates.picklist_parts(
            [one], {"first": "B1", "missing": "B2"}, {"first": "A", "missing": "A"},
            policy, {"A": "BsaI"}, source_names={1: "S1"}, destination_plate="DEST",
        )


def test_direct_picklist_cannot_assign_two_sizes_to_the_same_physical_well(policy):
    placements = [plates.Placement(1, "A1", "one", "A" * 1000, "one", 0),
                  plates.Placement(1, "A2", "two", "A" * 1500, "two", 0)]
    with pytest.raises(ValueError, match="destinations"):
        plates.picklist(placements, {"one": "B1", "two": "B01"}, {"one": "A", "two": "A"},
                        policy, {"A": "BsaI"}, source_names={1: "S1"}, destination_plate="DEST")

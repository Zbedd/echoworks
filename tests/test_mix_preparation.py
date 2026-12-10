"""Tube preparation and acoustic source loads are different physical quantities.

A split mix must be prepared once, with enough liquid to fill every source well after
pipetting loss. These checks pin pooling identity, component conservation, historical
zero-excess replay and the boundary that preparation never changes transfers or loads.
"""

from dataclasses import replace
from pathlib import Path

import pytest
import yaml

from echoworks import echo
from echoworks.render import instructions, pages


def _policy():
    config = yaml.safe_load((Path(echo.__file__).parent / "echo.example.yaml").read_text())
    config["backbones"] = {"VEC": {"enzyme": "BsaI", "bp": 5698, "ng_per_ul": 126.0}}
    return echo.EchoPolicy.from_mapping(config)


def _recipes():
    # Three aliquots with the GG50 well loads; fractions are independently specified.
    return [echo.RecipeRow(
        at=echo.SourceWell("PLATE", well), vector="VEC", enzyme="BsaI", reactions=count,
        load_ul=load, vector_bp=5698, vector_ng_ul=126,
        water_ul=load * .6, buffer_ul=load * .12, vector_ul=load * .08,
        assembly_ul=load * .08, t4_ligase_ul=load * .12,
        assembly_product="BsaI-HFv2", buffer_stock_x=10,
    ) for well, count, load in [("P1", 18, 54.7), ("P2", 18, 54.7), ("P3", 16, 51.4)]]


def test_three_source_wells_use_one_tube_with_excess_outside_the_wells():
    rows = _recipes()
    preparation, = echo.preparation_rows(rows, 10)
    assert preparation.reactions == 52
    assert preparation.load_ul == pytest.approx(160.8)
    assert preparation.prepare_ul == pytest.approx(176.88)
    assert preparation.wells == tuple(rows)
    assert [row.load_ul for row in rows] == [54.7, 54.7, 51.4]
    assert preparation.component_volumes() == pytest.approx(
        [106.128, 21.2256, 14.1504, 14.1504, 21.2256])
    assert sum(float(value) for _, _, value in preparation.components()) == pytest.approx(176.88)


@pytest.mark.parametrize("change", [
    {"vector": "OTHER"}, {"enzyme": "BsmBI"}, {"vector_ng_ul": 252},
    {"assembly_product": "different stock"}, {"buffer_stock_x": 5},
    {"water_ul": 54.7 * .59, "buffer_ul": 54.7 * .13},
])
def test_formulations_with_different_stocks_or_proportions_are_not_pooled(change):
    row = _recipes()[0]
    changed = replace(row, at=echo.SourceWell("PLATE", "P4"), **change)
    assert len(echo.preparation_rows([row, changed], 10)) == 2


def test_same_mix_on_two_plates_is_one_tube_and_water_needs_no_recipe():
    first, second, _ = _recipes()
    second = replace(second, at=echo.SourceWell("OTHER_PLATE", "P1"))
    water = echo.RecipeRow(echo.SourceWell("PLATE", "P4"), "", "", 52, 30)
    tube, = echo.preparation_rows([first, second, water], 10)
    assert tube.wells == (first, second)
    assert tube.prepare_ul == pytest.approx(120.34)


def test_unknown_backbone_recipe_remains_unknown():
    row = echo.RecipeRow(echo.SourceWell("PLATE", "P1"), "VEC", "BsaI", 1, 25.8)
    tube, = echo.preparation_rows([row], 10)
    assert tube.unpinned
    assert {value for _, _, value in tube.components()} == {"?"}


@pytest.mark.parametrize("pct", [-1, float("nan"), float("inf"), -float("inf")])
def test_invalid_excess_cannot_create_a_plausible_recipe(pct):
    params = _policy().to_params()
    params["master_mix"]["preparation_excess_pct"] = pct
    with pytest.raises(ValueError, match="preparation_excess_pct"):
        echo.EchoPolicy.from_mapping(params)
    with pytest.raises(ValueError, match="preparation_excess_pct"):
        echo.preparation_rows(_recipes(), pct)


def test_locked_excess_round_trips_and_an_old_lock_keeps_zero():
    policy = _policy()
    assert policy.preparation_excess_pct == 10
    assert echo.EchoPolicy.from_mapping(policy.to_params()) == policy
    old = policy.to_params()
    del old["master_mix"]["preparation_excess_pct"]
    restored = echo.EchoPolicy.from_mapping(old)
    assert restored.preparation_excess_pct == 0
    assert restored.to_params()["master_mix"]["preparation_excess_pct"] == 0
    tube, = echo.preparation_rows(_recipes(), restored.preparation_excess_pct)
    assert tube.prepare_ul == pytest.approx(160.8)


def test_preparation_allowance_does_not_change_source_planning():
    policy = _policy()
    kwargs = dict(vector_by_label={f"rxn{i}": "VEC" for i in range(52)}, mix_nl=1650,
                  water_nl={}, enzyme_by_vector={"VEC": "BsaI"})
    planned = echo.mix_plan(policy=policy, **kwargs)
    old = echo.mix_plan(policy=replace(policy, preparation_excess_pct=0), **kwargs)
    assert planned == old
    assert echo.recipe_rows(policy, planned, 1650, {"VEC": 5698}) == echo.recipe_rows(
        replace(policy, preparation_excess_pct=0), old, 1650, {"VEC": 5698})


def test_renderers_agree_on_tube_recipe_and_separate_aliquot_amounts():
    policy, rows = _policy(), _recipes()
    markdown = "\n".join(instructions._mix_recipe_section(policy, rows))
    headers, table = pages._recipe_table(rows, policy)
    assert len(table) == 1
    assert table[0][0] == "MM1"
    assert table[0][headers.index("make")] == "176.88"
    assert "**10% excess**" in markdown
    assert "| MM1 | VEC (5698 bp at 126 ng/µL) | 52 | 176.88 |" in markdown
    for row in rows:
        assert f"| {row.at} | MM1 (VEC) | {row.load_ul:.2f} |" in markdown
        assert any(f"{row.at}: {row.load_ul:.2f} µL MM1" in note
                   for note in pages._recipe_notes(rows, policy))
    tube, = echo.preparation_rows(rows, 10)
    for _, _, value in tube.components():
        assert value in table[0]
        assert value in markdown


def test_rounding_conserves_total_even_with_no_water():
    row = replace(_recipes()[0], load_ul=.03, water_ul=0, buffer_ul=.0075,
                  vector_ul=.0075, assembly_ul=.0075, t4_ligase_ul=.0075)
    tube, = echo.preparation_rows([row], 0)
    printed = [float(value) for _, _, value in tube.components()]
    assert sum(printed) == pytest.approx(.03)
    assert min(printed) >= 0
    assert all(abs(exact - shown) < .01
               for exact, shown in zip(tube.component_volumes(), printed))


def test_ingredient_sum_matches_the_displayed_total_at_a_binary_half_tie():
    row = _recipes()[0]
    load = 26.55
    scaled = {field: getattr(row, field) * load / row.load_ul for field in
              ("water_ul", "buffer_ul", "vector_ul", "assembly_ul", "t4_ligase_ul")}
    tube, = echo.preparation_rows([replace(row, load_ul=load, **scaled)], 10)
    assert f"{tube.prepare_ul:.2f}" == "29.21"
    assert sum(float(value) for _, _, value in tube.components()) == pytest.approx(29.21)

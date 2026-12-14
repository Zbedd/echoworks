"""The lab's door: three files in, a plate out — and the invariant that keeps it honest.

Nobody in this lab uses ``echoworks_io``; the campaign has its own adaptor. That is exactly
why it needs pinning hardest. A path only strangers exercise is a path that rots, and the
symptom is not a crash — it is a lab member somewhere getting a well-formed picklist for a
plate that is subtly not theirs.

Two kinds of test here:

* **The refusals**, driven with files that are deliberately wrong. A recipe naming a tube
  the sheet does not carry is the one that matters most: it produces a reaction dosed one
  fragment short, and a short Golden Gate still cycles, still gives colonies, and comes back
  days later looking exactly like a bad ligation.
* **The round trip**, which is the structural guarantee. A ``Job`` built by *either*
  converter, written out through this one and read back, must be the same job. It is the
  same test ``## Configs and locks`` already sets for a lock — feed it back in and get the
  same run — applied to the seam between the two front doors.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pytest
import yaml

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO / "src"))

from echoworks import build as build_mod  # noqa: E402
from echoworks.echo import EchoPolicy  # noqa: E402
from echoworks.job import Job  # noqa: E402
from echoworks_io import read as read_mod  # noqa: E402
from echoworks_io import write as write_mod  # noqa: E402

EXAMPLE = REPO / "src" / "echoworks" / "echo.example.yaml"

SHEET = """name,plate,well,bp,sequence,ng_per_ul
a,PLATE1,A1,600,{a},20
b,PLATE1,A2,400,{b},20
c,PLATE1,A3,500,{c},20
"""
RECIPE = """reaction,backbone,f1,f2
B1,MY_VECTOR,a,b
B2,MY_VECTOR,c,
"""


def _dna(left: str, body_len: int, right: str) -> str:
    """An eBlock with real BsaI adapters, so `--check-assembly` has something to digest."""
    body = "ACGT" * body_len
    core = f"{left}{body}{right}"
    return f"ATACTACGGTCTCA{core}TGAGACCGTAGTAT"


@pytest.fixture
def plate(tmp_path) -> Path:
    """Three files a lab member could have typed, with a config that actually doses."""
    seqs = {"a": _dna("AGGA", 143, "CTCA"), "b": _dna("CTCA", 93, "TTCC"),
            "c": _dna("AGGA", 118, "TTCC")}
    lengths = {k: len(v) for k, v in seqs.items()}
    sheet = "name,plate,well,bp,sequence,ng_per_ul\n" + "".join(
        f"{k},PLATE1,A{i+1},{lengths[k]},{seqs[k]},20\n" for i, k in enumerate("abc"))
    (tmp_path / "source_sheet.csv").write_text(sheet)
    (tmp_path / "recipe.csv").write_text(RECIPE)
    config = yaml.safe_load(EXAMPLE.read_text())
    config["backbones"] = {"MY_VECTOR": {"enzyme": "BsaI", "bp": 5698, "ng_per_ul": 126.0}}
    (tmp_path / "echo.yaml").write_text(yaml.safe_dump(config, sort_keys=True))
    return tmp_path


def _job(plate: Path) -> Job:
    job, _ = read_mod.read([plate / "source_sheet.csv"], plate / "recipe.csv",
                           plate / "echo.yaml", destination_plate="PCR96-1")
    return job


# -- the door opens ------------------------------------------------------------------------

def test_three_files_become_a_plate(plate):
    job = _job(plate)
    assert len(job.tubes) == 3
    assert [r.label for r in job.reactions] == ["B1", "B2"]
    assert job.reactions[0].fragments == ("a", "b")
    # `reaction` doubles as the destination well: a person writing `B1` means the well, and
    # making them write it twice is how the two come to disagree.
    assert job.destinations() == {"B1": "B1", "B2": "B2"}
    assert job.measured is True


def test_a_plate_from_three_files_emits_a_picklist(plate, tmp_path):
    written = build_mod.build(_job(plate), tmp_path / "out", "20260901T000000Z")
    names = {p.name for p in written}
    assert {"echo.csv", "wells.md", "instructions.md", "run.lock.yaml"} <= names
    rows = (tmp_path / "out" / "echo.csv").read_text().strip().splitlines()
    assert rows[0].startswith("Source Plate Name")
    # Every reaction lands on its nominal volume, which is the invariant the whole dosing
    # scheme exists to hold -- checked here through the LAB's door, not the campaign's.
    import csv
    totals = {}
    for row in csv.DictReader((tmp_path / "out" / "echo.csv").open()):
        totals.setdefault(row["Destination Well"], 0.0)
        totals[row["Destination Well"]] += float(row["Transfer Volume"])
    assert set(totals) == {"B1", "B2"}
    assert all(abs(v - 2000.0) < 1e-6 for v in totals.values()), totals
    lock = yaml.safe_load((tmp_path / "out" / "run.lock.yaml").read_text())
    assert "reaction_volumes" not in lock
    assert "mix source" not in (tmp_path / "out" / "wells.md").read_text()


def test_standalone_reports_resolved_volumes_and_distinct_mix_draws(plate, tmp_path, monkeypatch):
    """One backbone can have two formulations. Every output must identify the right one."""
    import csv

    from matplotlib.figure import Figure
    from echoworks.plates import transfer_digest

    config = yaml.safe_load((plate / "echo.yaml").read_text())
    config["dosing"]["overflow_reaction_ul"] = 2.5
    (plate / "echo.yaml").write_text(yaml.safe_dump(config))
    (plate / "source_sheet.csv").write_text(
        "name,plate,well,bp,ng_per_ul\na,PLATE1,A1,1000,10\n"
        "b,PLATE1,A2,900,10\nc,PLATE1,A3,500,10\n")
    (plate / "recipe.csv").write_text(
        "reaction,label,backbone,f1,f2\nB1,larger,MY_VECTOR,a,b\n"
        "B2,smaller,MY_VECTOR,c,\nB3,medium,MY_VECTOR,b,\n")
    job = _job(plate)
    assert write_mod.round_trips(job, tmp_path / "roundtrip") == []

    maps = {}
    savefig = Figure.savefig

    def record_text(figure, path, *args, **kwargs):
        labels = [text.get_text() for axis in figure.axes for text in axis.texts]
        legend = [text.get_text() for key in figure.legends for text in key.get_texts()]
        maps[Path(path).name] = (labels, legend)
        return savefig(figure, path, *args, **kwargs)

    monkeypatch.setattr(Figure, "savefig", record_text)
    out = tmp_path / "out"
    build_mod.build(job, out, "20261214T000000Z")
    lock = yaml.safe_load((out / "run.lock.yaml").read_text())
    assert lock["echo"]["dosing"]["overflow_reaction_ul"] == 2.5
    expected = {"B1": 2.5, "B2": 2, "B3": 2}
    assert lock["reaction_volumes"] == [
        {"plate": "PCR96-1", "well": well, "volume_ul": size}
        for well, size in expected.items()]
    with (out / "echo.csv").open() as handle:
        rows = list(csv.DictReader(handle))
    assert lock["transfer_sha256"] == transfer_digest(rows[::-1])
    assert lock["transfer_sha256"] != transfer_digest([*rows, rows[0]])
    mixes = {entry["well"] for entry in lock["reagent_wells"] if entry["holds"] != "water"}
    assert len(mixes) == 2
    wells = (out / "wells.md").read_text()
    instructions = (out / "instructions.md").read_text()
    labels, destination_legend = maps["destination_plate.png"]
    sources, source_legend = maps["source_plate.png"]
    assert "plate's largest insert" not in instructions
    for label, well in job.destinations().items():
        size = expected[well]
        transfers = [row for row in rows if row["Destination Well"] == well]
        assert sum(float(row["Transfer Volume"]) for row in transfers) == size * 1000
        mix, = [row for row in transfers
                if f"{row['Source Plate Name']}:{row['Source Well']}" in mixes]
        source = f"{mix['Source Plate Name']}:{mix['Source Well']}"
        draw = float(mix["Transfer Volume"])
        summary, = [line for line in wells.splitlines()
                    if line.startswith(f"| {label} | {well} |")]
        assert summary.endswith(f"| {source} | {draw:g} | {size:g} |")
        assert f"{label}\n{size:g} µL" in labels
        assert f"MY_VECTOR\n{size:g} µL rxn" in sources
        for legend in (source_legend, destination_legend):
            assert any(f"{draw / 1000:g} µL draw for {size:g} µL" in row for row in legend)
        assert (f"| {source} | MY_VECTOR | {1 if size == 2.5 else 2} | {size:g} | "
                f"{draw / 1000:g} | {size / 10:.3f} | BsaI-HFv2 {size * .06:.3f} | "
                f"{size / 10:.3f} |") in instructions


# -- the refusals that stand in for the sequence join ---------------------------------------

def test_a_recipe_naming_a_tube_the_sheet_lacks_is_refused(plate):
    """The single most valuable refusal on this door.

    Nothing downstream could see it: the picklist would be well-formed, every well it names
    would exist, and the reaction would still total its nominal volume because the mix is
    drawn as the remainder.
    """
    (plate / "recipe.csv").write_text("reaction,backbone,f1,f2\nB1,MY_VECTOR,a,typo\n")
    with pytest.raises(ValueError, match="which no row of the source sheet names"):
        _job(plate)


def test_a_sheet_with_neither_length_nor_sequence_is_refused(plate):
    """The dose is molar. A volume comes from a length and a concentration."""
    (plate / "source_sheet.csv").write_text("name,plate,well,ng_per_ul\na,PLATE1,A1,20\n")
    with pytest.raises(read_mod.ReadError, match="bp or sequence"):
        _job(plate)


@pytest.mark.parametrize("column", ["ng_per_ul", "yield_ng"])
def test_a_half_measured_sheet_is_refused(plate, column):
    """One plate cannot be half measured: nothing in the picklist would say which tubes were
    dosed off a number and which off an assumption."""
    text = (plate / "source_sheet.csv").read_text().replace(",20\n", ",\n", 1)
    (plate / "source_sheet.csv").write_text(text.replace("ng_per_ul", column))
    with pytest.raises(read_mod.ReadError, match="half measured"):
        _job(plate)


def test_complete_or_absent_yields_remain_valid(plate):
    sheet = plate / "source_sheet.csv"
    text = sheet.read_text().replace("ng_per_ul", "yield (ng)")
    sheet.write_text(text)
    job = _job(plate)
    assert all(t.ng_per_ul == 20 / job.policy.resuspension_ul for t in job.tubes)
    sheet.write_text(text.replace(",20\n", ",\n"))
    assert not _job(plate).measured


def test_a_column_matched_by_position_is_never_accepted(plate):
    """A sheet read positionally is a well-formed picklist for the wrong molecules."""
    (plate / "source_sheet.csv").write_text("col1,col2,col3,col4\na,PLATE1,A1,600\n")
    with pytest.raises(read_mod.ReadError, match="matched by NAME, never by position"):
        _job(plate)


def test_a_reaction_with_no_backbone_is_refused(plate):
    """The mix is made per backbone and its enzyme comes from there."""
    (plate / "recipe.csv").write_text("reaction,backbone,f1\nB1,,a\n")
    with pytest.raises(read_mod.ReadError, match="name no backbone"):
        _job(plate)


def test_long_form_recipes_are_accepted(plate):
    """What a script emits: one row per fragment, repeating the reaction."""
    (plate / "recipe.csv").write_text(
        "reaction,backbone,fragment\nB1,MY_VECTOR,a\nB1,MY_VECTOR,b\nB2,MY_VECTOR,c\n")
    job = _job(plate)
    assert job.reactions[0].fragments == ("a", "b")
    assert job.reactions[1].fragments == ("c",)


# -- the invariant --------------------------------------------------------------------------

def test_a_job_survives_the_round_trip(plate, tmp_path):
    """``read(*write(job))`` is the same job, on every field that reproduces a run.

    This is what makes the two front doors one implementation rather than two that happen to
    agree today. When it fails it names the field, and that name is the deliverable: it is
    the thing the three-file contract cannot express.
    """
    assert write_mod.round_trips(_job(plate), tmp_path / "rt") == []


def test_pass_order_survives_the_files_without_extra_arguments(plate, tmp_path):
    """The mounting order decides where mix lives and must travel with the saved job."""
    from dataclasses import replace

    original = _job(plate)
    job = replace(original, tubes=tuple(
        replace(t, plate="PLATE2") if t.name == "b" else t for t in original.tubes),
        pass_order=("PLATE2", "PLATE1"))
    sheet, recipe, config = write_mod.write(job, tmp_path / "rt")
    reread, _ = read_mod.read([sheet], recipe, config, destination_plate=job.destination_plate)
    assert reread.pass_order == ("PLATE2", "PLATE1")
    assert reread.dosing_key() == job.dosing_key()
    assert write_mod.round_trips(job, tmp_path / "checked") == []


def test_standalone_build_emits_each_source_pass_and_adds_mix_last(plate, tmp_path):
    """A reaction spanning source plates gets no enzyme before its last DNA fragment."""
    import csv
    from dataclasses import replace

    original = _job(plate)
    job = replace(original, tubes=tuple(
        replace(t, plate="PLATE2") if t.name in {"b", "c"} else t
        for t in original.tubes), pass_order=("PLATE1", "PLATE2"))
    out = tmp_path / "multipass"
    written = build_mod.build(job, out, "20261210T000000Z")
    picklists = sorted(p for p in written if p.suffix == ".csv")
    assert len(picklists) == 2
    assert not (out / "echo.csv").exists()
    rows = [list(csv.DictReader(p.open())) for p in picklists]
    assert [{r["Source Plate Name"] for r in batch} for batch in rows] == [
        {"PLATE1"}, {"PLATE2"}]
    assert all(r["Source Well"] == "A1" for r in rows[0])
    totals = {}
    for batch in rows:
        for row in batch:
            well = row["Destination Well"]
            totals[well] = totals.get(well, 0) + float(row["Transfer Volume"])
    assert totals == {"B1": 2000, "B2": 2000}
    lock = yaml.safe_load((out / "run.lock.yaml").read_text())
    assert lock["pass_order"] == ["PLATE1", "PLATE2"]
    instructions = (out / "instructions.md").read_text()
    assert "Two-pass run" in instructions
    assert "| 2 | `PLATE2` |" in instructions


def test_a_withdrawn_reagent_plate_config_cannot_be_silently_ignored(plate):
    config = plate / "echo.yaml"
    params = yaml.safe_load(config.read_text())
    params["job"] = {"reagent_plate": "MIX"}
    config.write_text(yaml.safe_dump(params))
    with pytest.raises(read_mod.ReadError, match="separate reagent plates are not supported"):
        _job(plate)


def test_the_round_trip_notices_a_field_it_cannot_carry(plate, tmp_path):
    """A guard on the guard: an invariant that cannot fail is not an invariant.

    ``notes`` is excluded from ``dosing_key`` on purpose, so perturbing something that IS in
    it must be caught -- otherwise a green round trip would mean nothing.
    """
    from dataclasses import replace

    job = _job(plate)
    moved = replace(job, destination_plate="SOMEWHERE ELSE")
    sheet, recipe, config = write_mod.write(job, tmp_path / "rt")
    reread, _ = read_mod.read([sheet], recipe, config, destination_plate="PCR96-1")
    assert reread.dosing_key() != moved.dosing_key()


def test_the_example_config_refuses_to_dose_until_it_is_filled_in():
    """The shipped config must not carry another lab's numbers, and must say so out loud.

    A default here would be a backbone concentration nobody chose, applied to somebody
    else's plasmid, changing no transfer volume and therefore invisible in every output.
    """
    policy = EchoPolicy.from_mapping(yaml.safe_load(EXAMPLE.read_text()))
    assert policy.backbones, "the example must show the shape of a backbone entry"
    with pytest.raises(ValueError, match="has no `ng_per_ul`"):
        policy.vector_ng_per_ul("MY_VECTOR")


def test_the_assembly_check_runs_through_the_lab_door(plate, tmp_path):
    """`--check-assembly` reaches the fidelity module and refuses DNA that cannot circularise."""
    job = _job(plate)
    written = build_mod.build(job, tmp_path / "ok", "20260901T000000Z",
                              check_fidelity=True,
                              backbone_ends={"MY_VECTOR": ("AGGA", "TTCC")})
    assert written
    assert yaml.safe_load((tmp_path / "ok" / "run.lock.yaml").read_text())["fidelity_checked"]

    # ... and the same plate against a backbone whose ends the inserts cannot enter.
    with pytest.raises(build_mod.BuildError, match="cannot ligate into the vector"):
        build_mod.build(job, tmp_path / "bad", "20260901T000000Z", check_fidelity=True,
                        backbone_ends={"MY_VECTOR": ("TATG", "TAAT")})


# -- what did not arrive --------------------------------------------------------------------

def test_a_missing_tube_drops_its_whole_reaction(plate):
    """The failure is a TUBE and the exclusion is a REACTION.

    Identical DNA is bought once, so one tube feeds as many reactions as share it. Dropping
    the reaction rather than its missing transfer is the point: a destination well dosed with
    every fragment but one still cycles, still ligates what it has and still gives colonies,
    so at the bench a short reaction is indistinguishable from a working one.
    """
    (plate / "missing.txt").write_text("# the vendor's failure notice\nb\n")
    job, casualties = read_mod.read(
        [plate / "source_sheet.csv"], plate / "recipe.csv", plate / "echo.yaml",
        destination_plate="PCR96-1", undelivered=plate / "missing.txt")
    # B1 needed a and b; B2 needed only c.
    assert [r.label for r in job.reactions] == ["B2"]
    assert casualties == {"B1": ("b",)}
    # The tube itself stays: it is still physically on the plate, and the reagent row has to
    # walk around it. Removing it would have the mix pipetted onto somebody's DNA.
    assert len(job.tubes) == 3


def test_a_name_that_matches_nothing_is_refused(plate):
    """A typo that silently matched nothing would build the plate INCLUDING the reaction that
    cannot be built -- the failure the list exists to prevent, via the mechanism meant to
    prevent it."""
    (plate / "missing.txt").write_text("bb\n")
    with pytest.raises(ValueError, match="are not on this plate"):
        read_mod.read([plate / "source_sheet.csv"], plate / "recipe.csv", plate / "echo.yaml",
                      destination_plate="PCR96-1", undelivered=plate / "missing.txt")


def test_a_plate_with_nothing_left_is_refused(plate):
    """A folder holding documents for no reactions reads as one that ran."""
    (plate / "missing.txt").write_text("a\nc\n")
    with pytest.raises(ValueError, match="nothing left to build"):
        read_mod.read([plate / "source_sheet.csv"], plate / "recipe.csv", plate / "echo.yaml",
                      destination_plate="PCR96-1", undelivered=plate / "missing.txt")


def test_comments_and_blank_lines_are_ignored(plate):
    """`#` starts a comment, so the list can say WHY -- the only place that gets recorded."""
    (plate / "missing.txt").write_text("# shipped short 2026-09-01\n\nb  # no yield\n")
    assert read_mod.read_undelivered(plate / "missing.txt") == ["b"]


def test_the_reduced_plate_still_round_trips(plate, tmp_path):
    """A plate short of a reaction is still a plate, and must survive the contract intact."""
    (plate / "missing.txt").write_text("b\n")
    job, _ = read_mod.read([plate / "source_sheet.csv"], plate / "recipe.csv",
                           plate / "echo.yaml", destination_plate="PCR96-1",
                           undelivered=plate / "missing.txt")
    assert write_mod.round_trips(job, tmp_path / "rt") == []

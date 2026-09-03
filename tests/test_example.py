"""The shipped example actually works.

An example that stopped building would be worse than none. It is the first thing a new user
copies, so a broken one fails in front of somebody who has no way to tell whether the fault
is theirs. Nothing else in the suite touches these files, so without this they would rot the
first time a column name or a default moved.

This runs the example exactly as the README tells a person to: copy the folder, build in the
copy. It never writes into `examples/` itself, which is the same rule the README gives.
"""

from __future__ import annotations

import shutil
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parent.parent
EXAMPLE = REPO / "examples"


@pytest.fixture
def copied(tmp_path) -> Path:
    """The example, copied the way a person is told to copy it."""
    target = tmp_path / "my_plate"
    shutil.copytree(EXAMPLE, target)
    return target


def test_the_example_ships_the_three_files_and_nothing_stale(copied):
    """Exactly the inputs, the two runners and a README. No output folder left behind."""
    names = {p.name for p in copied.iterdir()}
    assert {"source_sheet.csv", "recipe.csv", "echo.yaml"} <= names
    assert {"run.sh", "use_from_python.py", "README.md"} <= names
    assert not [p for p in copied.iterdir() if p.is_dir()], \
        "an output folder was committed into examples/; it should be built, not shipped"


def test_the_example_builds_a_plate_that_doses_correctly(copied):
    """Every reaction lands on its nominal volume. This is the whole point of the tool."""
    import csv

    from echoworks.build import build
    from echoworks_io import read_job

    job, dropped = read_job([copied / "source_sheet.csv"], copied / "recipe.csv",
                            copied / "echo.yaml", destination_plate="PCR96-1")
    assert not dropped
    assert len(job.reactions) == 3, "the example is meant to show one-, and two-fragment reactions"
    assert {len(r.fragments) for r in job.reactions} == {1, 2}

    out = copied / "out"
    build(job, out, "20260101T000000Z")
    totals: dict = {}
    for row in csv.DictReader((out / "echo.csv").open()):
        totals.setdefault(row["Destination Well"], 0.0)
        totals[row["Destination Well"]] += float(row["Transfer Volume"])
    assert set(totals) == {"A1", "A2", "A3"}
    assert all(abs(v - 2000.0) < 1e-6 for v in totals.values()), totals


def test_the_example_dna_survives_the_assembly_check(copied):
    """`run.sh` passes `--check-assembly`, so the shipped sequences have to pass it.

    If they did not, the first thing a new user ran would refuse, and they would have no way
    to tell whether they had broken it.
    """
    from echoworks import fidelity
    from echoworks.build import build
    from echoworks_io import read_job

    job, _ = read_job([copied / "source_sheet.csv"], copied / "recipe.csv",
                      copied / "echo.yaml", destination_plate="PCR96-1")
    problems = fidelity.check_job(
        job, fidelity.enzymes_from_config(job.policy.enzymes),
        backbone_ends={"pVEC1": ("AGGA", "TTCC")})
    assert not problems, problems
    build(job, copied / "out", "20260101T000000Z", check_fidelity=True,
          backbone_ends={"pVEC1": ("AGGA", "TTCC")})


def test_use_from_python_runs(copied):
    """The second runner, executed rather than read."""
    result = subprocess.run([sys.executable, "use_from_python.py"], cwd=copied,
                            capture_output=True, text=True)
    assert result.returncode == 0, result.stderr[-2000:]
    assert (copied / "out_from_files" / "echo.csv").exists()
    assert (copied / "out_from_objects" / "echo.csv").exists()

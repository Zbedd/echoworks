"""The package installs correctly, not just imports correctly.

Everything else in this suite runs against a source tree, which is what a developer has and
what nobody else does. A wheel is what a lab member gets, and the difference between the two
is where a specific kind of bug lives: a file that is present on disk, imported happily by
every test, and simply absent from the artifact that gets installed.

That happened. `echo.example.yaml` was missing from the wheel until 2026-09-03, so a real
install would have imported fine, passed `echoworks --help`, and raised FileNotFoundError the
moment somebody ran `echoworks init`. Editable installs hide it completely, and an editable
install is what everyone who worked on this had.

So this checks the declaration rather than the file. Building a wheel in a test is slow and
needs a build backend; asserting that every non-Python file is covered by a `package-data`
pattern is fast, needs nothing, and fails in the commit that adds an uncovered file.
"""

from __future__ import annotations

import fnmatch
import tomllib
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
SRC = REPO / "src"


def _package_data() -> dict:
    data = tomllib.loads((REPO / "pyproject.toml").read_text())
    return data.get("tool", {}).get("setuptools", {}).get("package-data", {})


def test_every_shipped_non_python_file_is_declared():
    """A data file setuptools was not told about is a file that is not in the wheel."""
    patterns = _package_data()
    # Only real packages. `*.egg-info` is a build artifact that setuptools regenerates and
    # git ignores, and `__pycache__` is not source either. Walking them would make this test
    # fail on a clean checkout the moment somebody installed with `-e`.
    packages = [d for d in SRC.iterdir() if (d / "__init__.py").exists()]
    missing = []
    for package_dir in sorted(packages):
        for path in sorted(package_dir.rglob("*")):
            if path.is_dir() or path.suffix == ".py" or "__pycache__" in path.parts:
                continue
            package, name = package_dir.name, path.name
            if not any(fnmatch.fnmatch(name, pat) for pat in patterns.get(package, [])):
                missing.append(str(path.relative_to(REPO)))
    assert not missing, (
        f"{missing} would not be included in a wheel.\n"
        f"Add a pattern under [tool.setuptools.package-data] in pyproject.toml. Until you "
        f"do, the file is present for anyone who installed with `-e` and absent for "
        f"everyone else, which is the hardest version of this bug to notice.")


def test_the_example_config_is_where_the_code_looks_for_it():
    """`cli.init` copies this file. If it moved, the first command a new user runs breaks."""
    import echoworks

    example = Path(echoworks.__file__).parent / "echo.example.yaml"
    assert example.exists(), f"{example} is missing; `echoworks init` copies it"
    assert "backbones:" in example.read_text(), \
        "the example config must carry the one block a user has to fill in"


def test_the_console_script_is_declared():
    """`echoworks` on the PATH is the whole interface for most users."""
    data = tomllib.loads((REPO / "pyproject.toml").read_text())
    scripts = data["project"].get("scripts", {})
    assert scripts.get("echoworks") == "echoworks.cli:main", scripts


def test_the_core_declares_no_dependencies():
    """The engine takes objects and returns objects, so a picklist from CSVs costs nothing.

    Stated as a test because it is easy to add a dependency to the core by accident and hard
    to notice: it would work everywhere it was developed.
    """
    data = tomllib.loads((REPO / "pyproject.toml").read_text())
    assert data["project"]["dependencies"] == [], (
        "the core gained a dependency. If the emit or IO layer needs it, put it in the "
        "matching extra instead.")

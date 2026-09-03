"""``echoworks`` must stay installable, and pure, without anybody remembering to check.

The package exists so a lab member with a plate and a spreadsheet can build a picklist. That
only stays true while it does not quietly acquire a dependency on this repo -- and the way
it would acquire one is not a decision anybody makes. It is a convenience import inside a
function body, added while fixing something else, that nothing executes and no test reaches.
``ruff``'s ``F821`` cannot see it (the name resolves fine), and a test that merely calls the
function around it only asks whether the target exists, not which package it is in.

So this file asserts the layering in ``echoworks/__init__`` rather than trusting it, and it
does so **statically** -- walking the AST of every module -- because half of this repo's
import graph sits inside function bodies and is never executed by merely importing anything.

## Two rules, and they are not the same rule

**Every import must be something the package DECLARES.** Not "must not import this repo" --
that was the first version of this rule and it was the wrong shape twice over. It named a
package this one is not supposed to know exists, which is a dependency spelled backwards; and
being a denylist it caught exactly one mistake, so ``import scipy`` or ``import requests``
would have sailed through and broken the install for a lab member with neither.

So the rule is inverted. The allowed set is derived from the package's own
``pyproject.toml``: the standard library, plus what it declares as a dependency, plus itself
and its own sibling. Anything else fails, whatever it is called -- which means this file
keeps working unchanged on the day the package moves to a repository of its own, and the
consumer that used to be named here is then just one more thing that was never declared.

**The suite is walked by that same rule**, because a test reaching for a consumer is the one
import nothing else here would see: no module under ``src`` names it, so no walk of the
package finds it, and on a development machine where the consumer is installed the import
would simply succeed -- quietly, in exactly the setting where somebody would go looking. A
package's tests have to run where its consumers do not exist; that is most of what being a
package means.

**The core may not touch a file format, in either direction.** ``csv``, ``pandas``,
``openpyxl``, ``yaml`` are how a file becomes data, and the core takes objects and Mappings.
This is the rule that keeps a vendor renaming a column from being able to reach the
arithmetic, and it is why ``echoworks_io`` and ``order.echo_adaptor`` are peers *outside*
the core rather than modules within it.

The exemptions below encode the layers ``echoworks/__init__`` describes, and each is narrow:

* **L1, the emit layer** (``WRITES``) may draw and may serialise, because producing the
  picklist and the lock is what it is *for*. It still may not read. That asymmetry is
  deliberate: an output format is fixed by the instrument and the bench, an input format by
  whoever emailed you a spreadsheet, and only the second churns.
* **L3, the driver** (``DRIVERS``) may read, because somebody has to open the file the user
  named. It computes nothing, so a format reaching it reaches nothing else.
* **L2, the converters** (``CONVERTERS``) are exempt from the second rule outright, because
  turning a file into objects is the whole of what they are for. The first rule still binds
  them: the same wheel installs them, so an undeclared import there breaks the same fresh
  install, and it is why they are walked here at all.

Both lists are literal module names rather than patterns, so growing either is a deliberate
act that shows up in a diff.

## Why an import test rather than a packaging test

Building a wheel in CI would prove the same thing and needs a network, a build backend and a
minute. This needs neither and fails in the pull request that breaks it, naming the file and
the line.
"""

from __future__ import annotations

import ast
import json
import re
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parent.parent
SRC = REPO / "src"
TESTS = REPO / "tests"

#: The package's own top-level names. Importing a sibling is fine; importing a consumer is
#: not, and neither is anything undeclared -- see ``_allowed_roots``.
OWN = frozenset({"echoworks", "echoworks_io"})

#: How a file becomes data. Banned in the core; ``echoworks_io`` is where they belong.
FILE_FORMATS = frozenset({"csv", "pandas", "openpyxl", "yaml", "pyarrow", "Bio"})

#: Allowed only where a document is drawn.
PLOTTING = frozenset({"matplotlib", "numpy"})

#: **L1 — the emit layer.** May draw and may SERIALISE, because writing the picklist and the
#: lock is what these modules are for. Still may not READ: an output format is fixed by the
#: instrument and the bench, an input format by whoever emailed you a spreadsheet, and only
#: the second is where churn lives.
#:
#: Keep it short. A module that has to be added here is a module that has stopped being part
#: of the core, and moving it under ``render/`` is the honest way to say so.
WRITES = frozenset({"echoworks.build", "echoworks.render"})

#: **L3 — the driver.** Parses argv, resolves paths, calls the layers below, prints what
#: happened. It may read, because somebody has to open the file the user named -- but it
#: computes nothing, so a format change reaching here reaches nothing else. It is listed by
#: name rather than by a pattern so that a second driver is a deliberate act: two front doors
#: is how a tool grows a path nobody tests.
DRIVERS = frozenset({"echoworks.cli"})

#: **L2 — the converters.** Outside the core entirely: a file becoming objects is the whole
#: of what they do, so the format rules below do not apply to them. They are still walked for
#: undeclared imports, because the same wheel installs them.
CONVERTERS = frozenset({"echoworks_io"})

#: Attribute and function names that read a path. A tripwire, not a proof -- a determined
#: caller can always get bytes -- but every realistic way this happens by accident is here.
READERS = frozenset({"read_text", "read_bytes", "read_csv", "read_excel", "read_parquet",
                     "safe_load", "load", "loads", "iglob"})


def _declared_dependencies(extras=("echoworks", "xlsx")) -> frozenset:
    """Every third-party root the package declares it may import, from ``pyproject.toml``.

    Read rather than restated. A dependency added to the project and not to a list here
    would fail this test for no reason; one added here and not to the project would let an
    undeclared import through, which is the failure that reaches a lab member as an
    ``ImportError`` on a fresh install.
    """
    import tomllib

    data = tomllib.loads((REPO / "pyproject.toml").read_text())
    project = data.get("project", {})
    # The core declares none of these; the optional extras are what `echoworks` needs to
    # draw and to serialise. Both are read, because an extra is still declared.
    raw = list(project.get("dependencies", []))
    for extra in extras:
        raw += list(project.get("optional-dependencies", {}).get(extra, []))

    roots = set()
    for spec in raw:
        name = re.split(r"[<>=!~;\[ ]", str(spec).strip(), maxsplit=1)[0]
        if name:
            roots.add(name.replace("-", "_").lower())
    # A few distributions import under a different name than they install under. Spelled out
    # rather than guessed, because a wrong guess here silently widens the allowlist.
    aliases = {"pyyaml": "yaml", "biopython": "Bio", "pillow": "PIL"}
    return frozenset({aliases.get(r, r) for r in roots} | set(roots))


def _allowed_roots() -> frozenset:
    """Standard library + declared dependencies + the package itself."""
    return frozenset(sys.stdlib_module_names) | _declared_dependencies() | OWN


def _allowed_in_tests() -> frozenset:
    """The same, plus whatever ``dev`` declares -- the suite may import ``pytest``.

    Kept separate rather than folded into the allowlist above, because a package module that
    imports ``pytest`` is an ``ImportError`` on any install that did not ask for the extra.
    """
    return _allowed_roots() | _declared_dependencies(("dev",))


def _walk(directory, base):
    """``(dotted name, path, parsed tree)`` for every module under ``directory``."""
    for path in sorted(directory.rglob("*.py")):
        if "__pycache__" in path.parts:
            continue
        rel = path.relative_to(base).with_suffix("")
        dotted = ".".join(rel.parts).removesuffix(".__init__")
        yield dotted, path, ast.parse(path.read_text(), filename=str(path))


def _modules():
    """Every module the wheel installs -- both top-level packages, not just the core.

    ``echoworks_io`` ships in the same wheel, so an undeclared import there reaches a lab
    member as the same ``ImportError`` on the same fresh install. What it is exempt from is
    the two core rules, and that exemption is ``CONVERTERS``, not being left unwalked.
    """
    for root in sorted(OWN):
        yield from _walk(SRC / root, SRC)


def _test_modules():
    """Every module in the suite itself."""
    return list(_walk(TESTS, REPO))


def _imported_roots(tree):
    """``{root package: lineno}`` for every import, including ones inside function bodies."""
    found = {}
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                found.setdefault(alias.name.split(".")[0], node.lineno)
        elif isinstance(node, ast.ImportFrom):
            # `level > 0` is a relative import, which is by definition inside the package.
            if node.level == 0 and node.module:
                found.setdefault(node.module.split(".")[0], node.lineno)
    return found


def _in(dotted: str, layer) -> bool:
    return any(dotted == r or dotted.startswith(r + ".") for r in layer)


def test_the_package_exists():
    """A guard on the guards: an empty glob would make every test below pass vacuously."""
    names = [d for d, _, _ in _modules()]
    assert len(names) >= 4, f"expected the package to hold modules, found {names}"


@pytest.mark.parametrize("dotted,path,tree", list(_modules()),
                         ids=[d for d, _, _ in _modules()])
def test_every_import_is_declared(dotted, path, tree):
    """Nothing is imported that the package has not said it depends on.

    **An allowlist, not a denylist**, so this catches a consumer reaching back into the
    package's imports *and* an undeclared third-party dependency *and* anything else nobody
    thought of -- all with the same message, and without naming anything that is not this
    package's business.

    The failure it prevents is one a lab member hits and nobody here ever would: a fresh
    install, on a machine with none of this repo's environment, raising ``ImportError`` from
    inside a function nobody executed in testing.
    """
    allowed = _allowed_roots()
    undeclared = sorted(set(_imported_roots(tree)) - allowed)
    assert not undeclared, (
        f"{path.relative_to(REPO)} imports {undeclared}, which the package does not declare "
        f"as a dependency.\n"
        f"Either add it to `pyproject.toml` (and accept that every install now pays for it), "
        f"or do not import it. If it belongs to a CALLER rather than to this package, pass "
        f"the result in as an argument -- that is what keeps the package installable on its "
        f"own, which is the one thing it exists to be.")


@pytest.mark.parametrize("dotted,path,tree", _test_modules(),
                         ids=[d for d, _, _ in _test_modules()])
def test_the_suite_imports_no_consumer(dotted, path, tree):
    """The same allowlist, applied to the tests -- plus whatever ``dev`` declares.

    This is the half no walk of ``src`` can do. A test importing a package that CONSUMES this
    one leaves no trace in the package itself, and on a development machine where the consumer
    is installed it does not fail either -- it succeeds, which is the whole problem. So it is
    asserted rather than left to the interpreter, and by the same allowlist as above, which
    means this names no consumer and needs no edit when one appears or goes away.
    """
    undeclared = sorted(set(_imported_roots(tree)) - _allowed_in_tests())
    assert not undeclared, (
        f"{path.relative_to(REPO)} imports {undeclared}, which is neither this package nor "
        f"anything `pyproject.toml` declares.\n"
        f"If it is a package that CONSUMES this one, the test is an integration test and it "
        f"belongs in that consumer's repository: this suite has to pass where the consumer "
        f"does not exist, which is the machine a lab member has. If it is a third-party "
        f"package the suite genuinely needs, declare it in the `dev` extra.")


@pytest.mark.parametrize("dotted,path,tree", list(_modules()),
                         ids=[d for d, _, _ in _modules()])
def test_the_core_knows_no_file_formats(dotted, path, tree):
    """``csv``, ``pandas``, ``yaml``, ``openpyxl`` -- the core takes objects, not files."""
    roots = _imported_roots(tree)
    if _in(dotted, CONVERTERS):
        pytest.skip("a converter turns a file into objects; formats are what it is for")
    if _in(dotted, DRIVERS):
        pytest.skip("a driver resolves paths and calls the layers below; it computes nothing")
    # The emit layer may serialise -- `csv` for the picklist, `yaml` for the lock -- because
    # producing those IS its job. It still may not read; that is asserted below.
    writes = _in(dotted, WRITES)
    banned = (FILE_FORMATS - ({"csv", "yaml"} if writes else set())) | (
        set() if writes else PLOTTING)
    hit = sorted(banned & set(roots))
    assert not hit, (
        f"{path.relative_to(REPO)}:{min(roots[h] for h in hit)} imports {hit}.\n"
        f"The core takes objects and Mappings; turning a file into those is "
        f"`echoworks_io`'s job, and it is outside the core so that a vendor renaming a "
        f"column cannot reach the arithmetic. If this module draws or writes a document, it "
        f"belongs under `echoworks/render/` and in this test's WRITES allowlist.")


@pytest.mark.parametrize("dotted,path,tree", list(_modules()),
                         ids=[d for d, _, _ in _modules()])
def test_the_core_opens_no_input_path(dotted, path, tree):
    """No ``open()`` for reading, no ``.read_text()``, no ``safe_load``.

    Writing is not checked, and that is the deliberate asymmetry: ``build`` writes the
    picklist and the bench documents, because producing them is what the package is for.
    """
    if _in(dotted, CONVERTERS):
        pytest.skip("a converter is handed a path on purpose; reading it is its whole job")
    if _in(dotted, DRIVERS):
        pytest.skip("a driver opens the file the user named; that is what a driver is for")

    problems = []
    for node in ast.walk(tree):
        if not isinstance(node, ast.Call):
            continue
        name = (node.func.attr if isinstance(node.func, ast.Attribute)
                else node.func.id if isinstance(node.func, ast.Name) else None)
        if name in READERS:
            problems.append(f"line {node.lineno}: {name}(...)")
        elif name == "open":
            # **The mode is in a different place depending on which `open` this is.**
            # `open(path, "w")` is the builtin and the mode is the SECOND argument;
            # `path.open("w")` is `Path.open` and it is the FIRST. Reading position 1 for
            # both reported every `Path.open("w")` in the package as a read -- which is how
            # this check first fired on `build._write_csv`, a function that only writes.
            method = isinstance(node.func, ast.Attribute)
            mode = next((k.value for k in node.keywords if k.arg == "mode"), None)
            if mode is None:
                index = 0 if method else 1
                mode = node.args[index] if len(node.args) > index else None
            literal = mode.value if isinstance(mode, ast.Constant) else "r"
            if "r" in str(literal):
                problems.append(f"line {node.lineno}: open(..., {literal!r})")

    assert not problems, (
        f"{path.relative_to(REPO)} reads a path:\n  " + "\n  ".join(problems) +
        "\nThe core is handed data, never a filename. Read it in `echoworks_io` or in the "
        "caller's adaptor and pass the result in.")


def test_importing_the_package_does_not_pull_the_repo():
    """The static rules above, confirmed dynamically -- including transitively.

    A module could satisfy every check here and still drag the repo in through something it
    imports, so this actually imports the package in a fresh interpreter and asks what came
    with it. It is the only test in this file that would notice a *new* module added to
    ``echoworks/__init__``'s own import list.
    """
    # Compares against the SAME allowlist, computed in the parent and passed in -- so this
    # test names no package either, and grows automatically when a dependency is declared.
    allowed = sorted(_allowed_roots())
    code = ("import sys, json;"
            "before = set(sys.modules);"
            "import echoworks;"
            "allowed = set(json.loads(%r));"
            "leaked = sorted({m.split('.')[0] for m in set(sys.modules) - before} - allowed);"
            "print(';'.join(leaked))" % json.dumps(allowed))
    result = subprocess.run([sys.executable, "-c", code], cwd=REPO / "src",
                            capture_output=True, text=True)
    assert result.returncode == 0, (
        f"`import echoworks` failed on its own:\n{result.stderr[-2000:]}")
    leaked = [m for m in result.stdout.strip().split(";") if m]
    assert not leaked, (
        f"importing echoworks pulled in {leaked}, which it does not declare. Something it "
        f"imports transitively reaches outside its own dependencies, so the package cannot "
        f"be installed on its own.")

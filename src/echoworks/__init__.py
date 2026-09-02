"""Golden Gate on an acoustic dispenser: what to pipette, how much, and into which well.

This package answers one question -- *given DNA in known wells and a list of which pieces
go into which reaction, what does the ECHO move?* -- and it answers it for anybody with a
plate and a spreadsheet, not only for the campaign machinery it grew out of.

## The one rule

**Imports point down, and the core opens no input path.**

    L0  core     job policy plate dose mix picklist verify enzymes overhangs
                 -> objects and Mappings in, objects out. stdlib only.
    L1  emit     build, render/*
                 -> a Job in, a folder of documents out. Writes; never reads.
    L2  convert  echoworks_io (files -> Job)  |  order.echo_adaptor (a bought order -> Job)
                 -> two peers. Neither imports the other; the core imports neither.
    L3  drivers  echoworks.cli  |  scripts/worksheet.py

Everything worth having follows from that. The dosing is unit-testable with no plate, no
spreadsheet and no cluster, because nothing in L0 can reach a file. A vendor changing a
column name cannot reach the arithmetic, because the arithmetic has never heard of columns.
And a lab member's install and a campaign round run **the same** ``picklist_parts``, so the
two cannot drift into producing different plates from the same DNA.

``tests/test_echoworks_firewall.py`` enforces the rule rather than trusting it: no module
here may import ``csv``, ``pandas``, ``openpyxl``, ``yaml``, ``matplotlib`` or
``protease_redesign``, and none may open a path for reading.

## Why the output side is deliberately asymmetric

``build`` writes. That is not a leak in the rule above: producing the picklist and the bench
documents is what this package is *for*, and their shape is fixed by the instrument and by
what a person needs at the bench. Input formats are fixed by whoever emailed you a
spreadsheet. Reading is where churn lives, so reading is what is kept outside.

## What this package will not do

**It does not design DNA.** It does not choose junctions, pick overhangs, recode an ORF or
know what a protein is. It is handed sequences and told where they sit. The campaign layer
that invents them lives in ``protease_redesign.order`` and depends on this package; nothing
here depends on it, and nothing here ever will.

**It does not guess.** A missing concentration, an unquantified backbone, a column that is
nearly right -- all stop the run. The class of defect this exists to prevent produces a
well-formed picklist full of ordinary-looking numbers, so silence is the one failure mode
that must never be available.
"""

from __future__ import annotations



from . import echo, enzymes, job, overhangs, plates  # noqa: F401


def _version() -> str:
    """The installed version, from the distribution metadata rather than a second literal.

    A hand-written ``__version__`` beside a ``version =`` in ``pyproject.toml`` is two
    statements of one fact, and the one that ends up in a run lock is whichever the code
    reads. Falls back only when the package is being run from a source tree that was never
    installed, and says so rather than inventing a number.
    """
    from importlib.metadata import PackageNotFoundError, version

    try:
        return version("echoworks")
    except PackageNotFoundError:  # pragma: no cover - only in an uninstalled source tree
        return "0+unknown"


__version__ = _version()

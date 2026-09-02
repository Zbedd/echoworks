"""Two verbs, and never a third.

    echoworks init --from my_idt_order.xlsx      # writes the three files, one to edit
    echoworks build                              # writes the folder

**The friction in a tool like this is never the arithmetic — it is producing the input.** A
lab member has a vendor spreadsheet and no idea what shape anything wants it in. So the
first verb is a converter rather than a template generator: point it at whatever the vendor
sent and it writes the canonical files already filled in, leaving exactly one column to
fill: which fragments go in which reaction.

Two verbs is a decision, not an accident. Every new capability is a flag on ``build`` or a
column in a file, never a new command — a tool with eight subcommands has an eighth of its
users on seven of them, and the other seven are where the untested paths are.

A refusal exits 1 and prints ``refused: <why>``. A traceback is a bug, not a bad input, and
the ``except`` here stays narrow deliberately so the two never look alike.
"""

from __future__ import annotations

import argparse
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import List, Optional


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="echoworks",
        description="Golden Gate on an acoustic dispenser: what to pipette, how much, "
                    "and into which well.")
    subs = parser.add_subparsers(dest="verb", required=True)

    start = subs.add_parser(
        "init", help="turn a vendor sheet into the three files this needs")
    start.add_argument("--from", dest="source", type=Path, action="append", required=True,
                       metavar="SHEET",
                       help="the sheet the vendor sent -- an order form or a delivered "
                            "platemap, csv or xlsx. Repeat it for a shipment on several "
                            "plates.")
    start.add_argument("--config", type=Path, default=None,
                       help="an existing echo.yaml to copy. Without one the shipped example "
                            "is used, and you must fill in your backbones before it will "
                            "dose anything.")
    start.add_argument("--out", type=Path, default=Path("."),
                       help="where to write the three files (default: here)")

    make = subs.add_parser("build", help="write the picklist and the bench documents")
    make.add_argument("--sheet", type=Path, action="append", dest="sheets",
                      default=None, metavar="SHEET",
                      help="source_sheet.csv (default: ./source_sheet.csv). Repeat for a "
                           "shipment on several plates -- a source well is a (plate, well) "
                           "pair, so several is not a special case.")
    make.add_argument("--recipe", type=Path, default=None,
                      help="recipe.csv (default: ./recipe.csv)")
    make.add_argument("--config", type=Path, default=None,
                      help="echo.yaml (default: ./echo.yaml)")
    make.add_argument("--out", type=Path, default=None,
                      help="output folder (default: ./echo_<UTC stamp>)")
    make.add_argument("--destination-plate", default="destination",
                      help="what the reaction plate is called on the deck. The instrument "
                           "matches this string, so it must be what is written on the plate.")
    make.add_argument("--undelivered", type=Path, default=None,
                      help="a list of tubes that never arrived -- one name per line, or a "
                           "spreadsheet with a name column; `#` starts a comment. Every "
                           "reaction drawing on one is dropped WHOLE and reported, because "
                           "a reaction dosed one fragment short still cycles and still "
                           "gives colonies. Never inferred from a tube being absent from "
                           "the sheet: a truncated paste and a synthesis failure look "
                           "identical from here, and only a person can say which it was.")
    make.add_argument("--check-assembly", action="store_true",
                      help="digest the fragments and check they form one circle. Needs "
                           "sequences on the source sheet; off by default, and the run's "
                           "lock records which it was.")
    make.add_argument("--dry-run", action="store_true",
                      help="run every check and write nothing. A dry run that skipped a "
                           "check would be worse than none: a green report for a plate that "
                           "will not write.")
    return parser


def _init(args) -> int:
    """Write the three files, with everything that can be filled in already filled in."""
    from echoworks_io import read as read_mod

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    tubes = read_mod.read_sheet(args.source)

    import csv

    sheet = out / "source_sheet.csv"
    with sheet.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["name", "plate", "well", "bp", "sequence", "ng_per_ul"])
        for tube in sorted(tubes, key=lambda t: (t.plate, t.well)):
            writer.writerow([tube.name, tube.plate, tube.well, tube.bp, tube.sequence or "",
                             "" if tube.ng_per_ul is None else f"{tube.ng_per_ul:g}"])

    # ONE ROW PER TUBE, pre-filled, with the grouping left blank. That is the whole design:
    # a person merges rows for a multi-fragment reaction rather than typing names, and the
    # names are already spelled the way the sheet spells them -- which is the mistake this
    # would otherwise be full of.
    recipe = out / "recipe.csv"
    with recipe.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["reaction", "backbone", "f1", "f2", "f3", "f4"])
        for index, tube in enumerate(sorted(tubes, key=lambda t: (t.plate, t.well))):
            writer.writerow([_well_for(index), "", tube.name, "", "", ""])

    config = out / "echo.yaml"
    if args.config is not None:
        config.write_text(Path(args.config).read_text())
    else:
        config.write_text((Path(__file__).parent / "echo.example.yaml").read_text())

    print(f"wrote {sheet}\n      {recipe}\n      {config}\n")
    print(f"{len(tubes)} tube(s) read. Two things to do before `echoworks build`:\n"
          f"  1. recipe.csv  — put each reaction's fragments on ONE row (f1, f2, ...) and\n"
          f"                   name its backbone. One row per reaction, not per tube.\n"
          f"  2. echo.yaml   — fill in `backbones:` with each backbone's enzyme, length\n"
          f"                   and miniprep concentration. Nothing doses without them.")
    return 0


def _well_for(index: int) -> str:
    """Row-major on a 96-well plate: A1..A12, B1... Only a starting suggestion; the reaction
    column is whatever the person writes."""
    return f"{chr(ord('A') + index // 12)}{index % 12 + 1}"


def _build(args) -> int:
    from echoworks import build as build_mod
    from echoworks_io import read as read_mod

    sheets = args.sheets or [Path("source_sheet.csv")]
    recipe = args.recipe or Path("recipe.csv")
    config = args.config or Path("echo.yaml")
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    out = Path(args.out) if args.out else Path(f"echo_{stamp}")

    job, casualties = read_mod.read(sheets, recipe, config,
                                    destination_plate=args.destination_plate,
                                    undelivered=args.undelivered)
    # Said out loud on the way past, not only written into a document nobody opens: a plate
    # short of six reactions looks exactly like a plate somebody chose to build small.
    lost = _undelivered_lines(casualties)
    for line in lost:
        print(line)

    if args.dry_run:
        # Every check the write path runs, in the same order, into a folder that is removed.
        import tempfile

        with tempfile.TemporaryDirectory() as tmp:
            written = build_mod.build(job, Path(tmp) / "probe", stamp,
                                      check_fidelity=args.check_assembly,
                                      wells_prologue=lost)
        print(f"OK — every check passed. {len(written)} file(s) would be written to {out}")
        return 0

    written = build_mod.build(job, out, stamp, check_fidelity=args.check_assembly,
                              wells_prologue=lost)
    print(f"wrote {out}")
    for path in written:
        print(f"  {path.name}")
    return 0


def _undelivered_lines(casualties) -> List[str]:
    """What to say about the reactions that are not on this plate, in markdown.

    Rendered here rather than in the package because it is a *report about an input*, and
    the package is handed a plate that already is what it is. `build` takes these verbatim
    as the wells report's prologue.
    """
    if not casualties:
        return []
    lines = [f"**{len(casualties)} reaction(s) are not on this plate**, because a tube they "
             f"need did not arrive. A reaction is dropped whole rather than dosed short: a "
             f"partly filled Golden Gate still cycles and still gives colonies.", "",
             "| reaction | missing tube(s) |", "|---|---|"]
    for label in sorted(casualties):
        lines.append(f"| {label} | {', '.join(casualties[label])} |")
    return lines


def main(argv: Optional[List[str]] = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        return _init(args) if args.verb == "init" else _build(args)
    except (ValueError, KeyError, FileNotFoundError) as exc:
        # NARROW ON PURPOSE. Everything this package raises for a bad plate is a
        # `ValueError` subclass -- `JobError`, `BuildError`, `ReadError`, `FidelityError` --
        # so a refusal reads as a refusal and anything else keeps its traceback, because
        # anything else is a bug.
        print(f"refused: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())

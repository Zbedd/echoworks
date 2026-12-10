"""A ``Job`` back out as the three files it was read from.

Two jobs, and they are the same job:

**The round-trip invariant.** ``read(*write(job))`` must give back a job with the same
``dosing_key``. A campaign's own adaptor produces a ``Job`` from a bought order's parquet;
writing that job out through here and reading it back proves the three-file contract can
carry everything the plate needed. Every campaign round that runs is then a round that
tested the lab's path, which is the only thing that stops it rotting while nobody uses it.
The first time it fails it names exactly which field the contract cannot express -- and that
is the deliverable, not the failure.

**Saying what a run actually read.** A run folder that carries the sheet, the recipe and the
config it was built from can be re-run by somebody who has neither the original mail nor the
person who sent it.

## Why the sheet comes back canonical rather than verbatim

The vendor's spelling is not preserved. What is written is the canonical vocabulary --
``name, plate, well, bp, sequence, ng_per_ul`` -- because the point is to record *what was
understood*, not what was pasted. A file that reproduced the original header would prove
nothing about how it was read, which is the only thing that can go wrong here.
"""

from __future__ import annotations

import csv
from pathlib import Path
from typing import List, Tuple

from echoworks.job import Job


def write(job: Job, out_dir: Path) -> Tuple[Path, Path, Path]:
    """Write ``source_sheet.csv``, ``recipe.csv`` and ``echo.yaml``. Returns the three paths.

    Ordered as ``read`` takes them, so ``read(*write(job, tmp))`` is the whole invariant.
    """
    import yaml

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    sheet = out_dir / "source_sheet.csv"
    with sheet.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["name", "plate", "well", "bp", "sequence", "ng_per_ul"])
        # Sorted by address rather than by input order: two runs of one plate must produce
        # the same file, and a dict's insertion order is not a property of the plate.
        for tube in sorted(job.tubes, key=lambda t: (t.plate, t.well)):
            # `repr`, NOT `:g`. A concentration derived from a vendor yield divided by a
            # resuspension volume is an arbitrary float -- 7.077500000000001 -- and `:g`
            # rounds it to six significant figures, so the value that comes back doses a
            # fraction of a droplet differently. Found by the round-trip invariant on a real
            # order; the picklist was unchanged, which is exactly why it needed a check.
            writer.writerow([tube.name, tube.plate, tube.well, tube.bp,
                             tube.sequence or "",
                             "" if tube.ng_per_ul is None else repr(float(tube.ng_per_ul))])

    # WIDE, because that is the form a person edits, and this file is the one they will pick
    # up and change. The column count is the widest reaction on the plate.
    width = max((len(r.fragments) for r in job.reactions), default=1)
    # `label` is written only when some reaction is called something other than its well.
    # A lab member's recipe has no such column and must not grow one it does not need; a
    # campaign's reactions are named after constructs and would otherwise come back called
    # `A1`.
    named = any(r.label != r.destination for r in job.reactions)
    recipe = out_dir / "recipe.csv"
    with recipe.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["reaction"] + (["label"] if named else [])
                        + ["backbone"] + [f"f{i + 1}" for i in range(width)])
        for reaction in job.reactions:
            pieces = list(reaction.fragments) + [""] * (width - len(reaction.fragments))
            writer.writerow([reaction.destination] + ([reaction.label] if named else [])
                            + [reaction.backbone] + pieces)

    config = out_dir / "echo.yaml"
    params = job.policy.to_params()
    if job.pass_order:
        # The source sheet cannot express mounting order, which decides where the mix is.
        params["job"] = {"pass_order": list(job.pass_order)}
    config.write_text(yaml.safe_dump(params, sort_keys=True))
    return sheet, recipe, config


def round_trips(job: Job, scratch: Path) -> List[str]:
    """Write the job out, read it back, and report every field that did not survive.

    **Returns the differences rather than raising**, so a caller can decide whether an
    unrepresentable field is a bug in the contract or a deliberate omission. ``notes`` is
    the one thing excluded by design: it carries a manual step the package never interprets,
    it moves no volume, and no three-column CSV could hold it.

    The comparison is on ``dosing_key``, which is canonical and order-independent, so a
    mapping that came back in a different order or an int that came back as a float is not
    reported -- a meaningless failure in an invariant is how the invariant gets switched off.
    """
    from .read import read as read_job

    sheet, recipe, config = write(job, scratch)
    # No `undelivered=` here, and that is the point: the job handed in has ALREADY had its
    # casualties removed, so what is written out is the plate as it will be built. Passing a
    # list again would drop reactions twice.
    reread, _ = read_job([sheet], recipe, config,
                         destination_plate=job.destination_plate,
                         occupied=job.occupied,
                         overwrite_reagent_wells=job.overwrite_reagent_wells,
                         pass_order=job.pass_order)
    if reread.dosing_key() == job.dosing_key():
        return []

    problems: List[str] = []
    for name, before, after in zip(("tubes", "reactions", "backbones", "policy",
                                    "destination_plate", "occupied", "overwrite",
                                    "pass_order"),
                                   job.dosing_key(), reread.dosing_key()):
        if before != after:
            problems.append(f"{name} did not survive the round trip: {before!r} -> {after!r}")
    return problems or ["the jobs differ but no field could be named -- this is a bug in "
                        "`Job.dosing_key`, which must cover everything it compares"]

"""A ``Job`` in, a folder of bench documents out. The package's one emit path.

Order of operations, and it is not arbitrary: **the lock is written before any work**, from
the objects this run actually used, so a folder that exists says what produced it. Then
every check. Then the artifacts — because a half-written folder reads exactly like a
finished one, and the failure this whole package guards against is the one that looks
ordinary.

## What it writes

    echo.csv            the single-pass picklist, or one echo_pass*.csv per source pass
    wells.md            what the bench reads standing at the plate
    instructions.md     the reaction, the mix to make, the incubation
    *_plate_map.png     the source plate and the destination plate
    summary.pdf         one page: both maps and the recipe
    run.lock.yaml       every constant, resolved from the objects, not from the file

## What it does not do

**It does not read anything.** Not the config, not the sheet, not a previous run. It is
handed a ``Job`` and everything it needs is on it — see ``echoworks.job``. The one exception
is the temp directory the round-trip check writes into, and the caller supplies that.

**It does not decide destination wells.** They are on the ``Job``, because choosing them is
a policy question: keep the wells an order proposed, so a plate comes back with holes where
a construct was dropped, or repack so the plate is dense. Both are right for somebody and
neither is the package's call.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence

from . import echo as echo_mod
from . import plates
from .job import Job


class BuildError(ValueError):
    """A plate that cannot be emitted. Never a bug — always a fact about this plate."""


def build(job: Job, out_dir: Path, stamp: str, *,
          check_fidelity: bool = False,
          backbone_ends: Optional[Dict[str, Any]] = None,
          extra_instructions: Sequence[str] = (),
          wells_prologue: Sequence[str] = ()) -> List[Path]:
    """Emit one plate's documents. Returns what it wrote.

    ``extra_instructions`` and ``wells_prologue`` are appended verbatim to the two markdown
    documents and never interpreted. They exist for the one class of thing this package
    cannot know about: a manual step that is not on the instrument (a hand digest whose one
    instruction, done to the wrong tube, destroys DNA that was paid for), or a note about
    which tubes did not arrive. A campaign passes them; a lab member passes nothing.
    """
    out_dir = Path(out_dir)
    from .render import instructions as instructions_mod
    from .render import pages

    # -- everything that can refuse, before anything is written ------------------------
    try:
        inserts, mix, plan = plates.picklist_parts(
            job.placements(), job.destinations(), job.vector_by_label(), job.policy,
            job.enzyme_by_vector(), destination_plate=job.destination_plate,
            source_names=job.source_names(), concentrations=job.concentrations(),
            occupied=job.all_occupied(),
            overwrite_reagent_wells=job.overwrite_reagent_wells,
            pass_order=job.pass_order)
    except (ValueError, KeyError) as exc:
        raise BuildError(f"{type(exc).__name__}: {exc}" if isinstance(exc, KeyError)
                         else str(exc)) from exc
    rows = inserts + mix
    steps = plates.passes(rows, plan, job.pass_order) if job.pass_order else []

    if check_fidelity:
        from . import fidelity as fidelity_mod

        problems = fidelity_mod.check_job(
            job, fidelity_mod.enzymes_from_config(job.policy.enzymes),
            backbone_ends=backbone_ends)
        if problems:
            raise BuildError(
                "the plate's DNA does not assemble as the recipe says it should:\n  "
                + "\n  ".join(problems[:20]))

    # A plate-wide pad target is only valid for a single-volume plan. The
    # resolved plan owns each draw when overflow handling is enabled.
    mix_nl = None
    if not plan.reaction_ul_by_label:
        mix_nl = job.policy.mm_nl(
            plates.pad_target_for(job.placements(), job.policy,
                                  source_names=job.source_names(),
                                  concentrations=job.concentrations()))
    recipes = echo_mod.recipe_rows(job.policy, plan, mix_nl,
                                   {c: b.bp for c, b in job.backbones.items()})

    # -- write, lock first ---------------------------------------------------------------
    out_dir.mkdir(parents=True, exist_ok=True)
    written: List[Path] = []

    import yaml

    volumes = echo_mod.volume_records(plan, job.destinations(), job.destination_plate)
    lock = {
        "stamp": stamp,
        "echoworks": _version(),
        "echo": job.policy.to_params(),
        "destination_plate": job.destination_plate,
        "pass_order": list(job.pass_order),
        "destinations": job.destinations(),
        # Whether the check RAN, not only what it found: a lock silent about it cannot be
        # told from one written before the check existed.
        "fidelity_checked": bool(check_fidelity),
        # Empty means every tube was dosed off the config's assumed stock, which is a state
        # somebody chose and not a hole.
        "concentrations_ng_ul": {str(w): round(c, 3)
                                 for w, c in sorted(job.concentrations().items())},
        "reagent_wells": [{"well": str(w.at), "holds": "water" if w.is_water else w.vector,
                           "load_ul": w.load_ul if volumes else round(w.load_ul, 2)}
                          for w in plan.wells],
        "notes": dict(job.notes),
    }
    if volumes:
        lock["reaction_volumes"] = volumes
        lock["transfer_sha256"] = plates.transfer_digest(rows)
    (out_dir / "run.lock.yaml").write_text(yaml.safe_dump(lock, sort_keys=True))
    written.append(out_dir / "run.lock.yaml")

    if len(steps) > 1:
        # A file is one mounted source plate. A combined file beside these would expose
        # a second way to run the same transfers and make partial execution ambiguous.
        for index, step in enumerate(steps, 1):
            picklist = out_dir / f"echo_pass{index}_{_slug(step.plate)}.csv"
            selected = [r for r in rows if r[plates.SOURCE_PLATE] == step.plate]
            _write_csv(picklist, plates.PICKLIST_COLUMNS, selected)
            written.append(picklist)
    else:
        picklist = out_dir / "echo.csv"
        _write_csv(picklist, plates.PICKLIST_COLUMNS, rows)
        written.append(picklist)

    (out_dir / "wells.md").write_text(_wells_report(job, plan, wells_prologue))
    written.append(out_dir / "wells.md")

    text = instructions_mod.render(
        job.policy, job.fragment_counts(), "plate", plan, mix_nl, recipes,
        passes=steps, extra=extra_instructions)
    (out_dir / "instructions.md").write_text(text)
    written.append(out_dir / "instructions.md")

    source_plates = {p.plate_name for p in job.placements()}
    for label in sorted(source_plates):
        on_plate = [p for p in job.placements() if p.plate_name == label]
        suffix = f"_{_slug(label)}" if len(source_plates) > 1 else ""
        written.append(pages.write_input_plate_map(
            out_dir / f"source_plate{suffix}.png", label, on_plate, plan, job.policy))
    written.append(pages.write_output_plate_map(
        out_dir / "destination_plate.png", job.destination_plate, job.destinations(),
        plan, job.policy, _Layout(job)))
    return written


def _write_csv(path: Path, columns: Sequence[str], rows: Sequence[Dict[str, Any]]) -> None:
    """The picklist. ``csv`` rather than pandas: this is the package's only tabular output
    and a dataframe dependency for five columns would be paid by every install."""
    import csv

    with Path(path).open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(columns))
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def _wells_report(job: Job, plan, prologue: Sequence[str]) -> str:
    """What the bench reads standing at the plate: the reagents, then every reaction.

    ``prologue`` is where a caller puts what only it knows -- which tubes did not arrive,
    how many moved from the layout that was ordered. Neither is derivable here: a ``Job``
    describes the plate as it is, and has nothing to compare it against.
    """
    lines = ["# Wells — what to load and what draws from it", ""]
    lines += list(prologue)
    if prologue:
        lines.append("")
    per_well = bool(plan.reaction_ul_by_label)
    for well in plan.wells:
        what = "water" if well.is_water else f"master mix for **{well.vector}**"
        if well.reaction_ul is not None:
            what += f" ({well.reaction_ul:g} µL reactions)"
        load = f"{well.load_ul:.2f}" if per_well else f"{well.load_ul:.1f}"
        lines.append(f"- {what} → source well {well.at}, load {load} µL "
                     f"({well.reactions} reaction(s))")
    columns = ["reaction", "destination", "source wells"]
    if per_well:
        columns += ["mix source", "mix nL", "reaction µL"]
    lines += ["", "## Reactions", "", "| " + " | ".join(columns) + " |",
              "|---" * len(columns) + "|"]
    by_name = job.tube_by_name
    for reaction in job.reactions:
        wells = ", ".join(str(by_name[f].at) for f in reaction.fragments if f in by_name)
        label = reaction.label
        cells = [label, reaction.destination, wells]
        if per_well:
            cells += [str(plan.mix_well_for[label]), f"{plan.mix_nl_by_label[label]:g}",
                      f"{plan.reaction_ul_by_label[label]:g}"]
        lines.append("| " + " | ".join(cells) + " |")
    return "\n".join(lines).rstrip() + "\n"


class _Layout:
    """The two attributes the OUTPUT PLATE MAP reads off a layout, from the ``Job``.

    A shim rather than a dependency: ``write_output_plate_map`` wants a destination plate
    name and a grid size, and a ``Job`` knows both. Introducing a ``PlateLayout`` here would
    make the emit path depend on a class whose other fields describe how an ORDER lays a
    plate out, which is a decision this side of the seam does not make.

    It used to have a twin for the instructions renderer. That one is gone: the renderer now
    asks for the histogram it actually uses.
    """

    def __init__(self, job: Job):
        self.destination_plate = job.destination_plate
        # The PLATE's geometry, off the policy's plate type -- not the reaction count. The
        # output map draws a grid, and a four-reaction run is still a 96-well plate.
        self.destination_format = plates.DESTINATION_PLATE_FORMATS.get(
            job.policy.destination_plate_type, 96)


def _slug(text: str) -> str:
    return "".join(c if c.isalnum() else "_" for c in str(text)).strip("_").lower()


def _version() -> str:
    from . import __version__

    return __version__

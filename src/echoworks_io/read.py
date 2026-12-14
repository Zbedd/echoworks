"""Whatever the vendor sent, turned into tubes and reactions.

**Columns are matched by NAME, never by position.** A sheet read positionally is a
well-formed picklist for the wrong molecules: every volume is a number, every well exists,
and the plate is wrong in a way nothing downstream can see. So a missing column is a refusal
that names what it found, and a vocabulary is *recognised* rather than guessed -- a file that
matches neither known spelling fails on the missing-column message rather than on a rename
that half worked.

Two vocabularies ship, and they are the two files a lab actually has: the order sheet you
send a vendor, and the platemap they send back. The platemap is the better of the two
wherever both exist -- it describes the plate that was really made, and it carries the
per-tube QC the pre-send sheet cannot.
"""

from __future__ import annotations

import csv
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

from echoworks.echo import EchoPolicy, SourceWell, well_name
from echoworks.job import Backbone, Job, Reaction, Tube


class ReadError(ValueError):
    """A file this cannot be built from. Every one is a plate that would be wrong."""


#: The canonical field names, and every spelling that resolves to one. Lower-cased and
#: stripped before matching, so ``Well Location`` and ``well location`` are one key.
#:
#: **Aliases rather than a positional guess**, and deliberately narrow: these are the
#: spellings of the two files a lab has, not an attempt to accept anything. A sheet using a
#: third spelling should be told which columns are missing, because that message is
#: actionable and a fuzzy match is not.
VOCABULARY: Dict[str, Tuple[str, ...]] = {
    "name": ("name", "gene name", "construct", "id"),
    "plate": ("plate", "plate id", "custom plate label", "plate name", "source plate"),
    "well": ("well", "location", "well location", "well position", "source well"),
    "sequence": ("sequence", "gene sequence", "insert sequence", "nucleotide sequence"),
    "bp": ("bp", "len", "length", "insert length", "size"),
    "yield_ng": ("yield (ng)", "yield_ng", "yield ng", "yield"),
    "ng_per_ul": ("ng_per_ul", "ng/ul", "ng/µl", "conc", "concentration",
                  "conc. [ng/ul]", "conc [ng/ul]"),
}

#: What a recipe row may call its columns.
#:
#: ``reaction`` is the destination well, and for a lab member that is the whole story -- a
#: person writing ``A1`` means the well, and making them write it twice is how the two come
#: to disagree.
#:
#: **``label`` is optional and exists because a reaction can have a name that is not its
#: address.** A campaign's reactions are called things like
#: ``substrates_PAS/S1_mTFP1_NGL_PAS60``; the well is where it happens to sit this time. That
#: distinction was found by the round-trip invariant on its first real run against a bought
#: order -- every label came back as its own well -- which is precisely the gap the invariant
#: exists to name. Omit the column and the label IS the well, which is the simple case and
#: stays simple.
RECIPE_VOCABULARY: Dict[str, Tuple[str, ...]] = {
    "reaction": ("reaction", "destination", "destination well", "dest", "well"),
    "backbone": ("backbone", "vector", "plasmid"),
    "label": ("label", "construct", "name", "design"),
}


def resolve_columns(header: Sequence[str],
                    vocabulary: Optional[Mapping[str, Sequence[str]]] = None) -> Dict[str, str]:
    """``{canonical field: the column that carries it}``, by name and never by position.

    **Public because it is the one place a vendor's spelling becomes a meaning.** A campaign
    with its own frame-shaped reader still resolves its columns through this, so there is one
    spelling table and one matching rule -- two would drift, and the drift would be silent:
    each reader would be internally consistent and they would disagree only about somebody
    else's file.

    Defaults to ``VOCABULARY``; pass a narrower mapping to resolve a subset.
    """
    vocabulary = VOCABULARY if vocabulary is None else vocabulary
    seen = {str(h).strip().lower(): str(h) for h in header if str(h).strip()}
    found: Dict[str, str] = {}
    for field, spellings in vocabulary.items():
        for spelling in spellings:
            if spelling in seen:
                found[field] = seen[spelling]
                break
    return found


def concentration(yield_ng: float, resuspension_ul: float) -> float:
    """ng/uL from what the vendor weighed and what the bench resuspends into.

    **A yield is not a concentration**, and the missing term is the volume. Treating one as
    the other doses the whole plate by whatever somebody happened to resuspend into, and
    every transfer volume comes out an ordinary number.
    """
    if resuspension_ul <= 0:
        raise ReadError(
            f"a tube resuspended into {resuspension_ul} uL has no concentration. "
            f"`dosing.resuspension_ul` is the volume, and it is what turns the vendor's "
            f"yield into ng/uL.")
    return float(yield_ng) / float(resuspension_ul)


def refuse_half_measured(measured: Sequence[str], unmeasured: Sequence[str], *,
                         nothing_measured: str = "") -> None:
    """One plate cannot be half measured. Raises, or returns.

    **NONE and SOME are different facts and want different sentences.** A sheet with no QC at
    all is an ordinary pre-send order form, and a reader told "one plate cannot be half
    measured" goes looking for the half that was measured -- there isn't one. A sheet with
    *some* is the dangerous case: the rest would be dosed off an assumption while their
    neighbours were dosed off a number, and nothing in the picklist would say which was which.

    ``nothing_measured`` lets a caller supply the first sentence, because what to do about it
    differs -- a campaign has an ``--assume-stock`` switch to point at and a lab member has a
    column to fill in.
    """
    if not unmeasured:
        return
    if not measured:
        raise ReadError(nothing_measured or (
            "no tube on this sheet carries a concentration, so nothing says what any of "
            "them are at. Add a `ng_per_ul` column, or a `yield (ng)` column and let "
            "`dosing.resuspension_ul` turn it into one."))
    raise ReadError(
        f"{len(unmeasured)} tube(s) carry no concentration, e.g. {sorted(unmeasured)[:4]}, "
        f"and {len(measured)} do. They would be dosed off an assumption while the rest were "
        f"dosed off a measurement, and nothing in the picklist would say which was which. "
        f"One plate cannot be half measured.")


def _rows(path: Path) -> Tuple[List[str], List[Dict[str, Any]]]:
    """A csv or xlsx as a header and a list of dicts.

    ``openpyxl`` is imported only for a spreadsheet, so a csv-only install needs neither it
    nor pandas. Reading a whole plate is a few hundred rows; nothing here needs a dataframe.
    """
    path = Path(path)
    if not path.exists():
        raise ReadError(f"{path} does not exist")
    if path.suffix.lower() in (".xlsx", ".xlsm"):
        try:
            import openpyxl
        except ImportError:  # pragma: no cover - depends on the install
            raise ReadError(
                f"{path.name} is a spreadsheet and `openpyxl` is not installed. Either "
                f"`pip install echoworks[xlsx]`, or save the sheet as CSV -- the columns "
                f"are the same either way.") from None
        sheet = openpyxl.load_workbook(path, data_only=True).active
        grid = [[c for c in row] for row in sheet.iter_rows(values_only=True)]
        header = [str(c) if c is not None else "" for c in (grid[0] if grid else [])]
        body = [dict(zip(header, row)) for row in grid[1:]]
        return header, body
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        return list(reader.fieldnames or []), list(reader)


def read_sheet(paths: Sequence[Path]) -> List[Tube]:
    """Every tube on every plate of a shipment.

    **Several sheets is not a special case.** A source well is a ``(plate, well)`` pair
    everywhere, so two delivered plates are two sets of addresses; the reagent rows are laid
    out on each and one picklist names them all. The only thing refused downstream is a
    reaction whose fragments straddle plates, which is physical -- an ECHO fills a
    destination well in one pass.

    **One of ``bp`` or ``sequence`` is required**, because the dose is molar: a volume comes
    from a length and a concentration, and a sheet carrying neither cannot be dosed at all.
    Every vendor format carries one, so requiring it costs nothing and guessing would cost a
    plate.

    A concentration is optional and a *partially* measured sheet is refused: dosing half the
    plate from a measurement and half from an assumption is one plate described two ways.
    """
    tubes: List[Tube] = []
    measured, unmeasured = [], []
    for path in paths:
        header, rows = _rows(Path(path))
        found = resolve_columns(header, VOCABULARY)
        missing = [f for f in ("name", "plate", "well") if f not in found]
        if missing or ("bp" not in found and "sequence" not in found):
            if "bp" not in found and "sequence" not in found:
                missing.append("bp or sequence")
            raise ReadError(
                f"{Path(path).name} is missing column(s) {missing}. It carries {header}.\n"
                f"Columns are matched by NAME, never by position -- a sheet read "
                f"positionally is a well-formed picklist for the wrong molecules. Accepted "
                f"spellings: "
                + "; ".join(f"{k} = {'/'.join(v)}" for k, v in VOCABULARY.items()))

        for index, row in enumerate(rows, start=2):
            name = str(row.get(found["name"], "") or "").strip()
            if not name:
                continue                        # a blank trailing row, not a tube
            sequence = (str(row.get(found["sequence"], "") or "").strip().upper()
                        if "sequence" in found else "")
            bp = int(float(row[found["bp"]])) if ("bp" in found and
                                                  row.get(found["bp"]) not in (None, "")) \
                else len(sequence)
            if bp <= 0:
                raise ReadError(
                    f"{Path(path).name} row {index} ({name}) has no length: give it a `bp` "
                    f"column or a sequence. The dose is molar, so a volume cannot be "
                    f"computed without one.")
            concentration = _concentration(row, found)
            (measured if concentration is not None else unmeasured).append(name)
            tubes.append(Tube(name=name,
                              plate=str(row.get(found["plate"], "") or "").strip(),
                              well=row.get(found["well"], ""),
                              bp=bp, ng_per_ul=concentration,
                              sequence=sequence or None))

    # A sheet with NO concentrations at all is fine here: `read` may still find a yield
    # column, and a caller may mean to dose off the config's assumed stock. Only a partial
    # one is refused, which is what `refuse_half_measured` distinguishes.
    if measured:
        refuse_half_measured(measured, unmeasured)
    if not tubes:
        raise ReadError("no tubes on any sheet given")
    return tubes


def _concentration(row: Mapping[str, Any], found: Mapping[str, str]) -> Optional[float]:
    """ng/µL for one tube, from a direct column. A *yield* needs the resuspension volume and
    is therefore resolved later, in ``read``, where the config is in hand."""
    if "ng_per_ul" in found:
        value = row.get(found["ng_per_ul"])
        if value not in (None, ""):
            return float(value)
    return None


def read_recipe(path: Path) -> List[Reaction]:
    """Which fragments go into which reaction.

    **Wide form is the one to write by hand**, because it is the shape the bench already
    thinks in -- the lab calculator this package replaces has columns for eBlock 1 to 4::

        reaction, backbone, f1,       f2,       f3
        A1,       pVEC1,    frag_a,   frag_b,
        A2,       pVEC1,    frag_c,

    Long form is what a script emits and is accepted too: one row per fragment, repeating
    the reaction. Detected by the presence of a ``fragment`` column, never by counting rows.
    """
    header, rows = _rows(Path(path))
    found = resolve_columns(header, RECIPE_VOCABULARY)
    if "reaction" not in found:
        raise ReadError(
            f"{Path(path).name} has no reaction column. It carries {header}; one of "
            f"{'/'.join(RECIPE_VOCABULARY['reaction'])} names the reaction, and it doubles "
            f"as the destination well.")
    long_form = next((h for h in header if str(h).strip().lower() in ("fragment", "insert",
                                                                     "eblock", "piece")), None)
    fragment_columns = [h for h in header
                       if h not in found.values() and h != long_form and str(h).strip()]

    order: List[str] = []
    pieces: Dict[str, List[str]] = {}
    backbones: Dict[str, str] = {}
    labels: Dict[str, str] = {}
    spellings: Dict[str, str] = {}
    for index, row in enumerate(rows, start=2):
        label = str(row.get(found["reaction"], "") or "").strip()
        if not label:
            continue
        # Only a long-form continuation may add a fragment to an existing row.
        # Folding two aliases into one group would silently merge separate requests.
        well = well_name(label)
        if well in spellings and (not long_form or spellings[well] != label):
            raise ReadError(f"{Path(path).name} row {index}: duplicate destination {well} "
                            f"({spellings[well]!r} and {label!r})")
        spellings[well] = label
        if label not in pieces:
            order.append(label)
            pieces[label] = []
        if "label" in found:
            named = str(row.get(found["label"], "") or "").strip()
            if named:
                if labels.setdefault(label, named) != named:
                    raise ReadError(
                        f"{Path(path).name} row {index}: well {label!r} is labelled "
                        f"{labels[label]!r} on one row and {named!r} on another. One well "
                        f"holds one reaction.")
        backbone = str(row.get(found.get("backbone", ""), "") or "").strip()
        if backbone:
            if backbones.get(label, backbone) != backbone:
                raise ReadError(
                    f"{Path(path).name} row {index}: reaction {label!r} is assembled into "
                    f"{backbones[label]!r} on one row and {backbone!r} on another. One "
                    f"reaction has one backbone.")
            backbones[label] = backbone
        if long_form:
            piece = str(row.get(long_form, "") or "").strip()
            if piece:
                pieces[label].append(piece)
        else:
            for column in fragment_columns:
                piece = str(row.get(column, "") or "").strip()
                if piece:
                    pieces[label].append(piece)

    if not order:
        raise ReadError(f"{Path(path).name} names no reactions")
    missing = [label for label in order if not pieces[label]]
    if missing:
        raise ReadError(
            f"reaction(s) {missing[:6]} name no fragments. A reaction with nothing in it is "
            f"a destination well the picklist would fill with master mix alone.")
    without = [label for label in order if label not in backbones]
    if without:
        raise ReadError(
            f"reaction(s) {without[:6]} name no backbone. The mix is made per backbone and "
            f"its enzyme comes from there, so there is no way to dose them.")

    return [Reaction(label=labels.get(label, label), destination=label,
                     backbone=backbones[label], fragments=tuple(pieces[label]))
            for label in order]


def read_undelivered(path: Path) -> List[str]:
    """The tubes a vendor did not ship, as a person wrote them down.

    Two shapes, because two things arrive: a spreadsheet export with a ``name`` column -- the
    same vocabulary the source sheet uses, since it is the same vendor -- or a plain list,
    one tube per line, which is what somebody types out of an email. ``#`` starts a comment
    so the list can say *why*, which is the only place that ever gets recorded.

    **Nothing is resolved here.** This returns tokens; ``Job.without`` decides whether each
    one is a tube on this plate and refuses if it is not. Keeping those apart matters: a
    reader that quietly dropped an unrecognised line would turn a typo into a plate built
    with a reaction that cannot be built.
    """
    path = Path(path)
    if not path.exists():
        raise ReadError(f"undelivered list {path} does not exist")
    if path.suffix.lower() in (".csv", ".tsv", ".xlsx", ".xlsm", ".xls"):
        header, rows = _rows(path)
        found = resolve_columns(header, {"name": VOCABULARY["name"]})
        if "name" not in found:
            raise ReadError(
                f"{path.name} is a spreadsheet with no name column (it carries {header}), "
                f"so nothing says which tubes it is naming. Columns are matched by NAME "
                f"here for the same reason they are on the source sheet.")
        return [str(r.get(found["name"], "") or "").strip() for r in rows
                if str(r.get(found["name"], "") or "").strip()]
    lines = [line.split("#", 1)[0].strip() for line in path.read_text().splitlines()]
    return [line for line in lines if line]


def read(sheets: Sequence[Path], recipe: Path, config: Path, *,
         destination_plate: Optional[str] = None,
         undelivered: Optional[Path] = None,
         occupied: Sequence[SourceWell] = (),
         overwrite_reagent_wells: bool = False,
         pass_order: Sequence[str] = ()) -> Tuple[Job, Dict[str, Tuple[str, ...]]]:
    """The three files as one ``Job``. **This is the lab's door.**

    The reaction labels are used as destination wells, which is why the recipe's first
    column doubles: a person writing ``A1`` means the well, and making them write it twice
    is how the two come to disagree.

    A *yield* column is turned into a concentration here rather than in ``read_sheet``,
    because the missing term is ``dosing.resuspension_ul`` and only the config has it. A
    yield is not a concentration, and treating one as the other doses the whole plate by
    whatever volume somebody happened to resuspend into.

    Returns ``(job, casualties)``. **The casualties are returned rather than logged**,
    because whoever emits the documents has to say which reactions are absent and why -- a
    plate silently short of six reactions looks exactly like a plate somebody chose to build
    small. ``{}`` when no list was given.
    """
    import yaml

    params = yaml.safe_load(Path(config).read_text()) or {}
    policy = EchoPolicy.from_mapping(params)
    workflow = params.get("job", {})
    if not isinstance(workflow, Mapping):
        raise ReadError("echo config job must be a mapping")
    if workflow.get("reagent_plate") is not None:
        raise ReadError("separate reagent plates are not supported; use free wells on DNA source plates")
    if not pass_order:
        pass_order = workflow.get("pass_order", ())
    tubes = read_sheet(sheets)
    reactions = read_recipe(Path(recipe))

    # A yield needs the resuspension volume, which is the config's. Re-read here so the
    # sheet reader stays free of the policy -- it is the one part of this that a caller
    # might reasonably want without a config in hand.
    yields = _yields(sheets)
    if yields:
        tubes = [t if t.ng_per_ul is not None or t.name not in yields
                 else Tube(t.name, t.plate, t.well, t.bp,
                           concentration(yields[t.name], policy.resuspension_ul), t.sequence)
                 for t in tubes]
        refuse_half_measured([t.name for t in tubes if t.ng_per_ul is not None],
                             [t.name for t in tubes if t.ng_per_ul is None])

    backbones = [Backbone(code=code,
                          enzyme=_soft(policy.vector_enzyme, code) or "",
                          bp=_soft(policy.vector_bp, code),
                          ng_per_ul=_soft(policy.vector_ng_per_ul, code))
                 for code in sorted({r.backbone for r in reactions})]

    job = Job(tubes=tuple(tubes), reactions=tuple(reactions),
              backbones={b.code: b for b in backbones}, policy=policy,
              destination_plate=destination_plate or "destination",
              occupied=tuple(occupied),
              overwrite_reagent_wells=overwrite_reagent_wells,
              # A CALLER'S FACT, like `destination_plate` and `occupied` beside it: which
              # plate goes on the deck first is a thing about the rack somebody is holding,
              # and no column of a source sheet or a recipe says it.
              pass_order=tuple(pass_order))
    # AFTER the Job is built, never before. `Job.__post_init__` is what proves every
    # fragment resolves and every reaction is well formed; dropping rows first would mean
    # deciding what to remove from a plate nothing had validated.
    if undelivered is not None:
        return job.without(read_undelivered(Path(undelivered)))
    return job, {}


def _yields(sheets: Sequence[Path]) -> Dict[str, float]:
    """``{tube name: ng weighed}`` where a sheet carries a yield column, else empty."""
    out: Dict[str, float] = {}
    for path in sheets:
        header, rows = _rows(Path(path))
        found = resolve_columns(header, VOCABULARY)
        if "yield_ng" not in found:
            continue
        for row in rows:
            name = str(row.get(found["name"], "") or "").strip()
            value = row.get(found["yield_ng"])
            if name and value not in (None, ""):
                out[name] = float(value)
    return out


def _soft(accessor, code: str):
    """One backbone fact, or ``None`` where the config declines to guess.

    The refusal is not swallowed, only deferred: it fires in ``echo.master_mix_recipe``,
    where somebody is making the mix and the message can say what the number decides. A
    caller must be able to build a job merely to look at it.
    """
    try:
        return accessor(code)
    except (ValueError, KeyError, TypeError):
        return None

"""The pages a person reads at the bench: two plate maps, and the summary that holds them.

**Three documents, one module, because they are one drawing.** The summary page is not a
separate rendering of the same plate -- it embeds the two maps as panels beside the
master-mix recipe, and the two maps share their grid, their legend, their colour assignment
and their label shortening. Splitting them into ``platemap.py`` and ``summary.py`` would put
fifteen helpers in one file and an import in the other, which is a boundary drawn where the
code has none.

## What the two maps are for, and why there are two

They answer different questions and one grid answered neither well. The **input** map is the
source plate: where every tube is, which are ours, which belong to somebody else, and where
the reagent row goes -- read while loading the deck. The **output** map is the destination
plate: which reaction lands in which well, and which wells are empty because a construct was
dropped -- read while picking colonies, days later.

## Legibility is the requirement, and the drawing is subordinate to it

* **Empty rows are not drawn.** 94 eBlocks fill rows A-D of a 384, so a full grid is
  three-quarters blank and every cell is small to make room for nothing. Only occupied rows
  and the reagent row are drawn, with a marked break where rows are skipped, and the row
  letters stay the plate's own so a well is still found by its real address.
* **Labels are shortened against each other, not truncated to a fixed width.** Every
  construct of one campaign begins with the same prefix, so a fixed truncation prints one
  string on forty wells. The shared prefix goes first, then what is left is wrapped.
* **Neighbours are drawn.** A delivered plate is shared -- 272 tubes on the r09 plate
  against our 83 -- and a map that drew only ours showed a quarter-full plate that is in
  fact nearly full. The bench reads the map to decide where a reagent can go, and
  empty-looking is not empty. They are drawn palest and unlabelled: what a person has to
  FIND is ours, what they must not disturb is everyone's.

## One plate per drawing

``placements`` are one source plate's, and the reagent wells are filtered to that same
plate. A map mixing two plates would put two tubes at one address and be read at the bench
as one plate, so it is refused rather than drawn."""

from __future__ import annotations

import os
import re as _re
import string
import textwrap
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

from .. import echo as echo_mod
from . import theme as theme_mod


MARGIN_IN = 0.5

COLUMN_GAP_IN = 0.45


#: Average glyph width as a fraction of the point size, for DejaVu Sans. Used only to
#: decide where to truncate: a label that overruns its column lands on top of the next
#: one, and a page whose columns collide is a page nobody reads twice.
GLYPH_EM = 0.58



def room_for(width_in: float, size: float, floor: int = 4) -> int:
    """How many glyphs of ``size`` fit in ``width_in`` inches.

    Public because ``order.fragment_map`` truncates from the other end and needs the same
    number: two copies of this arithmetic would let one figure clip where the other does
    not, on the same page width.
    """
    return max(floor, int(width_in * 72.0 / (size * GLYPH_EM)))



def _wrap(text: str, width_in: float, size: float) -> List[str]:

    limit = room_for(width_in, size, floor=20)
    return textwrap.wrap(text, width=limit) or [""]



# ------------------------------------------------------------------------- plate maps
#
# **Two plates, two maps, and they are not the same picture.** An ECHO run reads from a
# SOURCE plate -- the one the vendor shipped, shared with whoever else ordered that week,
# carrying the hand-loaded reagent row -- and writes into a DESTINATION plate, one well per
# assembly reaction. They are drawn separately and named `input`/`output` after the
# direction of the transfer, because the one mistake worth designing against is reading a
# well address off the wrong one: `P1` is a master mix on the source plate and does not
# exist on a 96-well destination, and `A1` is a tube on one and a reaction on the other.
# A single "plate map" was the source plate and said so only in its subtitle.

#: Reagent wells get colour and eBlocks stay grey, because the two are loaded by different
#: means: eBlocks arrive from the vendor and are stamped, reagents are pipetted by hand.
#: The one thing a person must not get wrong while loading is which reagent goes where, so
#: only the reagents carry hue. Colour-blind-safe and distinguishable in greyscale by
#: lightness as well as hue.
#:
#: The destination map borrows the same assignment: a reaction well is painted the colour of
#: the mix well it draws from, so "which backbone is this reaction" is answered by matching
#: two circles across the page rather than by reading a construct name off a table.
MIX_COLOURS = ("#2166ac", "#b2182b", "#1b7837", "#762a83", "#e08214", "#01665e")

WATER_COLOUR = "#4393c3"

EBLOCK_COLOUR = "#9e9e9e"

#: How solid a neighbour's tube is drawn. **Not a hex colour, unlike every constant above,
#: and that is the point**: it is painted in the theme's own secondary ink, so it recedes
#: against the page in light AND dark. A pinned pale grey reads as recessive on white and as
#: the BRIGHTEST thing on the map in dark mode -- which inverts the one job this drawing has,
#: since the wells a person is hunting for are ours.
NEIGHBOUR_ALPHA = 0.22

#: A well declared in use is **labelled**, not encoded. Every other state on this map is a
#: shade a person has to take to the legend; this one is the state no file records, so it
#: says ``used`` in the well and needs nothing looked up. Drawn in the theme's secondary ink
#: for the same reason the neighbours are -- a pinned grey inverts in dark mode.
#: Darker than ``EBLOCK_COLOUR``, deliberately. At a lower alpha the two composite to the
#: same grey, and while the wells still read apart in the grid (one says ``used``, the other
#: says a construct) their two legend swatches do not -- a legend that shows one colour
#: against two meanings is worse than no legend.
IN_USE_ALPHA = 0.85

IN_USE_TEXT = "used"


#: One well, in inches, on every map this module draws. **The same physical size on the
#: source and the destination grid**, which is what lets the summary page put a 384 above a
#: 96 and have the second read as the smaller plate it is rather than as a coarser drawing
#: of the same one. The label size inside a well is solved from it by `_label_pt`.
#:
#: **Smaller than the type beside it, on purpose.** These pages are read zoomed to fit, so
#: what makes the recipe and the legends legible is not a larger point size -- it is a
#: smaller page. The grid carries positions, which survive being shrunk; the recipe carries
#: numbers a person pipettes by, which do not. So the wells give up the room.
CELL_IN = 0.52

#: The gutter the row letters are written in, left of every grid. Counted into the left
#: column's width rather than allowed to overhang it -- unaccounted, a 24-column grid runs
#: into the recipe text, and the collision is only visible at full resolution.
_ROW_GUTTER_IN = 0.45

#: Above every grid: the panel heading, and then the row of column numbers, which matplotlib
#: draws OUTSIDE the axes. Reserving only the heading is what put "Source plate ..." on top
#: of "7 8 9".
_HEADING_IN = 0.62

#: One legend row, in inches, at ``_LEGEND_ROLE``. Matplotlib draws its own rows and this
#: only RESERVES the space, so an over-estimate is a band of white between every panel --
#: 1.2 in of it on the r09 sheet, which reads as a page that lost something.
_LEGEND_ROW_IN = 0.185

#: **The type roles these pages are read by, and they are bold.** Everything on an ECHO map
#: except the well labels is something a person acts on -- which mix, how much, which wells
#: are spent -- and these pages are read zoomed to fit on a screen at the bench. Weight is
#: what survives that; a half-point is not. The well labels stay regular, because forty bold
#: construct names is a page with no hierarchy at all.
_LEGEND_ROLE = "legend"

_RECIPE_BODY_ROLE = "axis_label"

#: Bold glyphs are wider than ``GLYPH_EM`` assumes, and the only thing that measurement
#: decides is when a legend wraps to a second row. Under-measuring clips the last entry,
#: which is where the exceptions are.
_BOLD_EM = 1.10

#: Legend columns under a grid. Three fits across a 384's width and keeps a two-plate
#: shipment's stack from being mostly legend.
_LEGEND_COLUMNS = 3

#: The most a reaction well may grow to, in inches. **The reaction plate is drawn LARGER
#: than the source plate, and that reverses the rule above.** They were one size so a 96
#: read as the smaller plate it is rather than as a coarser drawing of a 384 -- but a 96 in
#: a column sized for a 384 leaves half of it empty, and spends that room printing the one
#: set of labels somebody reads while picking colonies at 3.6 pt. The plate's name is in the
#: panel heading and its column numbers stop at 12, so nothing was relying on the size to
#: say which plate it is. Capped, because a plate of four reactions should not draw wells
#: the size of a thumb.
DEST_CELL_MAX_IN = 1.05


#: Rows per plate format, for the row letters. A source plate is 384 (A-P) and a reaction
#: plate is usually 96 (A-H); both are read off the format rather than assumed.
_ROWS = {96: 8, 384: 16}



def _rows_of(plate_format: int) -> int:
    """How many rows a format has. Refused rather than guessed -- see ``plates._format_of``."""
    if plate_format not in _ROWS:
        raise ValueError(
            f"no row count for a {plate_format}-well plate. Add it to `figure._ROWS` "
            f"deliberately; a grid drawn at the wrong row count puts every well at the "
            f"wrong address.")
    return _ROWS[plate_format]



def _drawn_rows(occupied: Sequence[str], rows: int) -> List[str]:
    """The row letters to draw, with ``""`` marking a run of skipped rows.

    **A row with nothing of OURS in it is not drawn.** 94 eBlocks fill rows A-D of a 384, so
    a full grid is three-quarters blank and every cell is small to make room for nothing.
    The row letters stay the plate's own, so a well is still found by its real address, and
    the break is marked rather than silent -- a renumbered grid is a map that resolves to
    the wrong well.

    **What "ours" excludes is a neighbour's tubes, and that is a trade rather than a free
    win.** Rows holding only another order's DNA used to be drawn, because a delivered plate
    is SHARED -- 272 tubes on the r09 plate against our 83 -- and collapsing them showed a
    quarter-full plate that is in fact nearly full, which is the wrong answer to "where can a
    reagent go". They are collapsed now because the map is read for OUR wells and eight rows
    of somebody else's tubes cost the page its legibility. The ⋮ and the caption are what
    keep that honest: a skipped row is marked as skipped, and the caption says those rows may
    be full. **This drawing is no longer a picture of the whole plate**, and the reagent row
    is still laid out against every listed tube (``echo.mix_plan``), not against this figure.
    """
    used = {str(well)[0] for well in occupied}
    drawn: List[str] = []
    for letter in string.ascii_uppercase[:rows]:
        if letter not in used:
            continue
        if drawn and string.ascii_uppercase.index(letter) - \
                string.ascii_uppercase.index(drawn[-1]) > 1:
            drawn.append("")              # a marked break, not a silent renumbering
        drawn.append(letter)
    return drawn



def _mix_colours(plan) -> Dict[Any, str]:
    """``{reagent well: colour}``, keyed by ``(plate, well)`` and assigned once per plan.

    Keyed by the pair and not by the bare well because a two-plate shipment has a ``P1`` on
    each: keyed by name they overwrite each other, and the second plate's map is then drawn
    in the first plate's colours -- a legend that is confidently wrong about which mix is in
    which well. It is also what lets the destination map paint a reaction the colour of the
    mix it draws from, since ``MixPlan.mix_well_for`` answers with the same pair.
    """
    colours: Dict[Any, str] = {}
    n = 0
    for entry in plan.wells:
        if entry.is_water:
            colours[entry.at] = WATER_COLOUR
        else:
            colours[entry.at] = MIX_COLOURS[n % len(MIX_COLOURS)]
            n += 1
    return colours



@dataclass(frozen=True)
class SourcePlate:
    """One delivered plate as a map draws it: our tubes, and everyone else's.

    ``neighbours`` is ``{well: name}`` for wells on this plate that are not ours, and
    drawing them is the point -- see ``_draw_input_plate``. A named bundle rather than three
    positional arguments because ``write_echo_summary`` takes a *list* of these, and a
    shipment on two plates is the ordinary case rather than the exception.
    """

    label: str
    placements: Sequence[Any]
    neighbours: Mapping[str, str] = field(default_factory=dict)
    #: Wells of this plate declared as holding something the platemap does not list --
    #: ``Worksheet.wells_in_use``, usually spent master mix from a previous run. Drawn for
    #: the same reason a dropped construct is drawn on the destination map: an open circle
    #: already means "nothing here", and that is the one thing these wells are not.
    in_use: Sequence[str] = ()



@dataclass(frozen=True)
class _InputGrid:
    """One source plate resolved into what sits at each address."""

    plate: Optional[str]
    by_well: Mapping[str, Any]
    reagents: Mapping[str, Any]
    others: Mapping[str, str]
    #: Wells declared in use, minus any the reagent row was then laid into -- a well that
    #: was declared and stepped onto anyway (``overwrite_reagent_wells``) is a reagent well
    #: on this map, because that is what the bench will find in it.
    in_use: Sequence[str]
    drawn: Sequence[str]
    labels: Mapping[str, str]
    columns: int = 24



def _input_grid(placements: Sequence, plan, neighbours: Mapping[str, str],
                in_use: Sequence[str] = (), columns: int = 24,
                rows: int = 16) -> _InputGrid:
    """Resolve one source plate. **One plate per grid**, and two is a refusal.

    ``placements`` are one source plate's; a grid mixing two would put two tubes at one
    address and be read at the bench as one plate.

    ``columns``/``rows`` default to a 384 because every source plate this repo knows the
    geometry of is one (``plates.SOURCE_PLATE_FORMATS``), and they are arguments rather than
    literals so a 6RES reservoir does not have to be drawn as a 384 with two wells in it.
    """
    # By the same key `plates.plate_key` uses -- the NAME where there is one, else the
    # index. Keying on the name alone let two placements from `lay_out`, which names no
    # plate, resolve to one empty string and overwrite each other's wells in the grid.
    on_plate = {getattr(p, "plate_name", "") or getattr(p, "plate", "") for p in placements}
    if len(on_plate) > 1:
        raise ValueError(
            f"a source plate map draws ONE plate and was given {sorted(on_plate)}. "
            f"Two plates in one grid puts two tubes at one address.")
    plate = next(iter(on_plate)) if len(on_plate) == 1 else None
    by_well = {p.well: p for p in placements}
    reagents = {w.well: w for w in plan.wells if plate is None or w.plate == plate}
    # A well of ours wins the address if the two ever disagree: `worksheet.match` has already
    # refused a plate where one well holds two of our tubes, and drawing a neighbour over
    # ours would hide a well the bench has to find.
    others = {well: name for well, name in dict(neighbours).items()
              if well not in by_well and well not in reagents}
    spent = [well for well in dict.fromkeys(str(w) for w in in_use)
             if well not in by_well and well not in reagents and well not in others]
    # OURS, THE REAGENTS AND WHAT WAS DECLARED -- and deliberately not `others`. See
    # `_drawn_rows`: a row of somebody else's tubes is collapsed so the rows a person is
    # actually hunting through are readable, and the ⋮ says a row went. The reagent row and
    # the declared-spent wells are ours in the sense that matters here: they are wells this
    # worksheet has something to say about.
    drawn = _drawn_rows(list(by_well) + list(reagents) + spent, rows)
    return _InputGrid(plate=plate, by_well=by_well, reagents=reagents, others=others,
                      in_use=spent, drawn=drawn,
                      labels=_short_labels([p.construct for p in placements]),
                      columns=columns)



@dataclass(frozen=True)
class _OutputGrid:
    """The reaction plate resolved into what each well holds."""

    by_well: Mapping[str, str]
    #: ``{well: construct}`` for reactions this plate does NOT carry, because an eBlock they
    #: need never arrived. Drawn, and marked -- see ``_draw_output_plate``.
    dropped: Mapping[str, str]
    drawn: Sequence[str]
    labels: Mapping[str, str]
    columns: int
    rows: int



def _output_grid(destinations: Mapping[str, str], dropped: Mapping[str, str],
                 plate_format: int) -> _OutputGrid:
    """Resolve the reaction plate. One well per construct, holes where a construct is gone."""
    rows = _rows_of(plate_format)
    columns = plate_format // rows
    by_well = {str(well): str(label) for label, well in destinations.items()}
    gone = {str(well): str(label) for label, well in dict(dropped).items()
            if str(well) not in by_well}
    return _OutputGrid(by_well=by_well, dropped=gone,
                       drawn=_drawn_rows(list(by_well) + list(gone), rows),
                       labels=_short_labels(list(by_well.values()) + list(gone.values())),
                       columns=columns, rows=rows)



def _plate_axes(figure, rect, drawn: Sequence[str], columns: int, theme):
    """A well grid: column numbers along the top, the plate's own row letters down the side."""
    axes = figure.add_axes(rect)
    axes.set_xlim(0, columns)
    axes.set_ylim(len(drawn), 0)
    axes.set_xticks([c + 0.5 for c in range(columns)])
    axes.set_xticklabels(range(1, columns + 1), fontsize=theme.pt("tick"),
                         fontweight="bold")
    axes.set_yticks([r + 0.5 for r in range(len(drawn))])
    axes.set_yticklabels([d or "⋮" for d in drawn], fontsize=theme.pt("tick"),
                         fontweight="bold")
    axes.xaxis.set_ticks_position("top")
    for spine in axes.spines.values():
        spine.set_visible(False)
    # `ink`, not `ink_secondary`: a row letter and a column number are the address a person
    # reads a well off, which makes them content rather than chrome.
    axes.tick_params(length=0, colors=theme["ink"])
    return axes



def _empty_well(axes, plt, theme, column: int, row: int) -> None:
    """A well nothing is listed in. An outline, so it is a state rather than a gap."""
    axes.add_patch(plt.Circle((column + 0.5, row + 0.5), 0.40, facecolor="none",
                              edgecolor=theme["ink_secondary"], linewidth=0.4, alpha=0.30))



def _draw_input_plate(axes, plt, theme, grid: _InputGrid, colours: Mapping[Any, str],
                      cell_in: float = CELL_IN) -> None:
    """Draw the source plate: every occupied well, what is in it, and where each reagent goes.

    **``grid.others`` is every other tube the platemap lists, and drawing them is the
    point.** A delivered plate is SHARED -- 272 tubes on the r09 plate against our 83 -- and
    a map that drew only ours showed a quarter-full plate that is in fact nearly full. Two
    things went wrong with that. The bench reads the map to decide where a reagent can go,
    and empty-looking is not empty; and the row-skipping in ``_drawn_rows`` hid whole rows as
    "nothing here" when they were somebody else's rows in full. They are drawn palest and
    unlabelled: what a person has to FIND is ours, what they have to not disturb is
    everyone's. Their names are carried but not printed -- the platemap is the place to look
    one up, and forty foreign labels would cost the map its legibility.

    Empty is the honest word for an empty circle, with one reservation kept: it means the
    platemap does not list a tube there, which is all any of this can know.
    """
    # Sized from every string this grid will actually draw -- construct labels, the reagent
    # wells' backbone codes and the `used` marker -- because the longest of them is what
    # decides whether any of them overflows. See `_label_pt`.
    # Distinguish two formulations of the same backbone in greyscale too.
    reagents = {}
    for well, entry in grid.reagents.items():
        reagents[well] = "water" if entry.is_water else entry.vector
        if entry.reaction_ul is not None:
            reagents[well] += f"\n{entry.reaction_ul:g} µL rxn"
    label_pt = _label_pt(
        [grid.labels[p.construct] + "\nf1" for p in grid.by_well.values()]
        + list(reagents.values())
        + ([IN_USE_TEXT] if grid.in_use else []), cell_in)
    for r, letter in enumerate(grid.drawn):
        if not letter:
            continue
        for c in range(grid.columns):
            well = f"{letter}{c + 1}"
            entry, placement = grid.reagents.get(well), grid.by_well.get(well)
            if entry is not None:
                face = colours[entry.at]
                text = reagents[well]
            elif placement is not None:
                face, text = EBLOCK_COLOUR, grid.labels[placement.construct] + \
                    f"\nf{placement.fragment_index + 1}"
            elif well in grid.in_use:
                # It says so. This is the only state on the map that no file records -- not
                # a neighbour's tube, which the platemap would list, and emphatically not
                # empty -- so it is written in the well rather than left to a shade.
                axes.add_patch(plt.Circle((c + 0.5, r + 0.5), 0.45,
                                          facecolor=theme["ink_secondary"],
                                          edgecolor="none", alpha=IN_USE_ALPHA))
                axes.text(c + 0.5, r + 0.5, IN_USE_TEXT, ha="center", va="center",
                          fontsize=label_pt, color=theme["surface"])
                continue
            elif well in grid.others:
                # Drawn, and drawn without a label. Filled where an empty well is an
                # outline, so the three states read apart at a glance without anybody
                # consulting the legend: solid+labelled ours, solid+blank theirs, outline
                # nothing listed.
                axes.add_patch(plt.Circle((c + 0.5, r + 0.5), 0.45,
                                          facecolor=theme["ink_secondary"],
                                          edgecolor="none", alpha=NEIGHBOUR_ALPHA))
                continue
            else:
                _empty_well(axes, plt, theme, c, r)
                continue
            axes.add_patch(plt.Circle((c + 0.5, r + 0.5), 0.45, facecolor=face,
                                      edgecolor="none", alpha=0.95))
            axes.text(c + 0.5, r + 0.5, text, ha="center", va="center",
                      fontsize=label_pt, color="white", linespacing=1.05)



def _draw_output_plate(axes, plt, theme, grid: _OutputGrid, plan,
                       colours: Mapping[Any, str], cell_in: float = CELL_IN) -> None:
    """Draw the reaction plate: one well per construct, painted by the mix it draws.

    **The colour is the join between the two maps.** A destination well tells a person
    nothing on its own -- every reaction looks like every other one -- and the fact worth
    seeing at a glance is which backbone each reaction is being assembled into, because a
    construct built against the wrong one is a dead reaction or a right-sized protein with
    its His tag on the wrong terminus, and nothing downstream can see either. So a reaction
    wears the colour of the mix well it draws from, and the source map's reagent row wears
    the same colours: matching the two is the check.

    **A dropped construct is drawn, and marked, rather than left as an empty well.** Its
    eBlock never arrived, so no reaction is set up there -- and an empty circle already
    means "nothing here", which is the one thing a person must not conclude about a well
    that was supposed to hold a design they are looking for. It is crossed in the theme's
    failure ink, so the state survives greyscale as a shape and not only as a hue.
    """
    # The palette wraps on larger plates. Put the final volume inside every
    # served well so a colour alone never has to identify the volume.
    labels = {label: grid.labels[label] for label in grid.by_well.values()}
    if plan.reaction_ul_by_label:
        labels = {label: f"{text}\n{plan.reaction_ul_by_label[label]:g} µL"
                  for label, text in labels.items()}
    label_pt = _label_pt(list(labels.values()), cell_in)
    for r, letter in enumerate(grid.drawn):
        if not letter:
            continue
        for c in range(grid.columns):
            well = f"{letter}{c + 1}"
            label = grid.by_well.get(well)
            if label is None:
                if well in grid.dropped:
                    axes.add_patch(plt.Circle((c + 0.5, r + 0.5), 0.40, facecolor="none",
                                              edgecolor=theme["worsened"], linewidth=0.9))
                    axes.plot([c + 0.20, c + 0.80], [r + 0.20, r + 0.80],
                              color=theme["worsened"], linewidth=0.9)
                    axes.plot([c + 0.20, c + 0.80], [r + 0.80, r + 0.20],
                              color=theme["worsened"], linewidth=0.9)
                else:
                    _empty_well(axes, plt, theme, c, r)
                continue
            at = plan.mix_well_for.get(label)
            face = colours.get(at, EBLOCK_COLOUR)
            axes.add_patch(plt.Circle((c + 0.5, r + 0.5), 0.45, facecolor=face,
                                      edgecolor="none", alpha=0.95))
            axes.text(c + 0.5, r + 0.5, labels[label], ha="center", va="center",
                      fontsize=label_pt, color="white", linespacing=1.05)



def _mix_volumes(entry) -> str:
    """A load is for the whole source well. The draw is for one destination."""
    if entry.reaction_ul is None:
        return ""
    return f", {entry.draw_ul / entry.reactions:g} µL draw for {entry.reaction_ul:g} µL"


def _input_legend(plt, theme, grid: _InputGrid, plan, policy,
                  colours: Mapping[Any, str]) -> List[Any]:
    """Legend handles for a source plate: ours, theirs, and every reagent well by name."""
    handles = [plt.Line2D([], [], marker="o", linestyle="", markersize=8,
                          markerfacecolor=EBLOCK_COLOUR, markeredgecolor="none",
                          label=f"this order's eBlocks — {len(grid.by_well)} wells @ "
                                f"{policy.resuspension_ul:g} µL")]
    if grid.others:
        # BOTH numbers. The rows are collapsed to ours now, so the count of neighbours drawn
        # is smaller than the count on the plate -- and quoting either one alone is a claim
        # about how full the plate is that the drawing does not support.
        shown = sum(1 for well in grid.others if well[0] in set(grid.drawn))
        handles.append(plt.Line2D([], [], marker="o", linestyle="", markersize=8,
                                  markerfacecolor=theme["ink_secondary"],
                                  markeredgecolor="none", alpha=NEIGHBOUR_ALPHA,
                                  label=f"another order's tubes — {shown} of "
                                        f"{len(grid.others)} shown (rest in skipped rows)"))
    if grid.in_use:
        handles.append(plt.Line2D([], [], marker="o", linestyle="", markersize=8,
                                  markerfacecolor=theme["ink_secondary"],
                                  markeredgecolor="none", alpha=IN_USE_ALPHA,
                                  label=f"used — {len(grid.in_use)} well(s) declared by "
                                        f"hand, on no platemap"))
    for entry in plan.wells:
        if grid.plate is not None and entry.plate != grid.plate:
            continue
        label = (f"water {entry.well} — load {entry.load_ul:.2f} µL" if entry.is_water
                 else f"{entry.vector} mix {entry.well} — load {entry.load_ul:.2f} µL "
                      f"({entry.reactions} rxn){_mix_volumes(entry)}")
        handles.append(plt.Line2D([], [], marker="o", linestyle="", markersize=8,
                                  markerfacecolor=colours[entry.at],
                                  markeredgecolor="none", label=label))
    return handles



def _output_legend(plt, theme, grid: _OutputGrid, plan,
                   colours: Mapping[Any, str]) -> List[Any]:
    """Legend handles for the reaction plate: one per backbone, then the casualties."""
    handles: List[Any] = []
    seen: Dict[str, int] = {}
    for label in grid.by_well.values():
        at = plan.mix_well_for.get(label)
        if at is None:
            continue
        seen[str(at)] = seen.get(str(at), 0) + 1
    for entry in plan.wells:
        if entry.is_water or str(entry.at) not in seen:
            continue
        handles.append(plt.Line2D(
            [], [], marker="o", linestyle="", markersize=8,
            markerfacecolor=colours[entry.at], markeredgecolor="none",
            label=f"{entry.vector} — {seen[str(entry.at)]} reaction(s), mix from "
                  f"{entry.at}{_mix_volumes(entry)}"))
    if grid.dropped:
        handles.append(plt.Line2D([], [], marker="x", linestyle="", markersize=7,
                                  markeredgecolor=theme["worsened"],
                                  label=f"no reaction — {len(grid.dropped)} construct(s) "
                                        f"whose eBlock did not arrive"))
    return handles



def _fig_rect(width_in: float, height_in: float, x_in: float, top_in: float,
              w_in: float, h_in: float) -> List[float]:
    """An ``add_axes`` rectangle from inches measured from the page's top-left corner.

    Every panel below is placed by measuring down from the top, because that is the order a
    page is composed in and the only way a stack of variably tall grids keeps its gaps
    constant. Matplotlib measures up from the bottom, so the conversion happens once, here.
    """
    return [x_in / width_in, (height_in - top_in - h_in) / height_in,
            w_in / width_in, h_in / height_in]



#: The stand-alone maps' vertical furniture, in inches: the title, the gap under it, one
#: wrapped caption line, and the gap between the caption and the grid's column numbers.
_MAP_TITLE_IN = 0.38

_MAP_CAPTION_IN = 0.17

_MAP_GAP_IN = 0.26



def _write_map(path, plt, theme, title: str, caption: str, columns: int,
               drawn: Sequence[str], draw, handles: Sequence,
               cell_in: float = CELL_IN) -> Path:
    """One plate to its own file: title, caption, grid, legend. **Square cells.**

    The geometry is in inches from the top-left rather than in axes fractions, and that is
    the whole reason this function exists. A grid placed as a fraction of the page is only
    square when the page happens to be the right shape: the reserved furniture above and
    below is a constant, so a four-row 96 got a third of its height back as taller cells and
    every well was drawn as a visible ellipse, while the twelve-row 384 beside it was nearly
    round. Wells are round, both maps are read side by side, and a person matching one to
    the other should not have to discount the drawing.

    The caption is wrapped to the page rather than written as one line for the same reason
    the width is derived: a 24-column source plate is twenty inches wide and a 12-column
    reaction plate is ten, and a sentence sized for the first runs off the second.
    """
    grid_w, grid_h = columns * cell_in, max(len(drawn), 1) * cell_in
    width_in = MARGIN_IN + _ROW_GUTTER_IN + grid_w + MARGIN_IN
    lines = _wrap(caption, width_in - 2 * MARGIN_IN, theme.pt("footnote"))
    head_in = _MAP_TITLE_IN + len(lines) * _MAP_CAPTION_IN + _MAP_GAP_IN + _HEADING_IN
    columns_of, legend_in = _legend_shape(handles, width_in - 2 * MARGIN_IN,
                                          theme.pt(_LEGEND_ROLE))
    height_in = MARGIN_IN + head_in + grid_h + legend_in + MARGIN_IN

    figure = plt.figure(figsize=(width_in, height_in))
    figure.patch.set_facecolor(theme["surface"])
    x = MARGIN_IN / width_in
    figure.text(x, 1 - MARGIN_IN / height_in, title, va="top", fontweight="bold",
                fontsize=theme.pt("figure_title"), color=theme["ink"])
    y = MARGIN_IN + _MAP_TITLE_IN
    for line in lines:
        figure.text(x, 1 - y / height_in, line, va="top",
                    fontsize=theme.pt("footnote"), color=theme["ink_secondary"])
        y += _MAP_CAPTION_IN

    top_in = MARGIN_IN + head_in
    axes = _plate_axes(figure,
                       _fig_rect(width_in, height_in, MARGIN_IN + _ROW_GUTTER_IN, top_in,
                                 grid_w, grid_h),
                       drawn, columns, theme)
    draw(axes)
    if handles:
        figure.legend(handles=handles, loc="upper left", frameon=False, ncol=columns_of,
                      prop={"weight": "bold", "size": theme.pt(_LEGEND_ROLE)},
                      labelcolor=theme["ink"],
                      bbox_to_anchor=(x, 1 - (top_in + grid_h + 0.12) / height_in),
                      bbox_transform=figure.transFigure)

    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(path, format="png", dpi=200, facecolor=theme["surface"])
    plt.close(figure)
    return path



def write_input_plate_map(path, title: str, placements: Sequence, plan, policy,
                          mode=None, neighbours: Mapping[str, str] = (),
                          in_use: Sequence[str] = ()) -> Path:
    """Draw ONE source plate to its own file. See ``_draw_input_plate`` for what is on it.

    **Legibility is the requirement, so the drawing is subordinate to it.** A well grid with
    text too small to read, or labels running into each other, is a figure nobody uses at
    the bench -- and the bench is the only place this is read. Three things follow: empty
    rows are not drawn (``_drawn_rows``), labels are shortened against each other rather
    than truncated to a fixed width (``_short_labels`` -- every construct here begins
    ``OAP-r09-``, so a fixed truncation prints the same string on forty wells), and the
    legend sits below the plate, because the column numbers run along the top and anything
    else there collides with them.

    ``title`` rather than an order, because the two things this needed off one were its name
    and nothing else. **Named ``input`` for the direction of the transfer**: the file beside
    it is the reaction plate, and a well address read off the wrong one resolves.
    """
    plt, theme = theme_mod.pyplot(mode or theme_mod.DEFAULT_MODE)
    grid = _input_grid(placements, plan, neighbours, in_use)
    colours = _mix_colours(plan)
    return _write_map(
        path, plt, theme, f"{title} — ECHO source plate",
        f"{policy.source_plate_type}, {policy.fluid_calibration}; reagents in row "
        f"{policy.reagent_row}. Every filled circle is a tube the platemap lists — dark for "
        f"this order's, pale for another order's on the same plate. A well marked `used` "
        f"was declared by hand and is on no platemap. An open circle is a well nothing says "
        f"anything about. **A row of ⋮ is rows holding nothing of this order's — they may "
        f"still be full of another order's tubes, so this is not a picture of the whole "
        f"plate.** Labels drop the prefix every construct shares.",
        grid.columns, grid.drawn,
        lambda axes: _draw_input_plate(axes, plt, theme, grid, colours),
        _input_legend(plt, theme, grid, plan, policy, colours))



def write_output_plate_map(path, title: str, destinations: Mapping[str, str], plan, policy,
                           layout, dropped: Mapping[str, str] = (), mode=None) -> Path:
    """Draw the reaction plate: which construct is assembled in which well, and in which mix.

    **One file, however many source plates the shipment came on.** A reaction plate is not
    per source plate -- a construct's fragments must all be on one source plate, but two
    plates' constructs land in one destination plate and one picklist names them all. That
    asymmetry is why this takes ``destinations`` (the whole assignment) where the input map
    takes one plate's placements.

    ``dropped`` is ``{construct: the well it would have had}`` for constructs an undelivered
    eBlock took with it. Passing them is what stops the map asserting "nothing here" about a
    well somebody is looking for -- see ``_draw_output_plate``.
    """
    plt, theme = theme_mod.pyplot(mode or theme_mod.DEFAULT_MODE)
    grid = _output_grid(destinations, dict(dropped), layout.destination_format)
    colours = _mix_colours(plan)
    volumes = {plan.reaction_ul_by_label[label] for label in grid.by_well.values()} \
        if plan.reaction_ul_by_label else {policy.reaction_ul}
    sizes = " or ".join(f"{size:g} µL" for size in sorted(volumes))
    return _write_map(
        path, plt, theme,
        f"{title} — ECHO destination plate {layout.destination_plate}",
        f"{len(grid.by_well)} assembly reaction(s) of {sizes}, one per "
        f"construct — never pool two, since overhangs are properties of the junction and not "
        f"of the design. Each well is painted the colour of the master-mix well it draws "
        f"from, which is the same colour that mix wears on the source map. An open circle is "
        f"a well nothing is transferred into; a crossed one is a construct whose eBlock did "
        f"not arrive.",
        grid.columns, grid.drawn,
        lambda axes: _draw_output_plate(axes, plt, theme, grid, plan, colours,
                                        cell_in=DEST_CELL_MAX_IN),
        _output_legend(plt, theme, grid, plan, colours), cell_in=DEST_CELL_MAX_IN)



#: The recipe table's line pitch and row height, in inches, and the advance of one glyph of
#: DejaVu Sans Mono as a fraction of the point size. The table is monospaced and padded to
#: column widths rather than positioned column by column: with a fixed advance the padding
#: IS the alignment, so a number cannot drift out of its column when a backbone code gets
#: longer. ``GLYPH_EM`` is for proportional type and is the wrong number here.
_MONO_EM = 0.602

_RECIPE_LINE_IN = 0.20

_RECIPE_ROW_IN = 0.26



def _recipe_table(recipes: Sequence, policy) -> Tuple[List[str], List[List[str]]]:
    """Tube ingredients, using the same pooled amounts and rounding as the instructions."""
    preparations = echo_mod.preparation_rows(recipes, policy.preparation_excess_pct)
    products = {row.assembly_product for row in preparations}
    enzyme = products.pop() if len(products) == 1 else "enzyme"
    headers = ["tube", "contents", "ng/µL", "rxn", "make", "water",
               f"{policy.buffer_stock_x:g}x buffer", "vector", enzyme, "T4 ligase"]
    rows: List[List[str]] = []
    for index, row in enumerate(preparations, 1):
        volumes = {key: value for key, _what, value in row.components()}
        if enzyme == "enzyme":
            volumes["enzyme"] = f"{row.assembly_product} {volumes['enzyme']}"
        rows.append([
            f"MM{index}", row.vector,
            "—" if row.vector_ng_ul is None else f"{row.vector_ng_ul:g}",
            str(row.reactions), f"{row.prepare_ul:.2f}",
            volumes["water"], volumes["buffer"], volumes["vector"],
            volumes["enzyme"], volumes["ligase"]])
    return headers, rows



#: Which recipe columns are text and are therefore left-aligned. Everything else is a
#: quantity and is right-aligned, so the decimal points line up down the column -- the one
#: thing that makes a column of volumes scannable rather than merely present.
_RECIPE_TEXT_COLUMNS = (0, 1)



def _recipe_layout(recipes: Sequence, policy) -> Tuple[List[str], List[List[str]], List[int]]:
    """The table plus each column's width in characters, which is what sizes the page."""
    headers, rows = _recipe_table(recipes, policy)
    widths = [max(len(headers[i]), *(len(row[i]) for row in rows)) if rows
              else len(headers[i]) for i in range(len(headers))]
    return headers, rows, widths



def _recipe_line(cells: Sequence[str], widths: Sequence[int]) -> str:
    """One padded monospace line. Text left, quantities right -- see ``_RECIPE_TEXT_COLUMNS``."""
    return "  ".join(
        text.ljust(width) if i in _RECIPE_TEXT_COLUMNS else text.rjust(width)
        for i, (text, width) in enumerate(zip(cells, widths)))



def _recipe_width(widths: Sequence[int], size: float) -> float:
    """Inches the table needs, from its own column widths. Never a pinned column width:
    a backbone code, a plate name or a three-digit load all move it, and a table that
    overruns its column is a table with a volume missing off the right-hand end."""
    return (sum(widths) + 2 * (len(widths) - 1)) * size * _MONO_EM / 72.0



def _recipe_height(recipes: Sequence, policy) -> float:
    """Inches the recipe sheet needs. Measured before the page is sized, never after."""
    _, rows = _recipe_table(recipes, policy)
    return (0.52 + _RECIPE_ROW_IN * (len(rows) + 1) + 0.22
            + len(_recipe_notes(recipes, policy)) * _RECIPE_LINE_IN)


def _recipe_notes(recipes: Sequence, policy) -> List[str]:
    """Loading instructions are separate from tube amounts and sized before drawing."""
    preparations = echo_mod.preparation_rows(recipes, policy.preparation_excess_pct)
    tube_for = {well.at: f"MM{index}" for index, row in enumerate(preparations, 1)
                for well in row.wells}
    notes = ["Prepare each mix once in one tube; mix, then aliquot as listed below.",
             f"Tube amounts include {policy.preparation_excess_pct:g}% preparation excess; "
             "leave excess in the tube.",
             "Load source wells (µL; includes each well's dead volume and headroom):"]
    for row in recipes:
        contents = "water" if row.is_water else f"{tube_for[row.at]} ({row.vector})"
        notes.append(f"  {row.at}: {row.load_ul:.2f} µL {contents}")
    if any(row.unpinned for row in recipes):
        notes += ["? = no pinned backbone map; see the backbone's entry."]
    return notes



def _draw_recipe_sheet(figure, plt, theme, width_in: float, height_in: float,
                       x_in: float, top_in: float, recipes: Sequence, policy) -> None:
    """One preparation row per formulation, followed by its source-well loading amounts.

    **A table rather than a worked-through checklist.** The block form spent seven lines per
    well and most of the column on nothing, and reading across two mixes to compare a volume
    meant counting lines. In a table the comparison is a column, which is the whole reason
    tables exist -- and the numbers right-align, so the decimal points line up.

    Volumes are never computed here; see ``_recipe_table``.
    """
    headers, rows, widths = _recipe_layout(recipes, policy)
    size = theme.pt(_RECIPE_BODY_ROLE)

    def at(inches: float) -> float:
        return 1 - inches / height_in

    def rule(y_in: float, weight: float, alpha: float = 1.0) -> None:
        figure.add_artist(plt.Line2D(
            [x_in / width_in, (x_in + _recipe_width(widths, size)) / width_in],
            [at(y_in)] * 2, transform=figure.transFigure,
            color=theme["ink"] if weight > 0.6 else theme["ink_secondary"],
            linewidth=weight, alpha=alpha, zorder=1))

    figure.text(x_in / width_in, at(top_in), "Master mix — what to make", va="top",
                fontweight="bold", fontsize=theme.pt("headline"), color=theme["ink"])
    y = top_in + 0.52
    figure.text(x_in / width_in, at(y), _recipe_line(headers, widths), va="top",
                family="monospace", fontweight="bold", fontsize=size, color=theme["ink"])
    y += _RECIPE_ROW_IN
    rule(y - 0.06, 1.0)
    for cells in rows:
        figure.text(x_in / width_in, at(y), _recipe_line(cells, widths), va="top",
                    family="monospace", fontsize=size, color=theme["ink"])
        y += _RECIPE_ROW_IN
        rule(y - 0.06, 0.5, alpha=0.40)

    y += 0.22
    for note in _recipe_notes(recipes, policy):
        figure.text(x_in / width_in, at(y), note, va="top",
                    fontsize=theme.pt("annotation"), color=theme["ink_secondary"])
        y += _RECIPE_LINE_IN



def _legend_shape(handles: Sequence, width_in: float, size: float) -> Tuple[int, float]:
    """``(columns, inches tall)`` for a legend of ``handles`` under a grid ``width_in`` wide.

    **Both measured, neither reserved as a constant.** The column count is solved against
    the longest label rather than pinned at three, because these two maps are very different
    widths -- a 384 source plate is a foot across and a 96 reaction plate is half that -- and
    three columns of "no reaction — 10 construct(s) whose eBlock did not arrive" fits the
    first and runs off the second. Clipping a legend entry is worse than stacking it: the
    entry that overruns is the last one, and the last one is where the exceptions are.

    The height follows from the count, so a two-row legend and a one-row legend do not both
    reserve the worst case and leave a hand's width of nothing between panels.
    """
    if not handles:
        return 1, 0.0
    longest = max(len(str(handle.get_label())) for handle in handles)
    # `+ 6` is the marker and the gap after it, in glyphs -- the label is not the whole entry.
    per_column = (longest + 6) * size * GLYPH_EM * _BOLD_EM / 72.0
    columns = max(1, min(_LEGEND_COLUMNS, len(handles), int(width_in / per_column) or 1))
    rows = -(-len(handles) // columns)
    return columns, 0.18 + _LEGEND_ROW_IN * rows



#: Between one grid's legend and the next grid's heading, on the summary's left column.
_PANEL_GAP_IN = 0.35



#: The title band's height, in inches. **Just the title.** A facts line and
#: ``prepared by / checked / date`` rules were tried and removed the same day: the facts are
#: on the page already -- the plate names head their own panels and the reaction count is in
#: the destination heading -- so the band restated them, and the signature rules made a
#: reference sheet look like a form to be filled in. The title carries the order and the
#: worksheet folder, which is the one thing a loose printout cannot otherwise recover.
_HEADER_IN = 0.62



def write_echo_summary(path, title: str, sources: Sequence[SourcePlate],
                       destinations: Mapping[str, str], plan, policy, layout,
                       recipes: Sequence, dropped: Mapping[str, str] = (),
                       mode=None) -> Path:
    """One sheet: every source plate, the reaction plate below them, the recipe beside.

    **The three things a person needs in hand at once, on one page.** Loading a plate means
    reading a source map to find a tube, a destination map to know what the run is building,
    and a recipe to make the mix that goes in the reagent row -- and those were three files,
    two of them images that open in different windows and one a table halfway down a
    markdown document. Nothing here is new information; the page's whole value is that the
    three are in one visual field, which is why it is written beside them rather than
    instead of them.

    **PDF, and it is the only artifact here that is not a PNG.** This one is printed and
    carried to a bench, so it is the one figure whose value depends on scaling to whatever
    paper is in the machine -- a raster page prints at whatever dpi it was rendered at and
    at no other. It costs the folder its at-a-glance preview image, which was the trade
    (2026-08-31); the two plate maps beside it are still PNGs and still preview.

    **The left column is a stack, not a slot.** A shipment arrives on as many plates as the
    vendor sends -- r09's came on two -- so every source plate gets its own grid, in order,
    and the page grows downward. A layout that assumed one would either drop the second
    plate or draw it on top of the first, and both read as a complete page.

    **The recipes are the list ``write._mix_recipe_section`` renders**, passed in rather than
    derived, so the sheet and the instructions cannot disagree. See ``_recipe_table``.
    """
    path = Path(path)
    plt, theme = theme_mod.pyplot(mode or theme_mod.DEFAULT_MODE)
    colours = _mix_colours(plan)
    out_grid = _output_grid(destinations, dict(dropped), layout.destination_format)

    # -- what goes on the page, resolved before anything is placed ----------------------
    # Every panel is as tall as its own row count and its own legend, so the page height is
    # a sum and not a constant; a fixed one would crop the last plate of a three-plate
    # shipment, and cropping a plate off a summary of a plate is the failure this file's
    # header is about.
    left_in = 24 * CELL_IN + _ROW_GUTTER_IN
    # The recipe column is as wide as its widest row and not a moment wider, measured off
    # the table itself -- a pinned width either wastes the page or drops the last volume
    # column off the right-hand edge the first time a backbone code grows.
    recipe_in = _recipe_width(_recipe_layout(recipes, policy)[2],
                              theme.pt(_RECIPE_BODY_ROLE))
    # The reaction plate fills the width the source plate set, up to the cap. Its labels are
    # the ones read while picking colonies, and at the source plate's cell size they were
    # 3.6 pt with half the column empty beside them.
    dest_cell = min(DEST_CELL_MAX_IN, (left_in - _ROW_GUTTER_IN) / out_grid.columns)

    panels: List[Tuple[str, int, Sequence[str], Any, Sequence, float]] = []
    for source in sources:
        grid = _input_grid(source.placements, plan, source.neighbours, source.in_use)
        panels.append((
            f"Source plate {source.label} — {len(grid.by_well)} of this order's tubes",
            grid.columns, grid.drawn,
            lambda axes, g=grid: _draw_input_plate(axes, plt, theme, g, colours),
            _input_legend(plt, theme, grid, plan, policy, colours), CELL_IN))
    panels.append((
        f"Destination plate {layout.destination_plate} — {len(out_grid.by_well)} assembly "
        f"reaction(s), one per construct",
        out_grid.columns, out_grid.drawn,
        lambda axes: _draw_output_plate(axes, plt, theme, out_grid, plan, colours,
                                        cell_in=dest_cell),
        _output_legend(plt, theme, out_grid, plan, colours), dest_cell))

    width_in = MARGIN_IN * 2 + left_in + COLUMN_GAP_IN + recipe_in
    stack_in = sum(_HEADING_IN + len(drawn) * cell + _PANEL_GAP_IN
                   + _legend_shape(handles, left_in, theme.pt(_LEGEND_ROLE))[1]
                   for _h, _c, drawn, _d, handles, cell in panels)
    body_in = max(stack_in, _recipe_height(recipes, policy))
    height_in = MARGIN_IN + _HEADER_IN + body_in + MARGIN_IN

    figure = plt.figure(figsize=(width_in, height_in))
    figure.patch.set_facecolor(theme["surface"])
    figure.text(MARGIN_IN / width_in, 1 - MARGIN_IN / height_in, title, va="top",
                fontweight="bold", fontsize=theme.pt("headline"), color=theme["ink"])

    cursor = MARGIN_IN + _HEADER_IN
    for heading, columns, drawn, draw, handles, cell in panels:
        cursor = _summary_panel(figure, plt, theme, width_in, height_in, cursor, left_in,
                                heading, columns, drawn, draw, handles, cell_in=cell)
    _draw_recipe_sheet(figure, plt, theme, width_in, height_in,
                       MARGIN_IN + left_in + COLUMN_GAP_IN, MARGIN_IN + _HEADER_IN,
                       recipes, policy)

    path.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(path, format="pdf", facecolor=theme["surface"])
    plt.close(figure)
    return path



def _summary_panel(figure, plt, theme, width_in: float, height_in: float, top_in: float,
                   left_in: float, heading: str, columns: int, drawn: Sequence[str], draw,
                   handles: Sequence, cell_in: float = CELL_IN) -> float:
    """One grid of the summary's left column, with its heading and legend. Returns the next
    free inch down the page.

    ``cell_in`` is per panel: the source grid uses ``CELL_IN`` and the reaction plate is
    given the column's spare width up to ``DEST_CELL_MAX_IN`` -- see that constant for why
    the two are no longer one size.
    """
    grid_h = max(len(drawn), 1) * cell_in
    figure.text(MARGIN_IN / width_in, 1 - (top_in + 0.02) / height_in, heading,
                fontweight="bold", fontsize=theme.pt("panel_title"), color=theme["ink"],
                va="top")
    top_in += _HEADING_IN
    axes = _plate_axes(figure,
                       _fig_rect(width_in, height_in, MARGIN_IN + _ROW_GUTTER_IN, top_in,
                                 columns * cell_in, grid_h),
                       drawn, columns, theme)
    draw(axes)
    top_in += grid_h
    columns_of, legend_in = _legend_shape(handles, left_in, theme.pt(_LEGEND_ROLE))
    if handles:
        figure.legend(handles=handles, loc="upper left", frameon=False, ncol=columns_of,
                      prop={"weight": "bold", "size": theme.pt(_LEGEND_ROLE)},
                      labelcolor=theme["ink"],
                      bbox_to_anchor=(MARGIN_IN / width_in,
                                      1 - (top_in + 0.12) / height_in),
                      bbox_transform=figure.transFigure)
    return top_in + legend_in + _PANEL_GAP_IN



def _shared_prefix(values: Sequence[str]) -> str:
    """The prefix every one of ``values`` shares, cut back to a separator.

    Only at a ``-`` or ``_``, so a name is never cut mid-token: the common prefix of
    ``C217A`` and ``C247A`` is ``C2``, and dropping it leaves ``17A``/``47A``, which is a
    shorter string and a worse name.
    """
    values = sorted(set(values))
    prefix = os.path.commonprefix(values) if len(values) > 1 else ""
    while prefix and prefix[-1] not in "-_":
        prefix = prefix[:-1]
    return prefix



def _short_labels(constructs: Sequence[str]) -> Dict[str, str]:
    """``{construct: two short lines}``, shortened against each other and **kept distinct**.

    A fixed truncation is useless where the constructs share a prefix -- every r09 design
    starts ``OAP-r09-``, so ten characters of it says nothing and forty wells read alike.
    The shared prefix is removed first, so what survives is what distinguishes them.

    **The family comes back wherever the design name alone is not unique, and that is the
    whole reason this function is not two lines long.** A construct is ``<family>/<design>``
    and this used to print the design; on the r09 plate three families each hold a ``WT``, a
    ``C247A`` and a ``C217A``, and two hold an ``MSA``, so 37 constructs drew 30 labels and
    eleven wells carried a name that named two or three different molecules. They are the
    same backbone and the same size, so nothing downstream could catch it: a person picking
    colonies and reading the well label off this map would put ``OaAEP1_core/WT`` in a tube
    labelled the same as ``OaAEP1_cap/WT``, and the sequencing result would agree with both.

    A label that is already unique is left short -- qualifying every one of them would cost
    the ordinary case its legibility to fix the exceptional one -- and the family is itself
    shortened against the *colliding* families only, so ``OaAEP1_cap``/``OaAEP1_nocap``/
    ``OaAEP1_core`` contribute ``cap``/``nocap``/``core`` and not their shared stem.
    """
    names = {c: str(c) for c in set(constructs)}
    tails = {c: name.rpartition("/")[2] for c, name in names.items()}
    prefix = _shared_prefix(list(tails.values()))
    short = {c: tail[len(prefix):] or tail for c, tail in tails.items()}

    collisions: Dict[str, List[str]] = {}
    for construct, text in short.items():
        collisions.setdefault(text, []).append(construct)
    for members in collisions.values():
        if len(members) < 2:
            continue
        families = {c: names[c].rpartition("/")[0] for c in members}
        stem = _shared_prefix(list(families.values()))
        for construct in members:
            family = families[construct][len(stem):] or families[construct]
            if family:
                short[construct] = f"{family}_{short[construct]}"
    return {c: "\n".join(_wrap_label(text, width=11, lines=2))
            for c, text in short.items()}



#: The most a well label may grow to. Without a ceiling a destination plate of two-character
#: labels sets its type from ``WT`` and prints it at the size of the panel heading, which
#: reads as emphasis nobody meant.
_LABEL_PT_MAX = 9.0

#: The share of a cell a label may occupy. The mark is a circle of radius 0.45 cells, so text
#: across its full width would sit outside it at the corners; this is the inscribed box.
_LABEL_BOX = 0.62



def _label_pt(texts: Sequence[str], cell_in: float) -> float:
    """The largest point size at which **every** label still fits inside its well.

    Solved rather than pinned, because the two things that set it move independently: the
    cell size is a page-layout decision and the longest label is a property of the order.
    A pinned size is therefore either too small on a plate of ``WT``/``C247A`` -- which is
    what a 3.4 pt constant did to the destination map -- or overflows the moment a family
    name has to be qualified back in.

    **One size for the whole grid, not one per well.** Type that changes size cell by cell
    reads as emphasis, and the thing being emphasised would be "this construct has a short
    name". The longest label sets it and the rest are drawn at that.
    """
    lines = [line for text in texts for line in str(text).split("\n")]
    if not lines:
        return _LABEL_PT_MAX
    box = _LABEL_BOX * cell_in * 72.0
    widest = max(len(line) for line in lines)
    tallest = max(len(str(text).split("\n")) for text in texts)
    return max(1.8, min(_LABEL_PT_MAX,
                        box / (widest * GLYPH_EM),      # it must not run out of the circle
                        box / (tallest * 1.18)))        # nor stack past its height



def _wrap_label(text: str, width: int, lines: int) -> List[str]:
    """Pack a name into at most ``lines`` lines of ``width``, **never losing the last token**.

    Eliding from the end is what a naive truncation does, and on these names it destroys
    exactly the part that identifies the well: every design is
    ``OAP-r09-<method>-<hash>``, so cutting the tail leaves forty wells reading
    ``OAP-r09-caliby_c15...`` and a person cannot tell which design they are holding. The
    hash is the identity, so it is kept and the middle goes instead.
    """

    tokens = [t for t in _re.split(r"[-_]", text) if t]
    if not tokens:
        return [text[:width]]
    if len(text) <= width * lines:
        packed: List[str] = [""]
        for token in tokens:
            candidate = f"{packed[-1]}_{token}" if packed[-1] else token
            if len(candidate) <= width:
                packed[-1] = candidate
            elif len(packed) < lines:
                packed.append(token)
            else:
                break
        return [p for p in packed if p]

    tail = tokens[-1][:width]
    head = "_".join(tokens[:-1])
    if len(head) > width:
        head = head[:width - 1] + "\u2026"
    return [head, tail]

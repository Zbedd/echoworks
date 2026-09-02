"""Colours, type sizes and geometry for the bench documents, pinned rather than configured.

The repo this package came from renders its campaign figures through a themeable
a themeable plot config -- two modes, thirteen named type roles, a validated loader. That is
right for figures somebody is going to put in a talk, and wrong for these: a plate map and a
recipe sheet are read at a bench, in a lab, by somebody who did not choose a palette and
should not have to. So the values below are **transcribed from that config's light mode and
frozen**, and this module reads no file at all.

**Transcribed, not imported, and the distinction is the point.** These are not a second copy
of a value that has one home -- they are a decision that the bench documents look the same in
every lab that installs this package, taken separately from the decision about what a
campaign's figures look like. The two can move independently and should. What they must not
do is *drift silently*: the values here were taken from a themeable plot config at
2026-09-01, and ``tests/test_echo_golden.py`` pins the rendered bytes of both plate maps, so
a change on either side that would alter a document fails there with the hash.

``Theme`` keeps the ``dict``-of-colour-tokens interface the drawing code already uses --
``theme["ink"]`` -- plus ``pt``/``geom``/``rules`` for the numbers that would otherwise be
literals at seventy call sites.
"""

from __future__ import annotations

from typing import Dict


class ThemeError(KeyError):
    """An unknown token or type role. Never a guess -- see ``Theme.pt``."""


#: The one mode these documents are drawn in. A bench document is printed and taped to a
#: freezer; there is no dark mode for paper.
DEFAULT_MODE = "light"

PALETTE: Dict[str, str] = {
    "surface": "#fcfcfb",
    "ink": "#0b0b0b",
    "ink_secondary": "#52514e",
    "sequential": "#2a78d6",
    "improved": "#2a78d6",
    "worsened": "#e34948",
    "single_sequence": "#2a78d6",
    "local": "#eb6834"
}

TYPE_SCALE: Dict[str, float] = {
    "hero": 42,
    "headline": 12,
    "figure_title": 11,
    "panel_title": 11,
    "value": 10.5,
    "axis_label": 10,
    "axis_label_small": 9.5,
    "tick": 9,
    "tick_small": 8.5,
    "legend": 8.5,
    "legend_small": 8,
    "annotation": 7.5,
    "footnote": 7
}

GEOMETRY: Dict[str, float] = {
    "headroom_inches": 0.62,
    "panel": [
        3.0,
        2.2
    ],
    "wide_panel": [
        4.3,
        2.6
    ],
    "grid_alpha": 0.18,
    "reject_alpha": 0.08,
    "hspace": 0.55,
    "wspace": 0.3
}

RULES: Dict[str, object] = {
    "min_for_density": 30,
    "jitter_seed": 20260727,
    "plot_sample": 20000,
    "plot_sample_seed": 20260726
}


class Theme(dict):
    """One palette, with the type scale, geometry and rules beside it.

    A ``dict`` of colour tokens so ``theme["ink"]`` reads as it always has, plus
    ``pt``/``geom``/``rules`` for the numbers that used to be literals at the call site.
    Naming the roles makes the scale a thing that exists rather than a thing to infer from
    eleven distinct point sizes scattered over seventy call sites.
    """

    def __init__(self, colours=None, *, mode: str = DEFAULT_MODE,
                 type_scale=None, geometry=None, rules=None):
        super().__init__(colours if colours is not None else PALETTE)
        self.mode = mode
        self._type = dict(TYPE_SCALE if type_scale is None else type_scale)
        self.geom = dict(GEOMETRY if geometry is None else geometry)
        self.rules = dict(RULES if rules is None else rules)

    def pt(self, role: str) -> float:
        """Point size for a named role. **An unknown role is an error, never a guess.**

        A default here would be a type size nobody chose, applied to whichever label
        happened to ask for a role that does not exist -- and it would look fine.
        """
        try:
            return float(self._type[role])
        except KeyError:
            raise ThemeError(
                f"no type role {role!r}; defined roles are {sorted(self._type)}") from None


def pyplot(mode: str = DEFAULT_MODE):
    """The Agg-backed pyplot and this theme.

    ``Agg`` explicitly and always: these documents are written to files, never shown, and a
    caller that happens to have an interactive backend configured must not have a figure
    window opened on a cluster node with no display.
    """
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    if mode != DEFAULT_MODE:
        raise ThemeError(
            f"unknown mode {mode!r}: bench documents are drawn in {DEFAULT_MODE!r} only. "
            f"There is no dark mode for paper.")
    return plt, Theme()


def reserve_headroom(fig, inches: float) -> None:
    """Leave a fixed number of **inches** above the top panel, never a fraction.

    ``subplots_adjust(top=0.90)`` on a figure whose height grows with its panel count
    reserves *less* room the fewer panels there are, while what has to fit up there is a
    constant: a title and the top panel's own title. So such a layout is correct at the
    panel count it was eyeballed at and broken at smaller ones.

    ``bbox_inches="tight"`` at save time does not rescue this. It grows the canvas to
    include everything drawn; it does not move two overlapping strings apart.
    """
    fig.subplots_adjust(top=1.0 - inches / fig.get_figheight())

"""Files in, ``Job`` out — and back again. The half of this that knows what a spreadsheet is.

**This is a peer of a campaign's own adaptor, not a part of the engine.** ``echoworks``
takes objects and Mappings and never opens an input path; turning somebody's vendor sheet
into those objects is this package's whole job, and it lives outside so that a vendor
renaming a column cannot reach the arithmetic. The dependency runs one way: this imports
``echoworks``, and ``echoworks`` has never heard of it.

The repo this grew out of has its own converter, ``protease_redesign.order.echo_adaptor``,
which builds the same ``Job`` from a bought order's parquet. Neither imports the other and
neither is privileged. That symmetry is the point: everything downstream of a ``Job`` is
code both a lab member and a campaign run, so it cannot come to depend on either one's
file format.

## Three files, and why three

    source_sheet.csv   what is in the freezer   name, plate, well, bp|sequence, [conc]
    recipe.csv         what goes in which tube  reaction, backbone, f1..fn
    echo.yaml          how the bench doses      the constants, the backbones, the enzymes

The split is not arbitrary. The **sheet** is the vendor's -- you paste it, you do not write
it. The **recipe** is the one thing only you know, and it is the only file with a column you
have to fill in by hand. The **config** is written once for a bench and then barely touched.
Merging any two of them would mean editing a file you did not author every time you place an
order.

## What ``read`` refuses, and why it is strict

A campaign joins its tubes to the delivered platemap **by sequence** -- the DNA is the tube,
so a name that moved cannot mislead it. Here there are only names, and a name is a string
somebody typed. So the refusals stand in for that join and they do not bend: a recipe naming
a tube the sheet does not carry is a reaction that would be dosed one fragment short, and a
short Golden Gate still cycles, still gives colonies, and comes back days later looking
exactly like a bad ligation.
"""

from __future__ import annotations

# **Nothing here is exported under a submodule's name.** ``echoworks_io.read`` is the
# module; the verb is ``read_job``. Binding a function called ``read`` in this file would
# shadow the module of the same name, and which one a caller got would depend on import
# order -- a class of bug that costs an afternoon and teaches nothing.
from .read import read as read_job  # noqa: F401
from .read import VOCABULARY, concentration, read_recipe  # noqa: F401
from .read import read_sheet, read_undelivered  # noqa: F401
from .read import refuse_half_measured, resolve_columns  # noqa: F401
from .write import round_trips  # noqa: F401
from .write import write as write_job  # noqa: F401

__all__ = ["VOCABULARY", "concentration", "read_job", "read_recipe", "read_sheet",
           "read_undelivered", "refuse_half_measured", "resolve_columns",
           "round_trips", "write_job"]

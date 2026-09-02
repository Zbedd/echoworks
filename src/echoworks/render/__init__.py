"""Bench documents: the plate maps and the summary page.

**The one layer of this package that writes, and the only one that may import matplotlib.**
Everything below it takes objects and returns objects; these take a plan derived from a
``Job`` and put a file on disk, because producing the picklist and the documents beside it
is what the package is for.

The asymmetry with the core's "opens no input path" rule is deliberate rather than an
oversight. Output formats are fixed by the instrument and by what a person needs at a bench;
input formats are fixed by whoever emailed you a spreadsheet. Reading is where churn lives,
so reading stays outside the package entirely.
"""

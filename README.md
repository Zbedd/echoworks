# echoworks

Work out what an ECHO should transfer for a Golden Gate assembly, and write the files the
instrument and the bench need.

You have a plate of synthesised DNA and a plan for which pieces go into which reaction. This
does the rest: how much of each fragment to move, how to make the master mix, which wells to
put it in, and whether the plate can actually be built. If it cannot, it says so before you
spend a plate finding out.

```
echoworks/
├── README.md                  this file
├── pyproject.toml             dependencies, and the list the firewall test enforces
├── conftest.py                blocks consumer packages while the tests run
├── src/
│   ├── echoworks/             the engine. reads no files, stdlib only
│   │   ├── job.py             Job, Tube, Reaction, Backbone. the one input type
│   │   ├── echo.py            constants, dosing, master mix planning, verification
│   │   ├── plates.py          plate geometry, well addresses, the picklist
│   │   ├── enzymes.py         Type IIS enzymes as data
│   │   ├── overhangs.py       junction algebra. the one place two ends are compared
│   │   ├── fidelity.py        optional. digests the DNA and checks it circularises
│   │   ├── build.py           a Job in, a folder of documents out
│   │   ├── cli.py             the two commands
│   │   ├── echo.example.yaml  the config to copy and edit
│   │   └── render/            plate maps, summary page, cloning instructions
│   └── echoworks_io/          reads spreadsheets, writes the three files back
└── tests/                     80 tests, none of which need a plate
```

The engine reads no files. Everything that turns a spreadsheet into data lives in
`echoworks_io`, outside it, so a vendor renaming a column cannot reach the arithmetic.

## Install

```
pip install "echoworks[echoworks,xlsx]"
```

`echoworks` gets you the plate maps and the run lock. `xlsx` lets you point it straight at a
vendor spreadsheet instead of saving it as CSV first. The engine on its own needs nothing
outside the standard library.

## Use it

Work in one folder. Put whatever the vendor sent you in it, run two commands, get one folder
back.

```
cd my_plate
echoworks init --from ~/Downloads/my_order.xlsx
```

That reads the vendor sheet and writes three files. Two need your attention.

**`recipe.csv`** says which fragments go into which reaction. `init` writes one row per tube.
Merge them so each row is one reaction, and name the backbone.

```
reaction,backbone,f1,f2
A1,pVEC1,frag_a,frag_b
A2,pVEC1,frag_c,
```

The `reaction` column is the destination well. A one-fragment reaction leaves `f2` empty.

**`echo.yaml`** is the config. Fill in `backbones:` with each backbone's enzyme, its length in
bp, and your miniprep concentration. Nothing doses until you do. A blank is a refusal rather
than a guess, because a backbone concentration nobody chose changes the recipe and nothing in
the picklist would show it.

**`source_sheet.csv`** is already filled in. It says what is in each well.

Then:

```
echoworks build
```

You get a folder called `echo_<timestamp>`:

| file | what it is |
| --- | --- |
| `echo.csv` | the picklist. this is what the instrument eats |
| `wells.md` | what to load and what draws from it. read this at the plate |
| `instructions.md` | the reaction, how much mix to make, how long to incubate |
| `source_plate.png` | where every tube is, including other people's |
| `destination_plate.png` | which reaction lands in which well |
| `run.lock.yaml` | every constant this run used |

Keep `run.lock.yaml`. Six months later it is the only thing that says how the plate was
dosed.

Master mixes are prepared once per formulation in a tube, then aliquoted into the
listed source wells. The tube recipe includes the configured
`master_mix.preparation_excess_pct` allowance above the combined well loads for
pipetting losses. Well loads already include dead volume and headroom; the extra
preparation stays in the tube and does not change the picklist or the well capacity.
The shipped `echo.example.yaml` chooses the allowance for new jobs. Old locks with
no preparation allowance retain zero when replayed.

### Mixed reaction volumes

Set `dosing.overflow_reaction_ul` to an optional larger volume. For example,
with `reaction_ul: 2.0` and `overflow_reaction_ul: 2.5`, the planner first
checks each reaction at 2 µL. Only a reaction that exceeds the available
space or the glycerol limit is checked again at 2.5 µL. Missing stock data,
invalid settings and failures at both volumes stop the job. Both volumes
must be exact droplet multiples.

The base volume determines the DNA amounts. Buffer and enzyme amounts
follow the selected volume. The planner groups reactions by backbone
and volume before padding. One destination plate can therefore use two
different mixes for the same backbone. The `reaction_volumes` list in
`run.lock.yaml` gives the plate, well and volume in µL for every reaction.
It includes base-volume wells even when no reaction needed the larger size.
The lock also records `transfer_sha256` for the verified rows. The digest covers
both plate and well addresses, volumes and duplicate rows. Reordering the CSV
or splitting it into source passes preserves the digest.
Omit the setting for the original fixed-volume behavior.

## Special cases

All of these are flags on `build`. There is no third command.

**Some tubes never arrived.** Write their names in a file, one per line, and pass it. Any
reaction that needs one is dropped whole and reported. It is never dosed short, because a
Golden Gate missing one fragment still cycles and still gives colonies, so you cannot tell it
at the bench from one that worked.

```
echoworks build --undelivered missing.txt
```

`#` starts a comment so the file can say why. A name that matches nothing on the plate is an
error rather than a skip. A typo that silently matched nothing would build the reaction you
were trying to remove.

**The shipment came on more than one plate.** Repeat `--sheet`. A source well is a plate plus
a well everywhere in this package. By default reagents occupy the final DNA source plate
used by each reaction. Declare a `job.pass_order` list in the ECHO config to fill reactions
across plate swaps; emitted picklists then contain one source plate each, in that order.

```
echoworks build --sheet plate_a.csv --sheet plate_b.csv
```

**Check the DNA actually assembles.** If your source sheet carries sequences, this digests
every fragment with its backbone's enzyme and checks the pieces form one circle.

```
echoworks build --check-assembly
```

It catches an internal restriction site, a mis-pasted adapter, a spacer off by one, or a tube
synthesised from the wrong line of your order. None of those are visible to a check that
reasons about volumes. Off by default, and the run lock records which it was.

**See what would happen without writing anything.**

```
echoworks build --dry-run
```

Every check runs and nothing is written. A dry run that skipped a check would be worse than
no dry run at all.

**Name the reaction plate.** The instrument matches this string against the deck, so it has
to be what is written on the plate.

```
echoworks build --destination-plate PCR96-1
```

**Files somewhere else.** `--sheet`, `--recipe`, `--config` and `--out` all take paths. The
defaults are just those three names in the current folder.

## The math

All of it is in `echo.yaml`, with the arithmetic written beside each number so you can check
it against your own calculator.

**Fragments are dosed by moles, not by volume.** A 300 bp eBlock and a 1500 bp eBlock at the
same concentration are five times apart in molecules, and a ligation cares about ends. So
each fragment gets a fixed number of fmol:

```
fmol/uL = (ng/uL) / (bp * 617.96 + 36.04) * 1e6
volume  = insert_fmol / (fmol/uL)
```

617.96 is the average molecular weight of a base pair, not the round 650. They differ by 5%,
which is enough to move a volume across a droplet boundary. The 36.04 is the mass of the two
free ends a linear duplex has and a circular one does not.

`insert_fmol` is `insert_fmol_per_ul_rxn * reaction_ul`, calculated at the base volume. At
the shipped 6 fmol/uL and a 2 uL reaction, every fragment gets 12 fmol. The backbone gets
`insert_fmol / vector_ratio`, so 6 fmol at the shipped 2:1.

**Every volume is a whole number of droplets.** An ECHO ejects fixed 25 nL droplets. A volume
that is not a multiple is either refused by the instrument or silently rounded, and rounding
is the worse outcome because nothing downstream records that it happened. So volumes are
snapped here, and a fragment that would dose below half a droplet is refused rather than
transferred as nothing.

**Water padding keeps the draw from each mix constant.** Fixed-volume runs pad to
the largest insert on the plate. With overflow enabled, each backbone and volume
group pads to its own largest insert. The master mix fills the remaining volume.

**One master mix per backbone and volume.** Each mix well holds
the dead volume the instrument cannot reach, plus headroom, plus what the run draws. If that
does not fit one well the mix is split across several, each with the same recipe.

**Glycerol changes how far a well can be drawn down.** Both NEB enzymes ship in 50% glycerol,
so the mix is viscous and cannot be drawn as low as water:

```
extra_dead_uL = 0.49 * g - 0.008 * g^2      where g is the mix's glycerol percentage
```

`g` is derived rather than pinned, because the mix volume is a property of the plate. The
same order at a 15 uL resuspension has a 1.477 uL mix at 10.8% glycerol; at 40 uL it has a
1.000 uL mix at 16.0%. A pinned percentage describes one plate and is quietly wrong about the
next. The fit turns over at 30.6%, so this refuses above 27.5% rather than extrapolating,
since past that it would hand back a smaller dead volume for a thicker fluid.

**The mix's fixed parts scale with the reaction.** Buffer is `reaction_ul / 10`. Each enzyme
is `(units per uL of reaction / stock activity) * reaction_ul`. Pinning them as volumes would
keep 2 uL doses in a 1 uL reaction and run it at double buffer and double enzyme, with
nothing saying so.

## What it checks

Every one of these is a plate that would look fine and be wrong. They all run before anything
is written, so a folder that exists is a folder that passed.

**On your inputs**

- A column is matched by name, never by position. A sheet read positionally is a perfectly
  well formed picklist for the wrong molecules.
- Every fragment your recipe names exists on the source sheet.
- No two tubes share a name, and no two names share a well.
- No two reactions share a destination well.
- Every reaction names a backbone, and that backbone is in the config.
- A plate is measured or it is not. A sheet where half the tubes carry a concentration and
  half do not is refused, because nothing in the picklist would say which were dosed off a
  number and which off an assumption.
- Every reaction's fragments are on one source plate.

**On the plate it plans**

- The resuspension volume is one the plate can physically hold. Below the minimum the
  instrument surveys every well as empty and dispenses nothing. Above the maximum the well is
  overfilled.
- No backbone is dosed off a concentration or a length that was never measured.
- No backbone is dosed with an enzyme whose stock activity is not recorded.
- Every mix well fits in a well, splitting across several if it does not.
- The reagent row steps over any well the plate already holds, including other people's.
- Every reaction served by a given mix draws the same volume.

**On the rows it emitted.** These run on the finished picklist rather than on the arithmetic
that produced it, so they are a second opinion rather than a restatement.

1. Exactly one master mix transfer per reaction. None is a reaction with no enzyme, two is a
   double dose, and both produce a plausible looking plate.
2. Never two different mixes into one reaction.
3. Every fragment present.
4. One source plate per reaction.
5. Every reaction totals its nominal volume exactly.
6. Every transfer is a whole droplet.
7. Every well holds enough for the number of runs you asked for, measured against what the
   rows actually draw. Where a fix exists it names the volume to resuspend into. Where no
   volume would fix it, it says that instead of suggesting one you cannot use.

**Optionally, on the DNA itself**, with `--check-assembly`: every fragment digests exactly
once per strand, no two junctions in a reaction are the same junction, and the fragments
ligate in the order you named.

## Calling it from Python

Two entry points, depending on whether you have files.

**From the three files.** This is what the CLI does.

```python
from pathlib import Path
from echoworks.build import build
from echoworks_io import read_job

job, missing = read_job(["source_sheet.csv"], "recipe.csv", "echo.yaml",
                        destination_plate="PCR96-1")
written = build(job, Path("out"), "20260902T000000Z")
```

`missing` is the reactions dropped for undelivered tubes, empty unless you passed
`undelivered=`. `written` is the list of files.

**From objects, with no files at all.** Build a `Job` yourself. This is what you want if your
own pipeline already knows where the DNA is.

```python
import yaml
from echoworks.echo import EchoPolicy
from echoworks.job import Backbone, Job, Reaction, Tube
from echoworks.plates import picklist_parts

policy = EchoPolicy.from_mapping(yaml.safe_load(open("echo.yaml")))

job = Job(
    tubes=(Tube("frag_a", "PLATE1", "A1", 430, 20.0),
           Tube("frag_b", "PLATE1", "A2", 350, 20.0)),
    reactions=(Reaction("rxn1", "A1", "pVEC1", ("frag_a", "frag_b")),),
    backbones={"pVEC1": Backbone("pVEC1", "BsaI", 5698, 126.0)},
    policy=policy,
    destination_plate="PCR96-1")

rows, mix, plan = picklist_parts(
    job.placements(), job.destinations(), job.vector_by_label(), job.policy,
    job.enzyme_by_vector(), destination_plate=job.destination_plate,
    source_names=job.source_names(), concentrations=job.concentrations())
```

`rows + mix` is the picklist as a list of dicts. `plan` is the reagent layout. Or pass the
`Job` to `build()` and get the documents as well.

A `Job` validates itself the moment you make one, so every refusal in the first list above
applies whether you came through the CLI or not. `Tube.ng_per_ul` of `None` means no
measurement, and that tube is dosed off the config's assumed stock.

## If it refuses

It tells you what to change, in the units you are holding. "Resuspend into at least 24 uL."
"Backbone pVEC1 has no ng_per_ul." A refusal is not a crash. It is the tool declining to make
a plate that would look fine and be wrong.

That is the whole design brief. The failure this exists to prevent produces a well formed
picklist full of ordinary looking numbers: every well exists, every volume is plausible,
every reaction totals what it should, and the DNA in the tube is not what you think. So it
refuses rather than guesses, everywhere, and says why.

## What it does not do

It does not design DNA, choose junctions, or pick overhangs. It is handed sequences and told
where they are.

It does not predict ligation fidelity between similar overhangs. That needs a vendor matrix
this does not ship. `--check-assembly` answers the categorical question instead: do these
ends match exactly, in the order you named.

## Tests

```
pip install -e ".[dev,echoworks,xlsx]"
pytest
```

80 tests, none of which need a plate or an instrument. One of them reads `pyproject.toml` and
fails if any module imports something the package does not declare, which is what keeps it
installable on its own.

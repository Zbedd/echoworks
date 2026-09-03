# echoworks

Turn a plate of synthesised DNA and a list of which pieces go together into an ECHO picklist,
plus the documents you read at the bench.

echoworks is a **package**, not a script, so unlike everything else in GoldScripts you do not
copy it out and edit it. Everyone runs the same installed version, and that version is
recorded in every run so a plate can be traced back to the code that dosed it. What you copy
is the example.

## Use it

```bash
# once, add to your ~/.bashrc if you like
conda activate /fs/pool/pool-milles-software/echoworks-env/current

# every plate
cp -r /fs/pool/pool-milles-software/echoworks/examples ~/my_plate
cd ~/my_plate
```

Then put your own tubes in `source_sheet.csv`, group them into reactions in `recipe.csv`, put
your backbone in `echo.yaml`, and run:

```bash
echoworks build
```

You get a folder with `echo.csv` (the picklist), `wells.md` (what to load), `instructions.md`
(the reaction and the incubation), both plate maps, and `run.lock.yaml`. Keep the last one.

**Copy the example folder somewhere of your own first.** `echoworks build` writes into the
current directory, so working in the shared copy would collide with anyone else doing the
same, and the mirror is write protected anyway.

## Starting from a vendor spreadsheet

```bash
echoworks init --from ~/Downloads/my_order.xlsx
```

reads an IDT or GenScript sheet and writes the three files already filled in, leaving the
grouping for you.

## Where things are

| what | where |
| --- | --- |
| the code, read only | `/fs/pool/pool-milles-software/echoworks` |
| the env you activate | `/fs/pool/pool-milles-software/echoworks-env/current` |
| the example to copy | `/fs/pool/pool-milles-software/echoworks/examples` |
| full documentation | `/fs/pool/pool-milles-software/echoworks/README.md` |
| source | `github.com/MillesLab/echoworks` |

## If it refuses

It tells you what to change, in the units you are holding. A refusal is not a crash. It is
the tool declining to make a plate that would look fine and be wrong, which is the entire
reason it exists: a bad picklist has plausible volumes in wells that all exist.

Bugs and changes go through the repo, not by editing anything above.

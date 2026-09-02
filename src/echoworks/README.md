# echoworks

Golden Gate on an acoustic dispenser: what to pipette, how much, and into which well.

You have a plate of synthesised DNA and a plan for which pieces go into which reaction.
This works out every transfer, plans the master mix, checks the plate can actually be made,
and writes the picklist plus the documents you read at the bench.

## Install

```
pip install echoworks[echoworks]        # + [xlsx] to read a vendor's .xlsx directly
```

## Use it

```
echoworks init --from ~/Downloads/my_order.xlsx
```

reads whatever the vendor sent and writes three files. Two need your attention:

* **`recipe.csv`** — put each reaction's fragments on one row (`f1`, `f2`, …) and name its
  backbone. One row per *reaction*, not per tube. The `reaction` column is the destination
  well.
* **`echo.yaml`** — fill in `backbones:` with each backbone's enzyme, length and miniprep
  concentration. Nothing doses until you do; a blank is a refusal, never a guess.

Then

```
echoworks build
```

writes a folder: `echo.csv` (the picklist), `wells.md` (what to load), `instructions.md`
(the reaction, the mix, the incubation), both plate maps, and `run.lock.yaml` — every
constant the run used, so the plate can be explained six months later from the folder alone.

Add `--check-assembly` to digest the fragments in silico and confirm they form one circle
before you spend a plate on finding out they do not.

## If it refuses

It will tell you what to change. Every refusal names the fix in the units you are holding —
"resuspend into at least 24 µL", "backbone `LM0627` has no `ng_per_ul`". A refusal is not a
crash; it is the tool declining to make a plate that would look fine and be wrong.

That is the whole design brief. The failure this exists to prevent produces a well-formed
picklist full of ordinary-looking numbers: every well exists, every volume is plausible,
every reaction totals what it should, and the DNA in the tube is not what you think. So it
refuses rather than guesses, everywhere, and says why.

## What it will not do

Design DNA. Choose junctions or overhangs. Predict ligation *fidelity* between similar
overhangs — that needs a vendor matrix this does not ship, and `--check-assembly` answers
the categorical question instead: do these ends match, exactly, in the order you named.

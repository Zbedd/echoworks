# A worked example

Three input files that build a real picklist, plus the two ways to run them.

**Copy this folder somewhere of your own first.** `echoworks build` writes into the current
directory, so running here would put your output next to the example and collide with anyone
else doing the same.

```
cp -r examples ~/my_plate
cd ~/my_plate
./run.sh
```

The plate is three reactions into one backbone: two of two fragments each, and one of a
single fragment. Every sequence carries real BsaI adapters, so `--check-assembly` has
something to digest.

To adapt it, replace `source_sheet.csv` with your own tubes, rewrite `recipe.csv` so each row
is one of your reactions, and put your backbone in `echo.yaml` under `backbones:`.

`use_from_python.py` shows the same plate built two ways from Python: from these files, and
from objects with no source sheet at all.

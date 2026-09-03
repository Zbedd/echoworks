# Deploying echoworks in the lab

Three pieces, mirroring how the lab already separates `apptainers/` from `GoldScripts/`.

| piece | where | who runs it |
| --- | --- | --- |
| read-only mirror of this repo | `/fs/pool/pool-milles-software/echoworks` | `sync.sh`, from cron |
| the conda env people activate | `/fs/pool/pool-milles-software/echoworks-env/current` | `build_env.sh`, per release |
| a copyable example and pointer | `GoldScripts/echoworks/` | committed once, rarely touched |

## Why it is split this way

**The mirror is reference, never runtime.** `sync.sh` ends in `git reset --hard` and
`chmod -R a-w`, exactly like the GoldScripts sync, so nothing anyone edits in place survives.
That is the property worth having: a dosing package must not be forkable by accident.

**The env pins a tag.** If it installed from a working tree, an edit there would change
everyone's plates silently. Installing from `v0.1.0` puts that version into every
`run.lock.yaml`, so a plate is always traceable to the code that dosed it. `current` is a
symlink, so a release is a rebuild plus a symlink move, and a rollback is one symlink.

**The example lives in GoldScripts because that is what GoldScripts is for.** Its README is
explicit: templates you copy and modify for personal use. That model is right for an example
and wrong for the package, because copy-and-modify is precisely how two plates come to be
dosed by two versions of the arithmetic with nothing recording which.

## First deployment

1. Push this repo to `github.com/MillesLab/echoworks` and push the tag.
2. Ask whoever owns the GoldScripts sync to add a second cron entry running `deploy/sync.sh`.
   It needs the same deploy key, since it clones over SSH.
3. Build the env: `./deploy/build_env.sh v0.1.0`
4. Copy `deploy/goldscripts-entry/` into a GoldScripts clone as `echoworks/`, commit, and
   open a branch the way the GoldScripts README describes.

## Cutting a release

```bash
git tag -a v0.2.0 -m "echoworks 0.2.0" && git push origin v0.2.0
./deploy/build_env.sh v0.2.0          # builds beside the old one, moves `current`
```

The mirror updates itself on the next sync. The old env stays until you delete it, so a run
in progress is never pulled out from under somebody.

**Somebody has to own step two.** A shared env with no owner is a shared env that is a year
old, and the version in the lock will say so. Put a name here when you know it.

## What is not backed up

Nothing in the pool is. Both the mirror and the env are rebuildable from GitHub, which is why
the canonical copy is the repo and not either of these directories.

# Deploying echoworks in the lab

Three pieces, mirroring how the lab already separates `apptainers/` from `GoldScripts/`.

| piece | where | who runs it |
| --- | --- | --- |
| a clone pinned at a release | `/fs/pool/pool-milles-software/echoworks` | `update.sh`, per release |
| the conda env people activate | `/fs/pool/pool-milles-software/echoworks-env/current` | `build_env.sh`, per release |
| a copyable example and pointer | `GoldScripts/echoworks/` | committed once, rarely touched |

## Why it is split this way

**The pool clone sits at a tag, and is updated by hand.** Both halves of that are deliberate.

At a tag, because a clone tracking `main` documents behaviour the installed version does not
have yet — people would read one thing and run another.

By hand, because the lab's other mirror is synced from cron every four hours and has been
frozen since **8 August 2025**: a stale `.git/index.lock` the script could not clear, retried
roughly 3,900 times, every one reported as success because nothing checked an exit code. It
went unnoticed for thirteen months. Releases here happen a few times a year, so a cron would
run about 2,190 times a year to do nothing, and the one run that mattered would fail in front
of nobody. `update.sh` exits non-zero and is run by someone who is already paying attention.

It is worth telling whoever owns the GoldScripts sync about that frozen mirror regardless. It
affects the whole lab, and the fix is an `rm` of the stale lock plus checking exit codes.

**The env pins a tag.** If it installed from a working tree, an edit there would change
everyone's plates silently. Installing from `v0.1.0` puts that version into every
`run.lock.yaml`, so a plate is always traceable to the code that dosed it. `current` is a
symlink, so a release is a rebuild plus a symlink move, and a rollback is one symlink.

**The example lives in GoldScripts because that is what GoldScripts is for.** Its README is
explicit: templates you copy and modify for personal use. That model is right for an example
and wrong for the package, because copy-and-modify is precisely how two plates come to be
dosed by two versions of the arithmetic with nothing recording which.

## First deployment

1. Push this repo to `github.com/MillesLab/echoworks`, and push the tag.
2. Put the clone in the pool: `./deploy/update.sh v0.1.0`
3. Build the env: `./deploy/build_env.sh v0.1.0`
4. Copy `deploy/goldscripts-entry/` into a GoldScripts clone as `echoworks/`, commit, and
   open a branch the way the GoldScripts README describes.

Steps 2 and 3 need no special access — the software pool is group writable. Step 2 clones over
SSH, so it needs a key that can read the repo.

## Cutting a release

```bash
git tag -a v0.2.0 -m "echoworks 0.2.0" && git push origin v0.2.0
./deploy/update.sh v0.2.0             # moves the pool clone to the new tag
./deploy/build_env.sh v0.2.0          # builds beside the old one, moves `current`
```

The old env stays until you delete it, so a run in progress is never pulled out from under
somebody. `update.sh` reports any local edits it finds in the pool clone before discarding
them, rather than silently reverting somebody's work.

## What is not backed up

Nothing in the pool is. Both the clone and the env are rebuildable from GitHub, which is why
the canonical copy is the repo and not either of these directories.

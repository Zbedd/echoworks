#!/bin/bash
# Put the lab's copy of echoworks at a released tag.
#
#     ./update.sh v0.1.0
#
# Run this by hand when you cut a release. There is deliberately no cron.
#
# The lab's other mirror is synced from cron every four hours, and has been frozen since
# 8 August 2025 -- a stale `.git/index.lock` the script could not clear, retried ~3,900 times,
# each one reported as success because nothing checked an exit code. Nobody noticed for
# thirteen months. Releases here happen a few times a year, so a cron would run about 2,190
# times a year to do nothing, and the one run that mattered would fail in front of no one.
# Running it by hand puts every failure in front of a person who is already paying attention.
#
# The clone sits at a TAG, not on a branch, so what people read here is what the pinned
# install actually runs. A clone tracking `main` documents unreleased behaviour.
set -uo pipefail

TAG="${1:?usage: update.sh <tag>, e.g. update.sh v0.1.0}"
TARGET="${ECHOWORKS_POOL:-/fs/pool/pool-milles-software/echoworks}"
REPO_URL="git@github.com:MillesLab/echoworks.git"

say()  { echo "[echoworks] $*"; }
fail() { echo "[echoworks] FAILED: $*" >&2; exit 1; }

if [ ! -d "$TARGET/.git" ]; then
    if [ -d "$TARGET" ] && [ -n "$(ls -A "$TARGET" 2>/dev/null)" ]; then
        fail "$TARGET exists, is not a git repo, and is not empty. Refusing to touch it."
    fi
    say "No clone in the pool yet. Cloning..."
    git clone "$REPO_URL" "$TARGET" || fail "clone"
fi

cd "$TARGET" || fail "cd $TARGET"
git fetch --tags --force origin || fail "fetch"
git rev-parse -q --verify "refs/tags/$TAG^{commit}" >/dev/null \
    || fail "no tag $TAG on the remote. Cut it and push it first."

# Say so rather than discarding it silently: an edit here is somebody's work, even if this is
# the wrong place for it.
if [ -n "$(git status --porcelain)" ]; then
    say "NOTE: the pool clone had local changes. Discarding them:"
    git status --porcelain | sed 's/^/    /'
fi

git checkout --force --detach "$TAG" || fail "checkout $TAG"
git clean -fdxq || fail "clean"

say "Pool clone is at $TAG ($(git rev-parse --short HEAD))."
say "Install from it with:"
say "    pip install \"$TARGET[echoworks,xlsx]\""

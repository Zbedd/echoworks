#!/bin/bash
# Mirror this repository read-only into the lab software pool.
#
# Same shape as GoldScripts/sync.sh, deliberately, so there is one pattern in the lab rather
# than two. Run it from cron on whatever host runs the GoldScripts sync.
#
# The mirror is REFERENCE, not runtime. Nothing should import from it and nothing should
# `pip install -e` it. What people actually run is the conda env built beside it, which has a
# pinned version installed. That split is the point: `git reset --hard` below destroys any
# local edit, so a plate can never be dosed by a working tree somebody changed.

TARGET_DIR="/fs/pool/pool-milles-software/echoworks"
REPO_URL="git@github.com:MillesLab/echoworks.git"
BRANCH="main"

echo "[echoworks sync] Starting sync: $(date)"

if [ ! -d "$TARGET_DIR/.git" ]; then
    echo "[echoworks sync] Target is not a Git repo. Cloning fresh..."
    rm -rf "$TARGET_DIR"
    git clone --branch "$BRANCH" "$REPO_URL" "$TARGET_DIR"
    chmod -R a-w "$TARGET_DIR"
    exit 0
fi

chmod -R u+w "$TARGET_DIR"

cd "$TARGET_DIR" || exit 1
git fetch origin "$BRANCH"

LOCAL_HASH=$(git rev-parse "$BRANCH")
REMOTE_HASH=$(git rev-parse "origin/$BRANCH")

if [ "$LOCAL_HASH" != "$REMOTE_HASH" ]; then
    echo "[echoworks sync] Updates found. Pulling latest changes..."
    git reset --hard "origin/$BRANCH"
    echo "[echoworks sync] NOTE: the shared env is NOT rebuilt by this script."
    echo "[echoworks sync] A new release needs: deploy/build_env.sh <tag>"
else
    echo "[echoworks sync] Already up to date."
fi

chmod -R a-w "$TARGET_DIR"
echo "[echoworks sync] Done."

#!/bin/bash
# Build the shared conda env that lab members activate.
#
#     ./build_env.sh v0.1.0
#
# Installs echoworks from a TAG, never from a working tree. A shared env pointing at somebody
# actual checkout means an edit there silently changes everyone's plates, and nothing records
# that it happened. The version installed here lands in every run.lock.yaml, so a plate can
# always be traced back to the code that dosed it.
#
# Rebuild into a NEW directory when you cut a release, then move the `current` symlink. That
# way a run in progress is never pulled out from under somebody, and rolling back is one
# symlink.
set -euo pipefail

TAG="${1:?usage: build_env.sh <tag>, e.g. build_env.sh v0.1.0}"
ROOT="/fs/pool/pool-milles-software/echoworks-env"
TARGET="$ROOT/$TAG"

if [ -d "$TARGET" ]; then
    echo "$TARGET already exists. Remove it first, or pick another tag."
    exit 1
fi

mkdir -p "$ROOT"

# Without this, a failed pip install leaves a half-built $TARGET behind, and every later run
# refuses because "$TARGET already exists" -- turning one transient network failure into a
# manual cleanup nobody documented. `current` is only ever moved on success, so a failure
# here leaves the previous release serving.
cleanup() {
    status=$?
    if [ "$status" -ne 0 ] && [ -d "$TARGET" ]; then
        echo "Build failed; removing the half-built $TARGET so this can be retried."
        chmod -R u+w "$TARGET" 2>/dev/null
        rm -rf "$TARGET"
    fi
    exit "$status"
}
trap cleanup EXIT

conda create -y -p "$TARGET" python=3.11
conda run -p "$TARGET" pip install \
    "echoworks[echoworks,xlsx] @ git+ssh://git@github.com/MillesLab/echoworks.git@${TAG}"

# Prove it works before anyone else finds out it does not.
conda run -p "$TARGET" echoworks --help > /dev/null
conda run -p "$TARGET" python -c "import echoworks; print('installed', echoworks.__version__)"

ln -sfn "$TARGET" "$ROOT/current"
chmod -R a-w "$TARGET"
echo "Built $TARGET and pointed $ROOT/current at it."

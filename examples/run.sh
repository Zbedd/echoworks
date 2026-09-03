#!/bin/bash
# Build a picklist from the three files in this folder.
#
# Copy this whole folder somewhere of your own first. `echoworks build` writes into the
# current directory, so two people running here at once would collide.
set -euo pipefail

echoworks build --check-assembly

# --check-assembly digests the fragments and confirms they form one circle before you spend
# a plate finding out they do not. It needs sequences on the source sheet, which this
# example has. Drop it if yours only carries lengths.

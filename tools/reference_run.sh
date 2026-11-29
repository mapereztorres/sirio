#!/usr/bin/env bash
# Run SIRIO from a given git revision on the reference targets, without touching
# the working tree. Used to compare results before merging into main.
#
# Usage: tools/reference_run.sh <git-ref> <out-dir> [STUDY ...]
#   git-ref : any commit, branch or tag (e.g. v1.0, main, HEAD)
#   out-dir : results go to <out-dir>/<STUDY>/OUTPUT
#   STUDY   : D_ORB, M_DOT and/or B_PL (default: D_ORB M_DOT B_PL)
# The Python interpreter is taken from $PYTHON (default: python).
#
# Every run uses tools/reference_targets.csv from the CURRENT working tree as
# INPUT/table.csv, so both revisions see exactly the same targets. Only
# INPUT_TABLE and STUDY are overridden in setup.py; all other parameters are
# those of the revision being run.
#
# Then compare two runs with:
#   python tools/compare_outputs.py <out-dir-old>/<STUDY> <out-dir-new>/<STUDY>
set -euo pipefail

ref=${1:?git ref required}
out=${2:?output directory required}
shift 2
studies=${*:-D_ORB M_DOT B_PL}
python=${PYTHON:-python}

repo=$(git rev-parse --show-toplevel)
targets="$repo/tools/reference_targets.csv"

for study in $studies; do
    dir="$out/$study"
    rm -rf "$dir"
    mkdir -p "$dir"
    git -C "$repo" archive "$ref" | tar -x -C "$dir"
    cp "$targets" "$dir/INPUT/table.csv"
    sed -i -E 's/^INPUT_TABLE *= *.*/INPUT_TABLE = True/; s/^STUDY *= *.*/STUDY = "'"$study"'"/' "$dir/setup.py"
    echo "Running $ref ($(git -C "$repo" rev-parse --short "$ref")), STUDY = $study, in $dir"
    (cd "$dir" && MPLBACKEND=Agg "$python" sirio.py > sirio.log 2>&1) \
        || { echo "  FAILED, see $dir/sirio.log"; continue; }
    echo "  done"
done

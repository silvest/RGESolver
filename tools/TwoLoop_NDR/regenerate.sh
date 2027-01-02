#!/bin/bash
# usage: tools/TwoLoop_NDR/regenerate.sh [-w] [SMEFT_Beta_Functions.m]
# Writes BetaFunction.cpp (one loop) and BetaFunction2Loop_NDR.cpp from the ancillary file of arXiv:2601.19974v2 in a temporary folder and compares them
# with those in Solver/src; -w replaces those. Without a file name the ancillary file (9 MB) is downloaded from arXiv. Its SHA-256 checksum is verified in both cases.
# KEEP=<folder> keeps the formulas in the Warsaw basis: warsaw.json.gz (for programs) and warsaw.txt.gz (for reading, zless).
# Needs only Python 3 (PYTHON=... to choose it), and curl for the download. About half a minute.
set -e
URL=https://arxiv.org/src/2601.19974v2/anc/SMEFT_Beta_Functions.m
H=$(cd "$(dirname "$0")" && pwd); PY=${PYTHON:-python3}
if [ -n "${KEEP:-}" ]; then mkdir -p "$KEEP"; KEEP=$(cd "$KEEP" && pwd); fi
WRITE=; if [ "${1:-}" = -w ]; then WRITE=1; shift; fi
W=$(mktemp -d); trap 'rm -rf "$W"' EXIT
if [ -n "${1:-}" ]; then ANCILLARY=$(cd "$(dirname "$1")" && pwd)/$(basename "$1"); else ANCILLARY=$W/SMEFT_Beta_Functions.m; curl -fsSL -o "$ANCILLARY" $URL; fi
export ANCILLARY PYTHONDONTWRITEBYTECODE=1 PYTHONHASHSEED=0; cd "$W"
"$PY" "$H/step1_mainz.py"                      # conventions of RGESolver, basis of the paper
"$PY" "$H/step2_warsaw.py"                     # Warsaw basis
"$PY" "$H/store.py"                            # warsaw.json.gz, warsaw.txt.gz
"$PY" "$H/make_beta2loop.py" --loop 1   # C++, BetaFunction.cpp
"$PY" "$H/make_beta2loop.py" --loop 2   # C++, BetaFunction2Loop_NDR.cpp
if [ -n "${KEEP:-}" ]; then cp warsaw.json.gz warsaw.txt.gz "$KEEP"; fi
BAD=0
for NAME in BetaFunction.cpp BetaFunction2Loop_NDR.cpp; do
    TARGET=$H/../../Solver/src/$NAME
    if [ -n "$WRITE" ]; then cp $NAME "$TARGET"; echo "written: Solver/src/$NAME"
    elif diff -q $NAME "$TARGET" > /dev/null; then echo "Solver/src/$NAME is reproduced without differences"
    else echo "DIFFERENT from Solver/src/$NAME:"; diff $NAME "$TARGET" | head -20; BAD=1; fi
done
exit $BAD

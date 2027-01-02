#!/bin/bash
# Compares the generated one-loop beta functions (Solver/src/BetaFunction.cpp) with the ones written by hand
# (tests/BetaFunctionReference.cpp) as polynomials: both functions are compiled with polynomials with exact fractions in
# the place of double, and called with the 2558 parameters as variables. Every coefficient of every beta function must be
# the same, with SMEFTinSMbeta = false and true. From the root of the repository:
#
#   tools/OneLoopPolynomials/compare.sh                 # about 15 seconds
#   tools/OneLoopPolynomials/compare.sh "Re CuH_33"     # also prints this beta function (names as g3, Im Yu_12, Re Cqq1_1123)
#
# Needs Python 3 (PYTHON=... to choose it) and a C++17 compiler, gcc or clang (CXX=...). RGESolver does not have to be installed.
# Not compared: the factor 1/(16 pi^2), set to 1 here, and the operations with vectors of two doubles of the generated
# file, replaced by the same ones written for each component (extract.py). tests/OneLoopReference.cpp covers both.
set -e
H=$(cd "$(dirname "$0")" && pwd)
W=$(mktemp -d); trap 'rm -rf "$W"' EXIT
"${PYTHON:-python3}" "$H/extract.py" "$H/../.." "$W"
build() { "${CXX:-c++}" -std=c++17 -w -I"$W" -I"$H" "$@"; }
JOBS=()
build -O2 -c "$H/polynomial.cpp" -o "$W/polynomial.o" & JOBS+=($!)
build -O2 -c "$H/compare.cpp" -o "$W/compare.o" & JOBS+=($!)
for NAME in generated reference; do
    build -O0 -DNAME=$NAME -DSOURCE="\"$NAME.cpp\"" -c "$H/func.cpp" -o "$W/$NAME.o" & JOBS+=($!)
done
for JOB in "${JOBS[@]}"; do wait "$JOB"; done
build "$W"/*.o -pthread -o "$W/compare"
"$W/compare" "$@"

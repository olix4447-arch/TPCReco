#!/bin/bash
# scan_strip.sh - small MC samples (17O, 18O: 1000 events each, the same seeds as the tuned sample) with several forms of the strip saturation.
# Usage: ./scan_strip.sh OUTDIR "NAME|KEY=VALUE ..." ["NAME|..."]     environment: NEV (default 1000), KINDS (default "O17 O18"), JOBS (default 6)
# The samples run one after another: the container has 8 cores and 32 GB, one simulation process takes 1 GB.
HERE="$(cd "$(dirname "$0")" && pwd)"; ROOTD=/home/jovyan/HIgS_analysis; OUT="$1"; shift; mkdir -p "$OUT"
export MC_BUILD="${MC_BUILD:-$ROOTD/build_strip_saturation}" NSIG="${NSIG:-2.6}"; BASE="$(cat "$HERE/tuned_2026-12-25.txt")"; K="${KINDS:-O17 O18}"
for x in "$@"; do
    n="${x%%|*}"; p="${x#*|}"
    nice "$HERE/run_mc.sh" -n "${NEV:-1000}" -j "${JOBS:-6}" -k "$K" -v full -o "$OUT/$n" -p "$BASE $p" > "$OUT/$n.log" 2>&1 && \
      "$HERE/analyse_mc.sh" -o "$OUT/$n" -v full -k "$K" >> "$OUT/$n.log" 2>&1; echo "$n exit $?"
done

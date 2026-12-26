#!/bin/bash
# replot.sh - figures of the summed data with other cuts or only some runs. GRAW files are not read (about 1 minute).
#
# Usage: ./replot.sh [-q CHARGE_CUT] [-b BORDER] [-r RUNID[,RUNID...]] [-o OUTPUT_DIR]
#   -q  smallest cluster charge [ADC], default 300000; 0 = no charge cut
#   -b  smallest distance of both endpoints to the border [mm], default 5; -1 = no border cut
#   -r  only these runs (YYYYMMDDHHMMSS, comma separated), default all
#   -o  output directory, default shu_output/all_E826_110/cuts_q<Q>_b<B>[_runs]
# The cuts act on figures 10 - 21 only; figures 01 - 09 and the ROOT trees always hold all events.
# The original results in shu_output/all_E826_110 are not changed.
: "${DATADIR:=/home/jovyan/HIgS_2026/E826_110}"
Q=300000; B=5; RUNS=""; OUT=""
while getopts "q:b:r:o:h" opt; do
    case $opt in q) Q="$OPTARG" ;; b) B="$OPTARG" ;; r) RUNS="$OPTARG" ;; o) OUT="$OPTARG" ;; *) sed -n 2,10p "$0"; exit 1 ;; esac
done
PDIR="$(cd "$(dirname "$0")" && pwd)"
source "${PDIR}/../shu_settings.sh"; setup_libraries; unset DISPLAY
ALL="${OUTDIR}/all_${TAG}"
[ -s "${ALL}/files.txt" ] || die "no ${ALL}/files.txt: run run_all.sh and merge_all.sh first"
[ -n "$OUT" ] || OUT="${ALL}/cuts_q${Q}_b${B}${RUNS:+_runs}"
[ "$(readlink -m "$OUT")" != "$(readlink -m "$ALL")" ] || die "-o: choose another directory, not the original results"
mkdir -p "$OUT"
awk -v runs="$RUNS" 'BEGIN {n = split(runs, a, ","); for (i in a) want[a[i]] = 1} n == 0 || ($1 in want)' "${ALL}/files.txt" > "${OUT}/files.txt"
[ -s "${OUT}/files.txt" ] || die "no data of the runs: ${RUNS}"
export PREFILTER_HULL="${OUT}/active_area.txt"
MARGINS=(0); awk -v b="$B" 'BEGIN {exit !(b > 0)}' && MARGINS+=("$B")
"${PDIR}/prefilter" --hull "$PREFILTER_HULL" "${TPCRECO_BUILD}/resources/geometry_ELITPC_110mbar_1470Vdrift_25MHz.dat" "${MARGINS[@]}" \
    > "${OUT}/hull.log" 2>&1 || die "active area, log ${OUT}/hull.log"
python3 "${PDIR}/prefilter_compare.py" --list "${OUT}/files.txt" "$OUT" --charge-cut "$Q" --border "$B" \
    --title "8.26 MeV, ${RUNS:+selected runs, }Q > ${Q} ADC, border ${B} mm" > "${OUT}/replot.log" 2>&1 || { tail -5 "${OUT}/replot.log"; die "log ${OUT}/replot.log"; }
grep '^events' "${OUT}/replot.log"; echo "output: ${OUT}"

#!/bin/bash
# prefilter_only.sh - pre-filter results of all runs WITHOUT tpcReco; the third plane helps to pair the ends.
# Reads the stored 2D ends and pixels (prefilter_C*.root); GRAW files and tpcReco files are not opened (2-3 minutes).
#
# Usage: ./prefilter_only.sh [-g GAP] [-q CHARGE_CUT] [-b BORDER] [-r RUNID[,RUNID...]] [-o OUTPUT_DIR] [-s]
#   -g  the third plane chooses the pairing if the time distances of both pairings differ by less than GAP mm
#       (default 7; -1 = time only, as in all_E826_110)
#   -q  -b  -r  cuts and runs as in replot.sh (cuts: figures 10 - 21 only)
#   -o  output directory, default shu_output/all_<TAG>_third_plane, or with -g/-q/-b/-r a subdirectory of it
#   -c  CHARGE,DIST: only the two cuts Cluster total charge > CHARGE [ADC] and avgEndpointDist > DIST [mm]; -q and -b
#       are off, the output holds only the selected events. Example: -c 180000,12
#   environment FILES: list "RUN CHUNK FILE" of other pre-filter results (run_data.sh); give -o then; TITLE: title of the figures (default 8.26 MeV)
#   -s  also the summed file <TAG>_prefilter.root with every pixel (default for all runs with default options)
: "${DATADIR:=/home/jovyan/HIgS_2026/E826_110}"
G=7; Q=300000; B=5; RUNS=""; OUT=""; SUM=0; OPT=0
CUT=""; while getopts "g:q:b:r:o:c:sh" opt; do
    case $opt in g) G="$OPTARG"; OPT=1 ;; q) Q="$OPTARG"; OPT=1 ;; b) B="$OPTARG"; OPT=1 ;; r) RUNS="$OPTARG"; OPT=1 ;;
        c) CUT="$OPTARG"; B=-1; OPT=1; SUM=1 ;; o) OUT="$OPTARG" ;; s) SUM=1 ;; *) sed -n 2,14p "$0"; exit 1 ;; esac
done
PDIR="$(cd "$(dirname "$0")" && pwd)"
source "${PDIR}/../shu_settings.sh"; setup_libraries; unset DISPLAY
ALL="${OUTDIR}/all_${TAG}"; NEW="${ALL}_third_plane"; FILES="${FILES:-${ALL}/files.txt}"
[ -s "${ALL}/files.txt" ] || die "no ${ALL}/files.txt: run run_all.sh and merge_all.sh first"
if [ -z "$OUT" ]; then
    if [ $OPT = 0 ]; then OUT="$NEW"; SUM=1; else OUT="${NEW}/g${G}_q${Q}_b${B}${RUNS:+_runs}"; fi
    [ -z "$CUT" ] || OUT="${ALL}_selected_q${CUT%,*}_d${CUT#*,}${RUNS:+_runs}"
fi
[ "$(readlink -m "$OUT")" != "$(readlink -m "$ALL")" ] || die "-o: choose another directory, not the original results"
mkdir -p "$OUT"; LIST="${OUT}/files.txt"
awk -v runs="$RUNS" 'BEGIN {n = split(runs, a, ","); for (i in a) want[a[i]] = 1} n == 0 || ($1 in want) {print $1, $2, $3}' "$FILES" > "$LIST"
[ -s "$LIST" ] || die "no data of the runs: ${RUNS}"
export PREFILTER_HULL="${OUT}/active_area.txt"
MARGINS=(0); awk -v b="$B" 'BEGIN {exit !(b > 0)}' && MARGINS+=("$B")
"${PDIR}/prefilter" --hull "$PREFILTER_HULL" "${TPCRECO_BUILD}/resources/geometry_ELITPC_110mbar_1470Vdrift_25MHz.dat" "${MARGINS[@]}" \
    > "${OUT}/hull.log" 2>&1 || die "active area, log ${OUT}/hull.log"
python3 "${PDIR}/prefilter_compare.py" --prefilter-only --third-plane "$G" --list "$LIST" "$OUT" --charge-cut "$Q" --border "$B" ${CUT:+--select ${CUT/,/ }} \
    --title "${TITLE:-8.26 MeV}, ${RUNS:+selected runs, }pre-filter only" > "${OUT}/plots.log" 2>&1 || { tail -5 "${OUT}/plots.log"; die "log ${OUT}/plots.log"; }
grep -E '^(events|check|decided)' "${OUT}/plots.log"
if [ $SUM = 1 ]; then
    F="${OUT}/${TAG}_prefilter${CUT:+_selected}.root"
    python3 - "${F}.part" "$LIST" "${OUT}/prefilter.root" <<'PY' > "${OUT}/sum.log" 2>&1 || die "summed file, log ${OUT}/sum.log"
import sys, ROOT, uproot, numpy as np
# prefilter: numbers per event (new 3D ends); pixels: every pixel of the clean clusters, same order of events
out = ROOT.TFile(sys.argv[1], "RECREATE")
one = ROOT.TChain("prefilter"); assert one.Add(sys.argv[3], 0) == 1
out.cd(); one.CloneTree(-1, "fast").Write("", ROOT.TObject.kOverwrite)
chain = ROOT.TChain("prefilterTree")
for line in open(sys.argv[2]): assert chain.Add(line.split()[2], 0) == 1, line
chain.SetBranchStatus("*", 0)
for b in ("eventID", "pixelPlane", "pixelTime", "pixelStrip", "dx", "dQ", "dxdQ"): chain.SetBranchStatus(b, 1)
out.cd()
if one.GetBranch("entry"):      # selected events only
    t = chain.CloneTree(0)
    for i in uproot.open(sys.argv[3])["prefilter/entry"].array(library="np"): chain.GetEntry(int(i)); t.Fill()
else: t = chain.CloneTree(-1, "fast")
t.SetName("pixels"); t.Write("", ROOT.TObject.kOverwrite); out.Close()
f = uproot.open(sys.argv[1]); a, b = (f[k + "/eventID"].array(library="np") for k in ("prefilter", "pixels"))
assert np.array_equal(a, b); print("entries", len(a), f["pixels"].keys())
PY
    mv "${F}.part" "$F"; ls -lh "$F"
fi
echo "output: ${OUT}"

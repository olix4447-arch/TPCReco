#!/bin/bash
# analyse_mc.sh - the analysis of the data (prefilter_only.sh -c 180000,12) for the Monte Carlo of run_mc.sh:
# third plane (7 mm), only the cuts Cluster total charge > CHARGE and avgEndpointDist > DIST, no tpcReco.
#
# Usage: ./analyse_mc.sh [-o MCDIR] [-c CHARGE,DIST] [-v "VARIANTS"] [-k "KINDS"]
# KINDS: default "2prong 3prong dots"; also O16 O17 O18
# Output, for every variant, every kind and all (= the kinds together; column run: 2, 3, 1 = dots, 16, 17, 18 = isotope; chunk = part):
#   MCDIR/<variant>/<kind>/selected/     figures, histograms and prefilter.root of the selected events
#   MCDIR/<variant>/<kind>/all_events/prefilter.root   every event, before the cuts (for efficiencies)
#   MCDIR/<variant>/all/MC_E826_110_<variant>_selected.root   the selected events with their pixels
HERE="$(cd "$(dirname "$0")" && pwd)"; source "${HERE}/../../shu_settings.sh"; setup_libraries; unset DISPLAY
OUT="${OUTDIR}/mc/E826_110"; CUT=180000,12; VARIANTS="clean full"; KINDS="2prong 3prong dots"
while getopts "o:c:v:k:h" opt; do
    case $opt in o) OUT="$OPTARG" ;; c) CUT="$OPTARG" ;; v) VARIANTS="$OPTARG" ;; k) KINDS="$OPTARG" ;; *) sed -n 2,11p "$0"; exit 1 ;; esac
done
OUT="$(readlink -f "$OUT")"; PDIR="$(readlink -f "${HERE}/../../prefilter")"
export PREFILTER_HULL="$OUT/active_area.txt"
"${PDIR}/prefilter" --hull "$PREFILTER_HULL" "${TPCRECO_BUILD}/resources/geometry_ELITPC_110mbar_1470Vdrift_25MHz.dat" 0 5 > "$OUT/hull.log" 2>&1 || die "active area"
declare -A NUM=([dots]=1 [2prong]=2 [3prong]=3 [O16]=16 [O17]=17 [O18]=18) NAME=([O16]="16O 2-prong" [O17]="17O 2-prong" [O18]="18O 2-prong" [dots]="dots" [2prong]="2-prong" [3prong]="3-prong" [all]="all samples")
one() {   # one VARIANT KIND TITLE
    local d="$OUT/$1/$2"
    python3 "$PDIR/prefilter_compare.py" --prefilter-only --third-plane 7 --list "$d/files.txt" "$d/all_events" --jobs 1 --title "MC $1, $3" > "$d/all_events.log" 2>&1 || { echo "ERROR $d/all_events.log"; return 1; }
    python3 "$PDIR/prefilter_compare.py" --prefilter-only --third-plane 7 --list "$d/files.txt" "$d/selected" --jobs 1 --border -1 --select ${CUT/,/ } \
        --title "MC $1, $3" > "$d/selected.log" 2>&1 || { echo "ERROR $d/selected.log"; return 1; }
    find "$d/all_events" -mindepth 1 ! -name prefilter.root -delete     # only the tree is needed
}
export -f one; export OUT PDIR CUT; export OMP_NUM_THREADS=1
for v in $VARIANTS; do
    mkdir -p "$OUT/$v/all"; : > "$OUT/$v/all/files.txt"
    for k in $KINDS; do
        mkdir -p "$OUT/$v/$k"/{all_events,selected}; : > "$OUT/$v/$k/files.txt"; n=0      # chunk = part of the production
        for p in "$OUT/$v/$k"/log/pre_*.root; do [ -s "$p" ] || die "no parts in $OUT/$v/$k/log"; echo "${NUM[$k]} $n $p" >> "$OUT/$v/$k/files.txt"; n=$((n + 1)); done
        cat "$OUT/$v/$k/files.txt" >> "$OUT/$v/all/files.txt"
    done; mkdir -p "$OUT/$v/all"/{all_events,selected}
    for k in $KINDS all; do printf '%s\0%s\0%s\0' "$v" "$k" "${NAME[$k]}"; done
done | xargs -0 -n 3 -P 6 bash -c 'one "$@"' _ || die "analysis"
for v in $VARIANTS; do
    python3 - "$OUT/$v/all" "$OUT/$v/all/MC_E826_110_${v}_selected.root" <<'PY' > "$OUT/$v/all/sum.log" 2>&1 || die "summed file, $OUT/$v/all/sum.log"
import sys, ROOT, uproot, numpy as np
d, name = sys.argv[1:]; out = ROOT.TFile(name, "RECREATE")
one = ROOT.TChain("prefilter"); one.Add(d + "/selected/prefilter.root"); out.cd(); one.CloneTree(-1, "fast").Write("", ROOT.TObject.kOverwrite)
chain = ROOT.TChain("prefilterTree")
for line in open(d + "/files.txt"): assert chain.Add(line.split()[2], 0) == 1
chain.SetBranchStatus("*", 0)
for b in ("eventID", "pixelPlane", "pixelTime", "pixelStrip", "dx", "dQ", "dxdQ"): chain.SetBranchStatus(b, 1)
out.cd(); t = chain.CloneTree(0)
for i in uproot.open(d + "/selected/prefilter.root")["prefilter/entry"].array(library="np"): chain.GetEntry(int(i)); t.Fill()
t.SetName("pixels"); t.Write("", ROOT.TObject.kOverwrite); out.Close()
f = uproot.open(name); a, b = (f[k + "/eventID"].array(library="np") for k in ("prefilter", "pixels"))
assert np.array_equal(a, b); print("entries", len(a))
PY
done
grep -hE '^(MC|events|decided)' "$OUT"/*/*/selected.log; echo "output: $OUT"

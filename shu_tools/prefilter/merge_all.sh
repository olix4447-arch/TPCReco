#!/bin/bash
# merge_all.sh - after run_all.sh: one ROOT file with all runs and chunks, and the plots of the sum.
#
# Usage: ./merge_all.sh [-D DATADIR] [-o OUTDIR] [-t TITLE]
# Output: OUTDIR/all_<TAG>/
#   <TAG>_all.root    prefilterTree, tpcrecoNoVertexTree, trackTree (standard tpcReco), joined (one entry per event)
#   histograms.root, histograms_lin.pdf, histograms_log.pdf, png/lin, png/log, joined.root, summary.txt
: "${DATADIR:=/home/jovyan/HIgS_2026/E826_110}"
TITLE="8.26 MeV, all runs"
while getopts "D:o:t:h" opt; do
    case $opt in D) DATADIR="$OPTARG" ;; o) OUTDIR="$OPTARG" ;; t) TITLE="$OPTARG" ;; *) sed -n 2,8p "$0"; exit 1 ;; esac
done
PDIR="$(cd "$(dirname "$0")" && pwd)"
source "${PDIR}/../shu_settings.sh"; setup_libraries; unset DISPLAY
ALL="${OUTDIR}/all_${TAG}"; LIST="${ALL}/files.txt"; : > "$LIST"; missing=0
while read -r run chunk _; do
    d="$(run_dir "$run")/prefilter_C${chunk}"; p="${d}/prefilter_C${chunk}.root"; t="${d}/tpcReco_standard_C${chunk}.root"
    [ -s "$p" ] && [ -s "$t" ] || { echo "missing: run ${run}, chunk ${chunk}"; missing=$((missing+1)); }
    echo "$run $chunk $p $t" >> "$LIST"
done < <(sort -k1,1 -k2,2n "${ALL}/chunks.txt")
[ -s "$LIST" ] || die "no chunks: run run_all.sh first"
[ "$missing" = 0 ] || die "${missing} chunks are not finished: run run_all.sh again"

export PREFILTER_HULL="${ALL}/active_area.txt"
"${PDIR}/prefilter" --hull "$PREFILTER_HULL" "${TPCRECO_BUILD}/resources/geometry_ELITPC_110mbar_1470Vdrift_25MHz.dat" 0 5 > "${ALL}/hull.log" 2>&1 || die "active area"
echo "== Plots of $(wc -l < "$LIST") chunks"
python3 "${PDIR}/prefilter_compare.py" --list "$LIST" "$ALL" --title "$TITLE" || die "prefilter_compare.py"
echo "== Summed file"
SUM="${ALL}/${TAG}_all.root"
# only the trees: tpcReco files hold also debug histograms of single events
python3 - "${SUM}.part" "$LIST" "${ALL}/joined.root" <<'PY' || die "summing the trees"
import sys, ROOT
parts = [line.split() for line in open(sys.argv[2])]
out = ROOT.TFile(sys.argv[1], "RECREATE")
for name, files in (("prefilterTree", [p[2] for p in parts]), ("tpcrecoNoVertexTree", [p[2] for p in parts]),
                    ("trackTree", [p[3] for p in parts]), ("joined", [sys.argv[3]])):
    chain = ROOT.TChain(name)
    for f in files: assert chain.Add(f, 0) == 1, f          # 0: the file is opened and checked now
    out.cd(); tree = chain.CloneTree(-1, "fast"); assert tree.GetEntries() == chain.GetEntries(), name
    out = tree.GetCurrentFile(); tree.Write("", ROOT.TObject.kOverwrite)
out.Close()
PY
python3 - "${SUM}.part" "$LIST" <<'PY' || die "check of the summed file"
import sys, uproot, numpy as np
f = uproot.open(sys.argv[1]); trees = ("prefilterTree", "tpcrecoNoVertexTree", "trackTree", "joined")
n = {t: f[t].num_entries for t in trees}; print("entries:", n)
parts = [line.split() for line in open(sys.argv[2])]
expected = [sum(uproot.open(p[k])[t].num_entries for p in parts) for k, t in ((2, "prefilterTree"), (3, "trackTree"))]
assert [n["prefilterTree"], n["trackTree"]] == expected and n["prefilterTree"] == n["tpcrecoNoVertexTree"] == n["joined"], expected
assert np.array_equal(f["prefilterTree/eventID"].array(library="np"), f["joined/eventID"].array(library="np"))
PY
mv "${SUM}.part" "$SUM"; ls -lh "$SUM"

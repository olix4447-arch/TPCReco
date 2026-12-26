#!/bin/bash
# run_no_beam.sh - the no-beam data (AmBe_source, background, likely_no_beam) with three algorithms:
#   prefilter   prefilter_scan, 2.6 sigma (the setting of the 8.26 MeV analysis)
#   tpcReco     standard reconstruction, program built from TPCReco_merge_AK (build_merge_geant)
#   shu         --reconstruction.algorithm shu, default parameters, one random seed per event (TPCReco_develAK/build)
# Usage: ./run_no_beam.sh OUTDIR [JOBS]      (OUTDIR/runs.txt from make_configs.py; finished parts are skipped: start again to resume)
# Output: OUTDIR/{prefilter,tpcReco,shu}/<RUN>-<CHUNK>.root, OUTDIR/files.txt (list for prefilter_only.sh), OUTDIR/events/ (event lists)
# Files CoBo_*.graw hold four frames per event and the event source gives every event once per frame: one entry per eventID is kept.
HERE="$(cd "$(dirname "$0")" && pwd)"; source "$HERE/../shu_settings.sh"; setup_libraries; unset DISPLAY; export OMP_NUM_THREADS=1
O="$(readlink -f "$1")"; JOBS=${2:-8}; PDIR="$(readlink -f "$HERE/../prefilter")"; AK=/home/jovyan/HIgS_analysis/build_merge_geant/bin/tpcReco; mkdir -p "$O"/{parts,events,prefilter,tpcReco,shu}
SHU="$O/configs/shuAnalysis_config_seed${SEED}.json"; [ -s "$SHU" ] || make_shu_config "$SEED" "$SHU" true
export O PDIR AK SHU TPCRECO_BIN
opts() { read -r _ _ _ _ _ _ SINGLE FILES < <(awk -v r="$1" -v c="$2" '$2==r && $3==c' "$O/runs.txt"); OPT=(--meta.configJson "$O/configs/$1.json" --input.dataFile "$FILES" --input.singleAsadGrawFile "$SINGLE"); }
pre() {   # RUN CHUNK PART NPARTS
    local o="$O/parts/pre_$1-$2_$(printf %02d "$3").root"; [ -s "$o" ] && return; opts "$1" "$2"
    PREFILTER_SCAN="prefilterTree=2.6:0.08:11" PREFILTER_SCAN_FULL=1 PREFILTER_PART="$3/$4" "$PDIR/prefilter_scan" "$o.part" "${OPT[@]}" --input.readNEvents -1 \
        --eventFilter.enabled true --eventFilter.maxChargeLowerBound 1000000 > "${o%.root}.log" 2>&1 && mv "$o.part" "$o" || { echo "ERROR ${o%.root}.log"; return 1; }
}
reco() {  # NAME RUN CHUNK LIST
    local k; k=$(basename "$4" .txt); local o="$O/parts/$1_$k.root" d="$O/parts/work_$1_$k" e="$AK" a=(--reconstruction.algorithm standard); [ -s "$o" ] && return; opts "$2" "$3"
    [ "$1" = shu ] && { e="$TPCRECO_BIN/tpcReco"; a=(--reconstruction.algorithm shu --reconstruction.shuConfigFile "$SHU"); }
    mkdir -p "$d" && cd "$d" && \rm -f TrackTree_*.root && "$e" "${OPT[@]}" --input.eventList "$4" "${a[@]}" > "${o%.root}.log" 2>&1 && mv TrackTree_*.root "$o" && cd "$O" && rmdir "$d" || { echo "ERROR ${o%.root}.log"; return 1; }
}
export -f opts pre reco
START=$(date +%s)
while read -r g r c p v w s f; do N=$(( ($(stat -Lc %s ${f//,/ } | paste -sd+)) / 278784 )); [ "$s" = false ] || N=$((N / 4)); K=$(( (N + 249) / 250 )); for ((i = 0; i < K; ++i)); do echo "$r $c $i $K"; done; done < "$O/runs.txt" | xargs -P "$JOBS" -L 1 bash -c 'pre "$@"' _ || die "pre-filter"
echo "pre-filter done, $(( $(date +%s) - START )) s"
python3 - "$O" <<'PY' || die "one entry per event"
import glob, os, sys, ROOT, uproot, numpy as np
O = sys.argv[1]; ROOT.gROOT.SetBatch(True); out = open(O + "/files.txt", "w"); jobs = open(O + "/reco_jobs.txt", "w")
for l in open(O + "/runs.txt"):
    g, r, c = l.split()[:3]; ch = ROOT.TChain("prefilterTree"); files = sorted(glob.glob("%s/parts/pre_%s-%s_*.root" % (O, r, c))); [ch.Add(f) for f in files]
    t = uproot.concatenate([f + ":prefilterTree" for f in files], ["runId", "eventIndex", "eventID", "clusterTotalCharge"], library="np"); ids, first, inv, cnt = np.unique(t["eventID"], return_index=True, return_inverse=True, return_counts=True)
    assert np.allclose(t["clusterTotalCharge"], t["clusterTotalCharge"][first][inv]), (r, c, "entries of one event differ"); last = np.array([np.flatnonzero(inv == i)[-1] for i in range(len(ids))])
    name = "%s/prefilter/%s-%s.root" % (O, r, c); f = ROOT.TFile(name, "RECREATE"); new = ch.CloneTree(0)
    for i in last: ch.GetEntry(int(i)); new.Fill()
    new.Write(); f.Close(); out.write("%s %s %s\n" % (r, c, name)); print(g, r, c, "entries", len(inv), "events", len(ids), "entries per event", dict(zip(*map(np.ndarray.tolist, np.unique(cnt, return_counts=True)))))
    for k in range(0, len(last), 150):
        e = "%s/events/%s-%s_%02d.txt" % (O, r, c, k // 150); open(e, "w").write("".join("%d , %d , %d\n" % (t["runId"][i], t["eventIndex"][i], t["eventID"][i]) for i in last[k:k + 150])); [jobs.write("%s %s %s %s\n" % (n, r, c, e)) for n in ("tpcReco", "shu")]
PY
xargs -P "$JOBS" -L 1 bash -c 'reco "$@"' _ < "$O/reco_jobs.txt" || die "reconstruction"
python3 - "$O" <<'PY' || die "merging"
# trees only: the histogram hChargeProfile belongs to one event and cannot be added; every listed event must be there once
import glob, os, sys, ROOT, uproot, numpy as np
O = sys.argv[1]; ROOT.gROOT.SetBatch(True)
for l in open(O + "/files.txt"):
    r, c = l.split()[:2]; want = np.sort(uproot.open(l.split()[2])["prefilterTree/eventID"].array(library="np"))
    for a in ("tpcReco", "shu"):
        files = sorted(glob.glob("%s/parts/%s_%s-%s_*.root" % (O, a, r, c))); assert len(files) == len(glob.glob("%s/events/%s-%s_*.txt" % (O, r, c)))
        name = "%s/%s/%s-%s.root" % (O, a, r, c); out = ROOT.TFile(name + ".part", "RECREATE")
        for t in ("trackTree", "shuTree")[:1 + (a == "shu")]:
            ch = ROOT.TChain(t); [ch.Add(f, 0) for f in files]; out.cd(); ch.CloneTree(-1, "fast").Write("", ROOT.TObject.kOverwrite)
        out.Close(); got = np.sort(uproot.open(name + ".part")["trackTree"]["track"].array(library="np")["eventId"]).astype(int)
        if not np.array_equal(got, want): print("WARNING", a, r, c, "events", len(got), "of", len(want), "duplicates", len(got) - len(set(got)))
        os.rename(name + ".part", name)
PY
echo "done in $(( $(date +%s) - START )) s"

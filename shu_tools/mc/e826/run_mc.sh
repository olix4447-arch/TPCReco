#!/bin/bash
# run_mc.sh - Monte Carlo of the 8.26 MeV runs (110 mbar) and its pre-filter: 2-prong, 3-prong, dots; clean and full.
#
# Usage: ./run_mc.sh [-n EVENTS] [-j PROCESSES] [-k "KINDS"] [-v "VARIANTS"] [-s SEED] [-o OUTDIR] [-p "KEY=VALUE ..."]
#   -n  events per sample (default 1500)      -j  parallel processes (default 7)
#   -k  default "2prong 3prong dots"; also O16 O17 O18 (one isotope; O17 only full)   -v  default "clean full"
#   -p  changes of the parameters P of make_configs.py
# Output: OUTDIR/<variant>/<kind>/mc_<kind>_<part>.root (MC events), prefilter_<kind>.root (pre-filter of all parts)
# The event filter with an impossible limit only switches off the unused reconstruction of the TPCReco event source.
# Environment: PER events per part (default 100), NSIG threshold of the pre-filter in sigma (default 2.8). Pre-filter: prefilter_scan, the same
# numbers as prefilter (all 67 branches compared) but faster.
# MAKE_CONFIGS another maker of the configurations, MC_BUILD another build (both for the MC v21, see ../v21).
# The seed of part i is SEED+i (O16, O17, O18: +1000, +2000, +3000): the clean and the full sample with the same part number start from the same seed.
HERE="$(cd "$(dirname "$0")" && pwd)"; source "${HERE}/../../shu_settings.sh"; setup_libraries; unset DISPLAY
NEV=1500; JOBS=7; KINDS="2prong 3prong dots"; VARIANTS="clean full"; SEED=82600; OUT="${OUTDIR}/mc/E826_110"; PAR=()
while getopts "n:j:k:v:s:o:p:h" opt; do
    case $opt in n) NEV="$OPTARG" ;; j) JOBS="$OPTARG" ;; k) KINDS="$OPTARG" ;; v) VARIANTS="$OPTARG" ;; s) SEED="$OPTARG" ;;
        o) OUT="$OPTARG" ;; p) read -ra PAR <<< "$OPTARG" ;; *) sed -n 2,11p "$0"; exit 1 ;; esac
done
MCB="${MC_BUILD:-/home/jovyan/HIgS_analysis/build_merge_geant}/bin/makeMCTrackTree"
PRE="${HERE}/../../prefilter/prefilter_scan"; NSIG="${NSIG:-2.8}"; CFG="$(readlink -f "${HERE}/tpcreco_config_mc.json")"
[ -x "$MCB" ] || die "no $MCB"; [ -x "$PRE" ] || die "no $PRE"
mkdir -p "$OUT/configs"; OUT="$(readlink -f "$OUT")"
python3 "${MAKE_CONFIGS:-${HERE}/make_configs.py}" "$OUT/configs" "${PAR[@]}" > /dev/null || die "make_configs.py"
PER=${PER:-100}; PARTS=$(( (NEV + PER - 1) / PER ))
one() {   # one VARIANT KIND PART
    local d="$OUT/$1/$2" p; p=$(printf %03d "$3"); mkdir -p "$d/log"; cd "$d" || return 1
    [ -s "log/pre_$p.root" ] && return 0      # finished part: start the same command again to resume
    local shift=0; case $2 in O16) shift=1000 ;; O17) shift=2000 ;; O18) shift=3000 ;; esac
    python3 - "$OUT/configs/mc_E826_$2_$1.json" "log/$p.json" $((SEED + shift + $3)) "mc_$2_$p.root" "$2" "$3" <<'PY'
import json, sys
c = json.load(open(sys.argv[1])); m = c["ModuleConfiguration"]
m["Generator"]["EventGenerator"]["RandomSeed"] = int(sys.argv[3]); m["EventFileExporter"]["FileName"] = sys.argv[4]
import os
p = json.load(open(os.path.join(os.path.dirname(sys.argv[1]), "parameters.json"))); states = p.get("states" + sys.argv[5], "")
if states:      # one narrow state per part; the low discrepancy sequence shares the parts by weight in any number of parts
    q = [[float(x) for x in t.split(":")] for t in states.split(",")]; u = ((int(sys.argv[6]) + 0.5) * 0.6180339887498949) % 1.0 * sum(x[2] for x in q)
    for e, w, k in q:
        if u < k: break
        u -= k
    m["Generator"]["EventGenerator"]["Beam"]["GammaEnergy"] = {"distribution": "EProviderGausBW", "parameters": {"meanE": p["energy"], "sigmaE": p["sigmaE"], "resonanceE": e, "resonanceWidth": w}}
json.dump(c, open(sys.argv[2], "w"), indent=2)
PY
    local n=$PER; [ $(( ($3 + 1) * PER )) -le "$NEV" ] || n=$(( NEV - $3 * PER ))
    "$MCB" "${HERE}/controller.json" --input.controllerConfigPath "$d/log/$p.json" --input.dataFile "log/tracktree_$p.root" \
        --input.readNEvents "$n" 2>&1 | head -c 100000000 > "log/mc_$p.log"
    grep -q "Processing rate" "log/mc_$p.log" || { echo "ERROR MC $1 $2 $p: $d/log/mc_$p.log"; return 1; }
    PREFILTER_SCAN="prefilterTree=${NSIG}:0.08:11" PREFILTER_SCAN_FULL=1 "$PRE" "log/pre_$p.part" --meta.configJson "$CFG" --input.dataFile "$d/mc_$2_$p.root" --eventFilter.enabled true --eventFilter.maxChargeLowerBound 1000000 --input.readNEvents -1 \
        > "log/pre_$p.log" 2>&1 || { echo "ERROR pre-filter $1 $2 $p: $d/log/pre_$p.log"; return 1; }
    mv "log/pre_$p.part" "log/pre_$p.root"
}
export -f one; export NSIG OUT HERE MCB PRE CFG PER NEV SEED
export OMP_NUM_THREADS=1 TF_NUM_INTRAOP_THREADS=1 TF_NUM_INTEROP_THREADS=1
START=$(date +%s)
for v in $VARIANTS; do for k in $KINDS; do for ((i = 0; i < PARTS; ++i)); do echo "$v $k $i"; done; done; done \
    | xargs -P "$JOBS" -L 1 bash -c 'one "$@"' _ || die "some parts failed"
for v in $VARIANTS; do for k in $KINDS; do
    d="$OUT/$v/$k"; parts=(); for ((i = 0; i < PARTS; ++i)); do parts+=("$d/log/pre_$(printf %03d $i).root"); done
    hadd -f "$d/prefilter_$k.root" "${parts[@]}" > "$d/log/hadd.log" 2>&1 || die "hadd, $d/log/hadd.log"
done; done
echo "done in $(( $(date +%s) - START )) s: $OUT"

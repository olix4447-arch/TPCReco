#!/bin/bash
# mc_generate.sh - generates Monte Carlo events with mcRunController (or makeMCTrackTree), split into parallel jobs.
#
# Usage: ./mc_generate.sh -c MODULE_CONFIG [-n EVENTS_PER_JOB] [-j JOBS] [-s FIRST_SEED] [-o OUTDIR]
#   -c MODULE_CONFIG  MC module configuration (e.g. montecarlo_E984_2prong_O16.json, ..._3prong_C12.json, ..._mixed.json)
#   -n                events per job (default 1000; keep it <= 10000: about 200 kB/event)
#   -j                number of jobs run in parallel (default 1), each with its own seed and output file
#   -s                RandomSeed of the first job (default 1000; job k uses FIRST_SEED+k)
#   -o                output directory (default OUTDIR/mc/<config name>)
# Output: <outdir>/<config name>_s<seed>.root with the trees TPCData (SimEvent + PEventTPC = digitized event)
#         and TPCRecoData (Track3D truth + EventInfo); log <outdir>/<config name>_s<seed>.log
# The RandomSeed seeds gRandom, used by all MC modules: the same seed gives the same events.
source "$(dirname "$0")/../shu_settings.sh"
CONFIG=""; NEV=1000; JOBS=1; SEED0=1000; ODIR=""
while getopts "c:n:j:s:o:h" opt; do
    case $opt in
        c) CONFIG="$(readlink -f "$OPTARG")" ;;
        n) NEV="$OPTARG" ;;
        j) JOBS="$OPTARG" ;;
        s) SEED0="$OPTARG" ;;
        o) ODIR="$OPTARG" ;;
        *) sed -n 2,14p "$0"; exit 1 ;;
    esac
done
[ -f "$CONFIG" ] || { sed -n 2,14p "$0"; exit 1; }
setup_libraries
unset DISPLAY
MCDIR="$(cd "$(dirname "$0")" && pwd)"
NAME=$(basename "${CONFIG}" .json)
ODIR="${ODIR:-${OUTDIR}/mc/${NAME}}"
mkdir -p "${ODIR}"

# the strip response file required by the TPCDigitizerSRC settings must exist
python3 - "${CONFIG}" <<'PYEOF' || die "strip response missing: run ./mc_setup.sh with the same sigmaXY/sigmaZ/peakingTime"
import json, os, sys
c = json.load(open(sys.argv[1]))
d = c["ModuleConfiguration"].get("TPCDigitizerSRC")
if d is None: sys.exit(0)
p = d["StripResponsePath"]
pat = "_T%gmm_L%gmm_P%gns.root" % (float(d["sigmaXY"]), float(d["sigmaZ"]), float(d["peakingTime"]))
ok = os.path.isdir(p) and any(f.endswith(pat) for f in os.listdir(p))
print(("strip response *%s in %s: %s" % (pat, p, "found" if ok else "MISSING")))
sys.exit(0 if ok else 1)
PYEOF

# mcRunController was removed from devel_AK on 2026-12-21; makeMCTrackTree takes the same arguments
MCBIN="${TPCRECO_BIN}/mcRunController"
[ -x "${MCBIN}" ] || MCBIN="${TPCRECO_BIN}/makeMCTrackTree"
[ -x "${MCBIN}" ] || die "no mcRunController or makeMCTrackTree in ${TPCRECO_BIN}"

PIDS=()
for k in $(seq 0 $((JOBS-1))); do
    SEED=$((SEED0+k))
    JOBCFG="${ODIR}/${NAME}_s${SEED}.json"
    OUTFILE="${NAME}_s${SEED}.root"
    python3 - "${CONFIG}" "${JOBCFG}" "${SEED}" "${OUTFILE}" <<'PYEOF'
import json, sys
src, out, seed, fname = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
c = json.load(open(src))
# the seed must be inside the EventGenerator node (GeneratorSetup reads it there; at the Generator level it is
# ignored and gRandom gets seed 0 = a different random sequence in every run)
gen = c["ModuleConfiguration"]["Generator"]
gen.pop("RandomSeed", None)
gen["EventGenerator"]["RandomSeed"] = seed
c["ModuleConfiguration"]["EventFileExporter"]["FileName"] = fname
json.dump(c, open(out, "w"), indent=2)
PYEOF
    LOG="${ODIR}/${NAME}_s${SEED}.log"
    # own output of makeMCTrackTree (trackTree); with the name of the MC file it would overwrite the MC events
    APPFILE="MCTrackTree_${OUTFILE}"
    echo "== job $k: seed ${SEED}, ${NEV} events -> ${ODIR}/${OUTFILE}"
    # log capped at 50 MB: a generator that keeps failing (e.g. wrong intermediate-state mass) retries
    # forever and prints one line per attempt
    ( cd "${ODIR}" && "${MCBIN}" "${MCDIR}/config_MC_E984_controller.json" \
        --input.controllerConfigPath "${JOBCFG}" --input.dataFile "${APPFILE}" --input.readNEvents "${NEV}" \
        2>&1 | head -c 50000000 > "${LOG}" ) &
    PIDS+=($!)
done
nBad=0
for k in "${!PIDS[@]}"; do
    wait "${PIDS[$k]}" || nBad=$((nBad+1))
    SEED=$((SEED0+k))
    f="${ODIR}/${NAME}_s${SEED}.root"
    if [ -s "$f" ] && grep -q "Processing rate" "${ODIR}/${NAME}_s${SEED}.log"; then
        echo "   job $k done: $f ($(du -h "$f" | cut -f1)), $(sed 's/\x1b\[[0-9;]*m//g' "${ODIR}/${NAME}_s${SEED}.log" | grep 'Processing rate')"
    else
        echo "   ERROR job $k: see ${ODIR}/${NAME}_s${SEED}.log"; tail -3 "${ODIR}/${NAME}_s${SEED}.log"; nBad=$((nBad+1))
    fi
done
exit "$nBad"

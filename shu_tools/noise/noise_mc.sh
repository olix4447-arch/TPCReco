#!/bin/bash
# noise_mc.sh - Monte Carlo events with electronic noise and crosstalk (TPCNoiseSimulator after the digitizer).
# Makes <config>_noise_<model>.json from an MC configuration of ../mc and runs ../mc/mc_generate.sh with it.
#
# Usage: ./noise_mc.sh -c MC_CONFIG -p NOISE_PROFILE [-m MODEL] [-P RECO_PROFILE] [-o "KEY=VALUE ..."]
#                      [-n EVENTS_PER_JOB] [-j JOBS] [-s FIRST_SEED] [-d OUTDIR]
#   -c   MC configuration (e.g. ../mc/montecarlo_E984_2prong_O16.json)
#   -p   noise profile from noise_profile.sh (PROFILE.root)
#   -m   overlay (model C, default) | spectral (model B) | parametric (model A)
#   -P   reconstruction profile: its pedestal.* cells are used (the pedestal options of tpcReco do nothing
#        on MC files, the module applies the event pedestal); default = cells of the noise profile
#   -o   other module settings, e.g. -o "EnableCrosstalk=false NoiseScale=1.1 OverlayMode=event"
#        (EnableThermalNoise, EnableFPNNoise, EnableCrosstalk, EnableSaturation, NoiseScale, CrosstalkScale,
#         OverlayMode=block|asad|event, Quantization)
#   -n/-j/-s/-d  as in mc_generate.sh (events per job, parallel jobs, first seed, output directory)
# Output: as mc_generate.sh, <outdir>/<config>_noise_<model>_s<seed>.root (about 3 MB/event: every strip and
#         time cell is filled, as for data)
source "$(dirname "$0")/../shu_settings.sh"
CONFIG=""; PROFILE=""; MODEL=overlay; RPROF=""; OPTS=""; NEV=1000; JOBS=1; SEED=1000; ODIR=""
while getopts "c:p:m:P:o:n:j:s:d:h" opt; do
    case $opt in
        c) CONFIG="$(readlink -f "$OPTARG")" ;;
        p) PROFILE="$(readlink -f "$OPTARG")" ;;
        m) MODEL="$OPTARG" ;;
        P) RPROF="$OPTARG" ;;
        o) OPTS="$OPTARG" ;;
        n) NEV="$OPTARG" ;;
        j) JOBS="$OPTARG" ;;
        s) SEED="$OPTARG" ;;
        d) ODIR="$OPTARG" ;;
        *) sed -n 2,19p "$0"; exit 1 ;;
    esac
done
[ -f "$CONFIG" ] && [ -f "$PROFILE" ] || { sed -n 2,19p "$0"; exit 1; }
case "$MODEL" in overlay|spectral|parametric) ;; *) die "model: overlay, spectral or parametric" ;; esac
CELLS=""
if [ -n "$RPROF" ]; then
    load_profile "$RPROF" || die "profile $RPROF"
    for i in "${!PROFILE_OPTS[@]}"; do
        case "${PROFILE_OPTS[$i]}" in
            --pedestal.minPedestalCell) CELLS+=" MinPedestalCell=${PROFILE_OPTS[$((i+1))]}" ;;
            --pedestal.maxPedestalCell) CELLS+=" MaxPedestalCell=${PROFILE_OPTS[$((i+1))]}" ;;
            --pedestal.minSignalCell)   CELLS+=" MinSignalCell=${PROFILE_OPTS[$((i+1))]}" ;;
            --pedestal.maxSignalCell)   CELLS+=" MaxSignalCell=${PROFILE_OPTS[$((i+1))]}" ;;
        esac
    done
fi
NAME="$(basename "$CONFIG" .json)_noise_${MODEL}"
OUTCFG="$(dirname "$CONFIG")/${NAME}.json"
[ -n "$ODIR" ] && { mkdir -p "$ODIR"; OUTCFG="${ODIR}/${NAME}.json"; }
python3 - "$CONFIG" "$OUTCFG" "$PROFILE" "$MODEL" "$OPTS $CELLS" <<'PYEOF' || die "configuration"
import json, sys
src, out, profile, model, opts = sys.argv[1:6]
c = json.load(open(src))
seq = c["ModuleSequence"]
if "TPCNoiseSimulator" in seq:
    seq.remove("TPCNoiseSimulator")
dig = [m for m in ("TPCDigitizerSRC", "TPCDigitizerRandom") if m in seq]
if not dig:
    sys.exit("no digitizer module in " + src)
seq.insert(seq.index(dig[0]) + 1, "TPCNoiseSimulator")
cfg = {"NoiseProfile": profile, "Model": model, "OverlayMode": "asad", "EnableThermalNoise": True, "EnableFPNNoise": True,
       "EnableCrosstalk": True, "EnableSaturation": True, "NoiseScale": 1.0, "CrosstalkScale": 1.0}
for kv in opts.split():
    k, _, v = kv.partition("=")
    if v.lower() in ("true", "false"):
        cfg[k] = v.lower() == "true"
    else:
        try:
            cfg[k] = int(v) if v.lstrip("-").isdigit() else float(v)
        except ValueError:
            cfg[k] = v
c["ModuleConfiguration"]["TPCNoiseSimulator"] = cfg
json.dump(c, open(out, "w"), indent=2)
print("MC configuration with noise:", out)
print("  TPCNoiseSimulator:", json.dumps(cfg))
PYEOF
ARGS=(-c "$OUTCFG" -n "$NEV" -j "$JOBS" -s "$SEED")
[ -n "$ODIR" ] && ARGS+=(-o "$ODIR")
"$(dirname "$0")/../mc/mc_generate.sh" "${ARGS[@]}"

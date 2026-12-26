#!/bin/bash
# mc_reconstruct.sh - reconstructs Monte Carlo files with tpcReco using the profiles of reco_profiles.conf
# and compares every algorithm with the MC truth (mc_compare_truth.py).
#
# Usage: ./mc_reconstruct.sh -i "MC_FILE[ MC_FILE2 ...]" [-P PROFILE[,PROFILE2,...]] [-o OUTDIR] [-s SEED]
#   -i   MC files of mc_generate.sh (quoted list or glob)
#   -P   profiles (default: standard,shu,hybrid); the pedestal options do nothing on MC (pedestal_subtracted=1)
#   -s   seed of the shu/hybrid dithering (default 12345)
# Output per MC file: <outdir>/<mc name>/<profile>.root (trackTree, shuTree, TPCRecoData) and
#         <outdir>/<mc name>/compare.root + compare.txt (residuals reco - truth)
source "$(dirname "$0")/../shu_settings.sh"
INPUTS=""; PROFILES="standard,shu,hybrid"; ODIR=""
while getopts "i:P:o:s:h" opt; do
    case $opt in
        i) INPUTS="$OPTARG" ;;
        P) PROFILES="$OPTARG" ;;
        o) ODIR="$OPTARG" ;;
        s) SEED="$OPTARG" ;;
        *) sed -n 2,11p "$0"; exit 1 ;;
    esac
done
[ -n "$INPUTS" ] || { sed -n 2,11p "$0"; exit 1; }
setup_libraries
unset DISPLAY
MCDIR="$(cd "$(dirname "$0")" && pwd)"
ODIR="${ODIR:-${OUTDIR}/mc/reco}"
mkdir -p "${ODIR}"
RUN_JSON=$(run_json_path "${RUNID}")
RECO_CFG="${ODIR}/tpcreco_config_${RUNID}.json"
make_reco_config "${RUN_JSON}" "${RECO_CFG}" >/dev/null || die "configuration from ${RUN_JSON}"
SHUCONFIG="${ODIR}/shuAnalysis_config_seed${SEED}.json"
make_shu_config "${SEED}" "${SHUCONFIG}" false || die "shu parameters"
IFS=',' read -r -a PLIST <<< "$PROFILES"

for MC in ${INPUTS}; do
    MC="$(readlink -f "$MC")"
    [ -f "$MC" ] || die "missing $MC"
    NAME=$(basename "$MC" .root)
    D="${ODIR}/${NAME}"; mkdir -p "$D"
    RECOS=(); LABELS=()
    for P in "${PLIST[@]}"; do
        load_profile "$P" || exit 1
        OPTS=("${PROFILE_OPTS[@]}")
        has_opt --reconstruction.algorithm "${OPTS[@]}" || OPTS+=(--reconstruction.algorithm "${PROFILE_ALGO}")
        uses_shu "${PROFILE_ALGO}" && ! has_opt --reconstruction.shuConfigFile "${OPTS[@]}" && OPTS+=(--reconstruction.shuConfigFile "${SHUCONFIG}")
        W="${D}/work_${P}"; rm -rf "$W"; mkdir -p "$W"
        echo "== ${NAME}: profile ${P} (${PROFILE_ALGO})"
        ( cd "$W" && "${TPCRECO_BIN}/tpcReco" --meta.configJson "${RECO_CFG}" --input.dataFile "$MC" \
            "${OPTS[@]}" --output.recoTree true ) > "${D}/${P}.log" 2>&1
        OUT=$(ls "$W"/*.root 2>/dev/null | grep -v debug_histos | head -1)
        [ -n "$OUT" ] || { echo "ERROR: tpcReco ${P}, see ${D}/${P}.log"; tail -5 "${D}/${P}.log"; exit 1; }
        mv "$OUT" "${D}/${P}.root"; rm -rf "$W"
        sed 's/\x1b\[[0-9;]*m//g' "${D}/${P}.log" | grep "Processing rate" | sed 's/^/   /'
        RECOS+=("${D}/${P}.root"); LABELS+=("$P")
    done
    LD_LIBRARY_PATH="${TPCRECO_BUILD}/lib:${LD_LIBRARY_PATH}" TPCRECO_LIB="${TPCRECO_BUILD}/lib" python3 "${MCDIR}/mc_compare_truth.py" --mc "$MC" --reco "${RECOS[@]}" \
        --labels "${LABELS[@]}" --out "${D}/compare.root" | tee "${D}/compare.txt"
done

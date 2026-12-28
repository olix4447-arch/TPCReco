#!/bin/bash
# wybrane.sh - work with the selected events only (strict, loose, uncertain). The full raw data are not read.
# Usage: bash wybrane.sh reco strict|loose|uncertain [tpcReco|shu]      reconstruction in 6 processes, result: wyniki/NAME_ALGORITHM/;  event display: webgui.sh
A="$(cd "$(dirname "$0")" && pwd)"; B="$(dirname "$A")"; mode=$1; set_=$2; alg=$3
G=$(ls "$A/graw/$set_"/CoBo0_AsAd[0-3]_*.graw 2>/dev/null | paste -sd,); [ -n "$set_" ] && [ -n "$G" ] || { sed -n 2,3p "$0"; exit 1; }
source "$B/shu_tools/shu_settings.sh"; setup_libraries; unset DISPLAY; export OMP_NUM_THREADS=1
M="$B/build_merge_geant"; CLEAN=(--hitFilter.recoClusterThreshold 100 --hitFilter.recoClusterDeltaStrips 1 --hitFilter.recoClusterDeltaTimeCells 3 --reconstruction.cleanClusterThreshold 0.3 --reconstruction.cleanClusterEmptyBinThreshold 100)
[ -n "$alg" ] || { [ "$mode" = reco ] && alg=tpcReco || alg=prefilter; }
case $alg in
    tpcReco) O=(--reconstruction.algorithm standard "${CLEAN[@]}") ;;
    shu) O=(--reconstruction.algorithm shu --reconstruction.shuConfigFile shuAnalysis_config_reproducible.json) ;;
    prefilter) M="$B/build_prefilter"; O=(--reconstruction.algorithm prefilter --reconstruction.shuConfigFile "$B/shu_tools/prefilter/shuAnalysis_config_nSigma2.6.json") ;;
    *) echo "unknown algorithm $alg"; exit 1 ;; esac
IN=(--meta.configJson "$A/config/config.json" --input.dataFile "$G" --input.singleAsadGrawFile true)
if [ "$mode" = reco ]; then
    [ "$alg" != prefilter ] || { echo "the pre-filter results are already in tabele/$set_.root"; exit 1; }
    R="$A/wyniki/${set_}_$alg"; [ ! -e "$R" ] || { echo "exists already: $R"; exit 1; }; mkdir -p "$R"; cd "$R"; grep -v '^#' "$A/listy/$set_.txt" | split -n r/6 -d --additional-suffix=.txt - part_
    for l in part_*.txt; do d="$R/${l%.txt}"; mkdir "$d"; ( cd "$d" && HOME="$M/home" "$M/bin/tpcReco" "${IN[@]}" --input.eventList "$R/$l" --input.eventListDataPath "$A/graw/$set_" "${O[@]}" > log.txt 2>&1 || echo "ERROR, see $d/log.txt" ) & done; wait; ls "$R"/part_*/*.root
else sed -n 2,3p "$0"; exit 1; fi

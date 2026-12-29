#!/bin/bash
# old_algorithms.sh - shu and the standard tpcReco (options as in shuanalys/skrypty) on the ROOT files of MC v4 (v4root/)
T="$(dirname "$(dirname "$(readlink -f "$0")")")"
B="$(dirname "$T")"
source "$B/shu_tools/shu_settings.sh"
setup_libraries
unset DISPLAY
export OMP_NUM_THREADS=1
M="$B/build_merge_geant"
run() {
    local d="$T/v4root/$1/$2_$3"
    [ -e "$d" ] && return
    mkdir -p "$d"
    cd "$d" && HOME="$M/home" nice "$M/bin/tpcReco" --meta.configJson "$B/shu_tools/mc/e826/tpcreco_config_mc.json" --input.dataFile "$T/v4root/$1/v4_$1_$3.root" "${@:4}" >log.txt 2>&1 || echo "ERROR $d/log.txt"
}
for i in 0 1; do
    for s in O16 3prong; do run $s shu $i --reconstruction.algorithm shu --reconstruction.shuConfigFile shuAnalysis_config_reproducible.json & done
done
wait
for i in 0 1; do
    for s in O16 3prong; do run $s reco $i --reconstruction.algorithm standard --hitFilter.recoClusterThreshold 100 --hitFilter.recoClusterDeltaStrips 1 --hitFilter.recoClusterDeltaTimeCells 3 --reconstruction.cleanClusterThreshold 0.3 --reconstruction.cleanClusterEmptyBinThreshold 100 & done
done
wait
ls -la "$T"/v4root/*/{shu,reco}_*/*.root

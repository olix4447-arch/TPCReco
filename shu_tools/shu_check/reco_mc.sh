#!/bin/bash
# reco_mc.sh geant|srim - standard tpcReco (reconstruction.algorithm = standard, CLEAN options as in wybrane.sh) on this MC; output: geant|srim/reco/KIND/NNN/
H="$(cd "$(dirname "$0")" && pwd)"; S="$(dirname "$H")/MC_nowe"; B="$(dirname "$(dirname "$S")")"; D="$S/$1"; [ -d "$D/full" ] || { sed -n 2p "$0"; exit 1; }
source "$B/shu_tools/shu_settings.sh"; setup_libraries; unset DISPLAY; export OMP_NUM_THREADS=1; M="$B/build_merge_geant"; export M B D
for k in O16 3prong; do for f in "$D/full/$k"/mc_${k}_*.root; do n=${f##*_}; echo "$k ${n%.root}"; done; done | xargs -P 6 -L 1 bash -c 'd="$D/reco/$0/$1"; [ -e "$d" ] && exit; mkdir -p "$d"; cd "$d" && HOME="$M/home" "$M/bin/tpcReco" --meta.configJson "$B/shu_tools/mc/e826/tpcreco_config_mc.json" --input.dataFile "$D/full/$0/mc_$0_$1.root" --reconstruction.algorithm standard --hitFilter.recoClusterThreshold 100 --hitFilter.recoClusterDeltaStrips 1 --hitFilter.recoClusterDeltaTimeCells 3 --reconstruction.cleanClusterThreshold 0.3 --reconstruction.cleanClusterEmptyBinThreshold 100 > log.txt 2>&1 || echo "ERROR, see $d/log.txt"'
echo "$1: $(ls "$D"/reco/*/*/*.root | wc -l) reco files"

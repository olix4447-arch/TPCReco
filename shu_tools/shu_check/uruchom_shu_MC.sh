#!/bin/bash
# uruchom_shu_MC.sh KIND NFILES - the same shuAnalysis on the MC of 8.26 MeV with strip saturation (O16, 3prong = 12C, O17, O18), 100 events a file, 5 processes; output: MC/KIND/NNN/
S="$(cd "$(dirname "$0")/.." && pwd)"; B="$(dirname "$S")"; k="$1"; n="${2:-10}"; I="$B/shu_output/mc/E826_110_5k_strip_saturation/full/$k"; [ -d "$I" ] || { sed -n 2p "$0"; exit 1; }
source "$B/shu_tools/shu_settings.sh"; setup_libraries; unset DISPLAY; export OMP_NUM_THREADS=1; M="$B/build_merge_geant"; export M B S k I; mkdir -p "$S/MC/$k"
seq -f %03g 0 $((n-1)) | xargs -P 5 -I{} bash -c 'd="$S/MC/$k/{}"; [ -e "$d" ] && exit; mkdir "$d"; cd "$d" && HOME="$M/home" "$M/bin/tpcReco" --meta.configJson "$B/shu_tools/mc/e826/tpcreco_config_mc.json" --input.dataFile "$I/mc_${k}_{}.root" --reconstruction.algorithm shu --reconstruction.shuConfigFile shuAnalysis_config_reproducible.json > log.txt 2>&1 || echo "ERROR, see $d/log.txt"'
echo "$k: $(ls "$S/MC/$k"/*/*.root | wc -l) files"

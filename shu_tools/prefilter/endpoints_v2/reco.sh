#!/bin/bash
# reco.sh KIND PART NAME OPTIONS...   standard/shu reconstruction of one MC file (merge_AK build)
S=/tmp/claude-1000/s/904059808132/scratchpad/algo; B=/home/jovyan/HIgS_analysis; AK=$B/build_merge_geant; k=$1 p=$2 n=$3; shift 3
source $B/shu_tools/shu_settings.sh; setup_libraries; unset DISPLAY; export OMP_NUM_THREADS=1 HOME=$AK/home
o=$S/reco/$n/${k}_$p.root; [ -s $o ] && exit; w=$S/work/$n.$k.$p; mkdir -p $w $S/reco/$n; cd $w
$AK/bin/tpcReco --meta.configJson $B/shu_tools/mc/e826/tpcreco_config_mc.json --input.dataFile $B/shu_output/mc/E826_110_20k_tuned/full/$k/mc_${k}_$p.root "$@" > log 2>&1 && mv mc_${k}_$p.root $o || echo "ERROR $w"

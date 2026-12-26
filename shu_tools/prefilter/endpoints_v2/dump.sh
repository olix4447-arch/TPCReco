#!/bin/bash
# dump.sh NAME ID,ID,...  raw maps of the listed events in maps2/NAME.root
S=/tmp/claude-1000/s/904059808132/scratchpad/algo; B=/home/jovyan/HIgS_analysis; cd $S; source $B/shu_tools/shu_settings.sh; setup_libraries; unset DISPLAY; export RUNID=20260820223504 DATADIR=/home/jovyan/HIgS_2026/E826_110 OMP_NUM_THREADS=1
k=${1%_*}; [ $k = second ] && export RUNID=20260826222313; if [ $k = data -o $k = second ]; then O=(--meta.configJson $B/shu_output/16O_12C_cuts/webgui/config.json --input.dataFile "$(chunk_files 0)" --input.singleAsadGrawFile true); else O=(--meta.configJson $B/shu_tools/mc/e826/tpcreco_config_mc.json --input.dataFile $B/shu_output/mc/E826_110_20k_tuned/full/$k/mc_${k}_000.root); fi
HOME=$B/build_merge_geant/home DUMP_EVENTS=$2 $B/shu_tools/prefilter/dump_maps maps2/$1.part "${O[@]}" --reconstruction.enabled false > maps2/$1.log 2>&1 && mv maps2/$1.part maps2/$1.root

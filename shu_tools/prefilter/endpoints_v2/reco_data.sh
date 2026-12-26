#!/bin/bash
# reco_data.sh NAME PART OPTIONS...  reconstruction of the dumped data events of batch PART
S=/tmp/claude-1000/s/904059808132/scratchpad/algo; B=/home/jovyan/HIgS_analysis; AK=$B/build_merge_geant; n=$1 p=$2; shift 2
source $B/shu_tools/shu_settings.sh; setup_libraries; unset DISPLAY; export OMP_NUM_THREADS=1 RUNID=20260820223504 DATADIR=/home/jovyan/HIgS_2026/E826_110; F=$(chunk_files 0); export HOME=$AK/home
w=$S/work/data.$n.$p; mkdir -p $w $S/reco/$n; cd $w; grep "^data_$p " $S/dump.txt | cut -d' ' -f2 | tr , '\n' | awk '{print "20260820223504,"$1","$1}' > list.txt
$AK/bin/tpcReco --meta.configJson $B/shu_output/16O_12C_cuts/webgui/config.json --input.dataFile "$F" --input.singleAsadGrawFile true --input.eventList $w/list.txt "$@" > log 2>&1 && mv TrackTree_*.root $S/reco/$n/data_$p.root 2>/dev/null || { ls $w; tail -3 log; }

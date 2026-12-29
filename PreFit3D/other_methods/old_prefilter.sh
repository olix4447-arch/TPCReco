#!/bin/bash
# old_prefilter.sh - the pre-filter (2.6 sigma, third plane 7 mm, exactly as for the data and the MC) on the ROOT files of MC v4
T="$(dirname "$(dirname "$(readlink -f "$0")")")"
B="$(dirname "$T")"
P="$B/shu_tools/prefilter"
source "$B/shu_tools/shu_settings.sh"
setup_libraries
unset DISPLAY
export OMP_NUM_THREADS=1 PREFILTER_HULL="$B/shuanalys/MC_nowe/geant/active_area.txt"
for s in O16 3prong; do (
    D="$T/v4root/$s/prefilter"
    mkdir -p "$D"
    : >"$D/files.txt"
    for i in 0 1; do
        PREFILTER_SCAN="prefilterTree=2.6:0.08:11" PREFILTER_SCAN_FULL=1 nice "$P/prefilter_scan" "$D/pre_$i.root" --meta.configJson "$B/shu_tools/mc/e826/tpcreco_config_mc.json" --input.dataFile "$T/v4root/$s/v4_${s}_$i.root" --eventFilter.enabled true --eventFilter.maxChargeLowerBound 1000000 --input.readNEvents -1 >"$D/pre_$i.log" 2>&1 || echo "ERROR $D/pre_$i.log"
        echo "16 $i $D/pre_$i.root" >>"$D/files.txt"
    done
    nice python3 "$P/prefilter_compare.py" --prefilter-only --third-plane 7 --list "$D/files.txt" "$D/all_events" --jobs 1 --title "MC v4 $s" >"$D/all_events.log" 2>&1 || tail -3 "$D/all_events.log"
    ls -la "$D/all_events/prefilter.root"
) & done
wait

#!/bin/bash
# uruchom_shu.sh SET - shuAnalysis (tpcReco, reconstruction.algorithm = shu) for the selected events of 8.26 MeV: strict, loose or uncertain
# 5 processes; output: dane/SET/part_NN/*.root with the shuTree (one entry per event), dane/SET/part_NN/log.txt
S="$(cd "$(dirname "$0")/.." && pwd)"; B="$(dirname "$S")"; A="$B/analiza_wybrane"; set_="$1"; [ -s "$A/listy/$set_.txt" ] || { sed -n 2,3p "$0"; exit 1; }
source "$B/shu_tools/shu_settings.sh"; setup_libraries; unset DISPLAY; export OMP_NUM_THREADS=1; M="$B/build_merge_geant"; R="$S/dane/$set_"; [ ! -e "$R" ] || { echo "exists already: $R"; exit 1; }; mkdir -p "$R"; cd "$R"
G=$(ls "$A/graw/$set_"/CoBo0_AsAd[0-3]_*.graw | paste -sd,); grep -v '^#' "$A/listy/$set_.txt" | split -n r/5 -d --additional-suffix=.txt - part_
for l in part_*.txt; do d="$R/${l%.txt}"; mkdir "$d"; ( cd "$d" && HOME="$M/home" "$M/bin/tpcReco" --meta.configJson "$A/config/config.json" --input.dataFile "$G" --input.singleAsadGrawFile true --input.eventList "$R/$l" --input.eventListDataPath "$A/graw/$set_" --reconstruction.algorithm shu --reconstruction.shuConfigFile shuAnalysis_config_reproducible.json > log.txt 2>&1 || echo "ERROR, see $d/log.txt" ) & done; wait
grep -ah "listed events found\|with a reconstructed" part_*/log.txt | sed 's/\x1b\[[0-9;]*m//g' | sed 's/.*part_/part_/'

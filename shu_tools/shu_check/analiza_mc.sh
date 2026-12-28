#!/bin/bash
# analiza_mc.sh geant|srim - the analysis of the data for this MC: pre-filter with the third plane, beam cuts (in_beam.pkl), then shu of tpcReco (original constants). Run after uruchom_mc.sh
H="$(cd "$(dirname "$0")" && pwd)"; S="$(dirname "$H")/MC_nowe"; B="$(dirname "$(dirname "$S")")"; r="$1"; D="$S/$r"; [ -d "$D/full" ] || { sed -n 2p "$0"; exit 1; }
bash "$B/shu_tools/mc/e826/analyse_mc.sh" -o "$D" -v full -k "O16 3prong" || exit 1
( cd "$B/shu_tools/report" && python3 -c 'import sys; d=sys.argv[1]; sys.argv=["x","/dev/null","/tmp/x"]; src=open("strip_mc_eval.py").read().split("def T(")[0].replace("os.path.abspath(__file__)","os.path.abspath(\"strip_mc_eval.py\")"); exec(src); print({k:len(v["endpointDist3D"]) for k,v in read(d).items()}, "events in the beam")' "$D" )
source "$B/shu_tools/shu_settings.sh"; setup_libraries; unset DISPLAY; export OMP_NUM_THREADS=1; M="$B/build_merge_geant"; export M B D
for k in O16 3prong; do for f in "$D/full/$k"/mc_${k}_*.root; do n=${f##*_}; echo "$k ${n%.root}"; done; done | xargs -P 6 -L 1 bash -c 'd="$D/shu/$0/$1"; [ -e "$d" ] && exit; mkdir -p "$d"; cd "$d" && HOME="$M/home" "$M/bin/tpcReco" --meta.configJson "$B/shu_tools/mc/e826/tpcreco_config_mc.json" --input.dataFile "$D/full/$0/mc_$0_$1.root" --reconstruction.algorithm shu --reconstruction.shuConfigFile shuAnalysis_config_reproducible.json > log.txt 2>&1 || echo "ERROR, see $d/log.txt"'
echo "$r: $(ls "$D"/shu/*/*/*.root | wc -l) shu files"

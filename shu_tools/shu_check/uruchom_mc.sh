#!/bin/bash
# uruchom_mc.sh geant|srim [EVENTS] [PROCESSES] - MC of 8.26 MeV, 16O and 12C, at the MEASURED gas (110.9 mbar, 297.08 K); ranges of Geant4 or of the SRIM tables; the other parameters as in E826_110_5k_strip_saturation
H="$(cd "$(dirname "$0")" && pwd)"; S="$(dirname "$H")/MC_nowe"; B="$(dirname "$(dirname "$S")")"; r="$1"; [ "$r" = geant ] || [ "$r" = srim ] || { sed -n 2p "$0"; exit 1; }
P=$(python3 -c 'import json,sys; p=json.load(open(sys.argv[1])); p.update(pressure=0.11089, temperature=297.08); print(" ".join("%s=%s"%(k,v) for k,v in p.items() if v!=""))' "$B/shu_output/mc/E826_110_5k_strip_saturation/configs/parameters.json")
export MAKE_CONFIGS="$H/make_configs_ranges.py" MC_BUILD="$B/build_strip_saturation" NSIG=2.6; [ "$r" = srim ] && export RANGES=SRIM
exec bash "$B/shu_tools/mc/e826/run_mc.sh" -n "${2:-1000}" -j "${3:-3}" -k "O16 3prong" -v full -o "$S/$r" -p "$P"

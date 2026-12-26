#!/bin/bash
# run_scan.sh - prefilter_scan (many denoising settings) on MC files or on data chunks, in parallel.
# The event filter (impossible limit) only switches off the reconstruction that the TPCReco event source runs for every event; results are identical.
# Usage: SCAN="NAME=nSigma:fraction:first[:connect],..." ./run_scan.sh mc MC_DIR OUTDIR EVENTS_PER_FILE FILES_PER_KIND "KINDS" [JOBS]
#        SCAN=... ./run_scan.sh data LIST OUTDIR EVENTS [JOBS]        LIST: lines "RUN CHUNK"; EVENTS -1 = all
PDIR="$(cd "$(dirname "$0")" && pwd)"; source "${PDIR}/../shu_settings.sh"; setup_libraries; unset DISPLAY
[ -x "$PDIR/prefilter_scan" ] || "$PDIR/build_scan.sh"
export PREFILTER_SCAN="$SCAN" PDIR; mode=$1; in="$(readlink -f "$2")"; mkdir -p "$3"; out="$(readlink -f "$3")"; [ -n "$SCAN" ] || die "SCAN is empty"
if [ "$mode" = mc ]; then
    for k in $6; do ls "$in/full/$k"/mc_*.root | head -"$5"; done | xargs -P "${7:-8}" -I{} bash -c 'b=$(basename {} .root); [ -s "'"$out"'/$b.root" ] || { "$PDIR/prefilter_scan" "'"$out"'/$b.part" --meta.configJson "$PDIR/../mc/e826/tpcreco_config_mc.json" --input.dataFile {} --eventFilter.enabled true --eventFilter.maxChargeLowerBound 1000000 --input.readNEvents '"$4"' > "'"$out"'/$b.log" 2>&1 && mv "'"$out"'/$b.part" "'"$out"'/$b.root" || echo "ERROR $b"; }'
else
    export EV=$4 out
    one() { run=$1; c=$2; [ -s "$out/$run-$c.root" ] && return; cfg="${OUTDIR}/runs_E826/$run/prefilter_C$c/config_prefilter.json"; [ -s "$cfg" ] || cfg="${cfg%/*}/tpcreco_config.json"
        files=$(DATADIR=/home/jovyan/HIgS_2026/E826_110 RUNID=$run chunk_files "$c"); [ -n "$files" ] || { echo "ERROR no files $run $c"; return; }
        "$PDIR/prefilter_scan" "$out/$run-$c.part" --meta.configJson "$cfg" --input.dataFile "$files" --input.singleAsadGrawFile true --eventFilter.enabled true --eventFilter.maxChargeLowerBound 1000000 --input.readNEvents "$EV" > "$out/$run-$c.log" 2>&1 && mv "$out/$run-$c.part" "$out/$run-$c.root" || echo "ERROR $run $c"; }
    export -f one chunk_files; export OUTDIR TPCRECO_BIN MS; xargs -P "${5:-8}" -L 1 bash -c 'one "$@"' _ < "$in"
fi
echo "scan done: $out"

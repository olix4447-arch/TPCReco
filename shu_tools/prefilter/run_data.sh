#!/bin/bash
# run_data.sh - pre-filter of all data chunks with other settings (no tpcReco), then the list for prefilter_only.sh.
# Usage: NSIG=2.6 ./run_data.sh OUTDIR [JOBS] [EVENTS]      (finished parts are skipped: start again to resume)
# Output: OUTDIR/<RUN>-<CHUNK>.root (prefilterTree), OUTDIR/files.txt. Every chunk is read by several processes (parts of 1000 events).
# The event filter with an impossible limit only switches off the unused reconstruction of the TPCReco event source.
PDIR="$(cd "$(dirname "$0")" && pwd)"; : "${DATADIR:=/home/jovyan/HIgS_2026/E826_110}"; source "${PDIR}/../shu_settings.sh"; setup_libraries; unset DISPLAY
[ -n "$NSIG" ] || die "NSIG is not set"; export PREFILTER_SCAN="prefilterTree=${NSIG}:0.08:11" PREFILTER_SCAN_FULL=1
mkdir -p "$1/parts"; OUT="$(readlink -f "$1")"; JOBS=${2:-8}; EV=${3:--1}; LIST="${OUTDIR}/all_E826_110/files.txt"
export PDIR OUT EV OUTDIR DATADIR TPCRECO_BIN MS; export -f chunk_files
one() {   # RUN CHUNK PART NPARTS
    local o="$OUT/parts/$1-$2_$(printf %02d "$3").root" cfg="${OUTDIR}/runs_E826/$1/prefilter_C$2/config_prefilter.json"; [ -s "$o" ] && return
    [ -s "$cfg" ] || cfg="${cfg%/*}/tpcreco_config.json"
    local f; f=$(RUNID=$1 chunk_files "$2"); [ -n "$f" ] || { echo "ERROR no files $1 $2"; return 1; }
    PREFILTER_PART="$3/$4" "$PDIR/prefilter_scan" "$o.part" --meta.configJson "$cfg" --input.dataFile "$f" --input.singleAsadGrawFile true --input.readNEvents "$EV" \
        --eventFilter.enabled true --eventFilter.maxChargeLowerBound 1000000 > "${o%.root}.log" 2>&1 && mv "$o.part" "$o" && tail -c 20000 "${o%.root}.log" > "${o%.root}.end" && \rm -f "${o%.root}.log" || { echo "ERROR $1 $2 part $3"; return 1; }
}
export -f one
python3 - "$LIST" "$EV" <<'PY' > "$OUT/jobs.txt" || die "job list"
import sys, uproot
for l in open(sys.argv[1]):
    r, c, f = l.split()[:3]; n = uproot.open(f)["prefilterTree"].num_entries; k = 1 if int(sys.argv[2]) > 0 else (n + 999) // 1000
    for i in range(k): print(r, c, i, k)
PY
xargs -P "$JOBS" -L 1 bash -c 'one "$@"' _ < "$OUT/jobs.txt" || die "some parts failed: start again"
: > "$OUT/files.txt.part"
while read -r r c; do hadd -f "$OUT/$r-$c.root" "$OUT/parts/$r-${c}"_*.root > "$OUT/hadd.log" 2>&1 || die "hadd $r $c"; echo "$r $c $OUT/$r-$c.root" >> "$OUT/files.txt.part"; done < <(awk '{print $1, $2}' "$OUT/jobs.txt" | uniq)
mv "$OUT/files.txt.part" "$OUT/files.txt"; echo "done: $(wc -l < "$OUT/files.txt") chunks in $OUT"

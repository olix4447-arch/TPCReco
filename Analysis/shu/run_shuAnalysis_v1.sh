#!/bin/bash
# ============================================================
# shuAnalysis VERSION 1 (minimal port, executable "shuAnalysis")
# Adapted from shuAnalysis_E984_25MHz_110mbar_1470V.sh. Changes:
#   - executables of the current TPCReco: TPCRECO_BIN (default: ./bin, the install directory)
#   - grawls option --directory (the old script used --dir)
#   - new: -s SEED (reproducible dithering), -C CONFIG, -D DATADIR
# Output: BATCH_E${ENERGY}_${RUNID}_..._C${CHUNK}.root with the TTree "tree" (unchanged format)
# ============================================================

ENERGY=984
SAMPLING=25
PRESSURE=110
DRIFT=1470
MS=2000      # time separation of the GRAW files of one chunk [ms] (grawls)
SEP=,        # separator used by grawls

usage() {
    echo "Usage: $0 -r RUNID -c CHUNKS [-g] [-d DRAW] [-s SEED] [-C CONFIG] [-D DATADIR]"
    echo "  -r RUNID    Date and time as YYYYMMDDHHMMSS"
    echo "  -c CHUNKS   Comma-separated list of chunks (e.g., 0,1,2,3)"
    echo "  -g          Run grawls only (skip shuAnalysis)"
    echo "  -d DRAW     Draw flag for shuAnalysis (0 or 1, default: 0)"
    echo "  -s SEED     TRandom3 seed of the point dithering (default: time(NULL), as in the original)"
    echo "  -C CONFIG   shuAnalysis JSON config (old flat format or a TPCReco run config)"
    echo "  -D DATADIR  directory with the GRAW files"
    echo "Environment: TPCRECO_BIN = directory with shuAnalysis and grawls (default: ./bin)"
    exit 1
}

RUN_GRAWLS=0
DRAW=0
SEED=""
CONFIG="../../../config/config_${SAMPLING}Mhz_${PRESSURE}mbar_${DRIFT}V.json"
DATADIR="/home/moliwier/TPCReco/data/HIGS2026_E984"

while getopts "r:c:gd:s:C:D:h" opt; do
    case $opt in
        r) RUNID="$OPTARG" ;;
        c) CHUNKS_INPUT="$OPTARG" ;;
        g) RUN_GRAWLS=1 ;;
        d) DRAW="$OPTARG" ;;
        s) SEED="$OPTARG" ;;
        C) CONFIG="$OPTARG" ;;
        D) DATADIR="$OPTARG" ;;
        *) usage ;;
    esac
done
if [ -z "$RUNID" ] || [ -z "$CHUNKS_INPUT" ]; then
    echo "ERROR: RUNID and CHUNKS are required."
    usage
fi
IFS=',' read -r -a CHUNKS <<< "$CHUNKS_INPUT"

BIN_DIR="${TPCRECO_BIN:-./bin}"
GRAWLS_BIN="${BIN_DIR}/grawls"
SHU_BIN="${BIN_DIR}/shuAnalysis"
LOGDIR="./logs"
mkdir -p "$LOGDIR"
SEED_OPT=()
[ -n "$SEED" ] && SEED_OPT=(--seed "$SEED")

echo " Run ID: ${RUNID}  chunks: ${CHUNKS[*]}  config: ${CONFIG}  data: ${DATADIR}  draw: ${DRAW}  seed: ${SEED:-time(NULL)}"

for CHUNK in "${CHUNKS[@]}"; do
    OUTNAME="E${ENERGY}_${RUNID}_${SAMPLING}MHz_${PRESSURE}mbar_${DRIFT}V_C${CHUNK}.root"
    LOGFILE="${LOGDIR}/E${ENERGY}_${RUNID}_C${CHUNK}.log"

    DATAFILE=$("$GRAWLS_BIN" --input "$RUNID" --ms "$MS" --directory "$DATADIR" --separator "$SEP" --chunk "$CHUNK")
    STATUS=$?
    if [ $STATUS -ne 0 ] || [ -z "$DATAFILE" ]; then
        echo "ERROR: grawls failed for chunk ${CHUNK}"
        exit 1
    fi
    echo "DATAFILE: $DATAFILE"
    [ "$RUN_GRAWLS" -eq 1 ] && continue

    "$SHU_BIN" "$CONFIG" \
        --dataFile "$DATAFILE" \
        --singleAsadGrawFile 1 \
        --draw "$DRAW" \
        --outputName "$OUTNAME" \
        "${SEED_OPT[@]}" \
        2>&1 | tee "$LOGFILE"
    STATUS=${PIPESTATUS[0]}
    if [ $STATUS -ne 0 ]; then
        echo "ERROR: shuAnalysis failed for chunk ${CHUNK}"
        exit $STATUS
    fi
    echo "Finished chunk ${CHUNK}: BATCH_${OUTNAME}"
done
echo " All chunks finished"

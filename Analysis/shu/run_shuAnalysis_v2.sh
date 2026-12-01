#!/bin/bash
# ============================================================
# shuAnalysis VERSION 2: the shuAnalysis reconstruction inside tpcReco
# (TrackBuilder with --reconstruction.algorithm shu)
# Output per chunk: E${ENERGY}_${RUNID}_..._C${CHUNK}_shuV2.root with
#   trackTree (standard TPCReco branch "track" + extra branch "shu"),
#   shuTree   (the branches of the original shuAnalysis tree, all events),
#   TPCRecoData (with -t, Track3D of every event)
# ============================================================

ENERGY=984
SAMPLING=25
PRESSURE=110
DRIFT=1470
MS=2000
SEP=,

usage() {
    echo "Usage: $0 -r RUNID -c CHUNKS -C RUNCONFIG [-S SHUCONFIG] [-D DATADIR] [-n NEVENTS] [-t] [-v]"
    echo "  -r RUNID      Date and time as YYYYMMDDHHMMSS"
    echo "  -c CHUNKS     Comma-separated list of chunks (e.g., 0,1,2,3)"
    echo "  -C RUNCONFIG  TPCReco run config (e.g. Analysis/python/HIgS_2026_runs/2026-08-12T12-13-41.json)"
    echo "  -S SHUCONFIG  shuAnalysis parameters (default: shuAnalysis_config.json from the resources)"
    echo "  -D DATADIR    directory with the GRAW files"
    echo "  -n NEVENTS    events per chunk (default: all)"
    echo "  -t            also write the TPCRecoData tree (output.recoTree)"
    echo "  -v            develMode: canvases per event in tpcReco_debug_histos.root"
    echo "Environment: TPCRECO_BIN = directory with tpcReco and grawls (default: ./bin)"
    exit 1
}

SHUCONFIG="shuAnalysis_config.json"
DATADIR="/home/moliwier/TPCReco/data/HIGS2026_E984"
NEVENTS=-1
RECOTREE=false
DEVEL=false
while getopts "r:c:C:S:D:n:tvh" opt; do
    case $opt in
        r) RUNID="$OPTARG" ;;
        c) CHUNKS_INPUT="$OPTARG" ;;
        C) RUNCONFIG="$OPTARG" ;;
        S) SHUCONFIG="$OPTARG" ;;
        D) DATADIR="$OPTARG" ;;
        n) NEVENTS="$OPTARG" ;;
        t) RECOTREE=true ;;
        v) DEVEL=true ;;
        *) usage ;;
    esac
done
if [ -z "$RUNID" ] || [ -z "$CHUNKS_INPUT" ] || [ -z "$RUNCONFIG" ]; then
    echo "ERROR: RUNID, CHUNKS and RUNCONFIG are required."
    usage
fi
IFS=',' read -r -a CHUNKS <<< "$CHUNKS_INPUT"

BIN_DIR="${TPCRECO_BIN:-./bin}"
GRAWLS_BIN="${BIN_DIR}/grawls"
RECO_BIN="${BIN_DIR}/tpcReco"
LOGDIR="./logs"
mkdir -p "$LOGDIR"

for CHUNK in "${CHUNKS[@]}"; do
    OUTNAME="E${ENERGY}_${RUNID}_${SAMPLING}MHz_${PRESSURE}mbar_${DRIFT}V_C${CHUNK}_shuV2.root"
    LOGFILE="${LOGDIR}/E${ENERGY}_${RUNID}_C${CHUNK}_shuV2.log"

    DATAFILE=$("$GRAWLS_BIN" --input "$RUNID" --ms "$MS" --directory "$DATADIR" --separator "$SEP" --chunk "$CHUNK")
    if [ $? -ne 0 ] || [ -z "$DATAFILE" ]; then
        echo "ERROR: grawls failed for chunk ${CHUNK}"
        exit 1
    fi
    echo "DATAFILE: $DATAFILE"

    "$RECO_BIN" --meta.configJson "$RUNCONFIG" \
        --input.dataFile "$DATAFILE" \
        --input.singleAsadGrawFile true \
        --input.readNEvents "$NEVENTS" \
        --reconstruction.algorithm shu \
        --reconstruction.shuConfigFile "$SHUCONFIG" \
        --output.recoTree "$RECOTREE" \
        --display.develMode "$DEVEL" \
        2>&1 | tee "$LOGFILE"
    STATUS=${PIPESTATUS[0]}
    if [ $STATUS -ne 0 ]; then
        echo "ERROR: tpcReco failed for chunk ${CHUNK}"
        exit $STATUS
    fi
    # tpcReco names the output after the last GRAW file (InputFileHelper::makeOutputFileName):
    # CoBo0_AsAd3_2026-08-12T12:13:41.716_0000.graw -> TrackTree_2026-08-12T12-13-41.716_0000.root
    LAST_FILE=$(basename "${DATAFILE##*,}")
    TRACKTREE="TrackTree_${LAST_FILE#CoBo0_AsAd?_}"
    TRACKTREE="${TRACKTREE%.graw}.root"
    TRACKTREE="${TRACKTREE//:/-}"   # tpcReco replaces ":" by "-"
    if [ -f "$TRACKTREE" ]; then
        mv "$TRACKTREE" "$OUTNAME"
        echo "Finished chunk ${CHUNK}: ${OUTNAME}"
    else
        echo "WARNING: ${TRACKTREE} not found - see ${LOGFILE}"
    fi
done
echo " All chunks finished"

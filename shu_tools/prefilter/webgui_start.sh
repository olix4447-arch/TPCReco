#!/bin/bash
# webgui_start.sh - tpcWebGUI with the vertex-free algorithm (--reconstruction.algorithm prefilter).
# Usage: ./webgui_start.sh [-r RUNID] [-c CHUNK] [-p PORT] [-D DATADIR]   (default: 20260820071526, chunk 1, port 8086)
# Stop:  ../05_webgui_stop.sh -p PORT
# Uses its own build (build_prefilter, worktree TPCReco_prefilter) and its own ~/.tpcreco, the main build is not touched.
HERE="$(cd "$(dirname "$0")" && pwd)"
BASE="$(cd "${HERE}/../.." && pwd)"
export TPCRECO_SRC="${BASE}/TPCReco_prefilter" TPCRECO_BUILD="${BASE}/build_prefilter" HOME="${BASE}/build_prefilter/home"
export DATADIR="${DATADIR:-/home/jovyan/HIgS_2026/E826_110}" RUNID="${RUNID:-20260820071526}"
[ -x "${TPCRECO_BUILD}/bin/tpcWebGUI" ] || { echo "ERROR: no ${TPCRECO_BUILD}/bin/tpcWebGUI, see README.md"; exit 1; }
exec "${HERE}/../04_webgui_start.sh" -c 1 -p 8086 "$@" -a prefilter

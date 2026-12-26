#!/bin/bash
# mc_setup.sh - one-time preparation of the Monte Carlo chain for the working point of the run:
#   1) compiles mc_make_strip_response (strip response generator for the TPCDigitizerSRC module),
#   2) generates the strip response file for the geometry of the run (drift velocity, sampling rate)
#      into <build>/MonteCarlo/Modules/StripResponseModel/ (the StripResponsePath of the MC configs).
#
# Usage: ./mc_setup.sh [-x SIGMA_XY_MM] [-z SIGMA_Z_MM] [-t PEAKING_NS] [-N POINTS]
#   -x / -z  non-diffusion part of the charge spread (GEM + readout), default 0.5 / 0.8 mm; the drift
#            diffusion is added per hit by TPCDigitizerSRC (driftDiffusionT / driftDiffusionL)
#   -t       AGET peaking time, default 232 ns
#   -N       random points per response histogram, default 10000000 (about 25 min on one core;
#            1000000 = about 3 min, noisier responses, enough for tests)
# The values -x/-z/-t must be the same as sigmaXY / sigmaZ / peakingTime in the MC configuration.
source "$(dirname "$0")/../shu_settings.sh"
SXY=0.5; SZ=0.8; PEAK=232; NPOINTS=10000000
while getopts "x:z:t:N:h" opt; do
    case $opt in
        x) SXY="$OPTARG" ;;
        z) SZ="$OPTARG" ;;
        t) PEAK="$OPTARG" ;;
        N) NPOINTS="$OPTARG" ;;
        *) sed -n 2,14p "$0"; exit 1 ;;
    esac
done
setup_libraries
MCDIR="$(cd "$(dirname "$0")" && pwd)"
RESPONSE_DIR="${TPCRECO_BUILD}/MonteCarlo/Modules/StripResponseModel"
mkdir -p "${RESPONSE_DIR}"
RUN_JSON=$(run_json_path "${RUNID}")
GEO=$(python3 -c "import json,sys; print(json.load(open(sys.argv[1]))['input']['geometryFile'])" "${RUN_JSON}") || die "run file ${RUN_JSON}"

TOOL="${MCDIR}/mc_make_strip_response"
if [ ! -x "${TOOL}" ] || [ "${MCDIR}/mc_make_strip_response.cpp" -nt "${TOOL}" ]; then
    echo "== Compiling mc_make_strip_response"
    TFLIB="${TENSORFLOW_ROOT:-$(ls -d /opt/soft/tensorflow-* 2>/dev/null | tail -1)}/lib"
    c++ -O2 "${MCDIR}/mc_make_strip_response.cpp" -I"${TPCRECO_BUILD}/include" $(root-config --cflags --libs) \
        -L"${TPCRECO_BUILD}/lib" -lTPCReconstruction -lTPCDataFormats -lTPCUtilities \
        -Wl,-rpath,"${TPCRECO_BUILD}/lib" -Wl,-rpath-link,"${TPCRECO_BUILD}/lib" -Wl,-rpath-link,"${TFLIB}" \
        -o "${TOOL}" || die "compilation of mc_make_strip_response"
fi

echo "== Strip response for ${GEO}: sigmaXY ${SXY} mm, sigmaZ ${SZ} mm, peaking time ${PEAK} ns, ${NPOINTS} points"
( cd "${TPCRECO_BUILD}/resources" && "${TOOL}" "${GEO}" "${SXY}" "${SZ}" "${PEAK}" "${NPOINTS}" "${NPOINTS}" "${RESPONSE_DIR}" ) \
    2>&1 | grep -vE "^\s|does not exist" || die "strip response generation"
ls -l "${RESPONSE_DIR}"

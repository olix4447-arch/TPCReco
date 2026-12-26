#!/bin/bash
# build_scan.sh - compiles prefilter_scan.cpp (many denoising settings in one pass), as prefilter in run_prefilter.sh
PDIR="$(cd "$(dirname "$0")" && pwd)"; source "${PDIR}/../shu_settings.sh"; setup_libraries
TFROOT="${TENSORFLOW_ROOT:-$(ls -d /opt/soft/tensorflow-* 2>/dev/null | tail -1)}"
TFINC=(); TFLIB=()
[ -d "${TFROOT}/include" ] && TFINC=(-I"${TFROOT}/include")
[ -d "${TFROOT}/lib" ] && TFLIB=(-L"${TFROOT}/lib" -Wl,-rpath,"${TFROOT}/lib" -Wl,-rpath-link,"${TFROOT}/lib")
c++ -O2 -fno-access-control -DWITH_GET -I"${TPCRECO_BUILD}/include" "${TFINC[@]}" $(root-config --cflags) "${PDIR}/prefilter_scan.cpp" \
    $(root-config --libs) -lMathCore -lMinuit2 -L"${TPCRECO_BUILD}/lib" -Wl,-rpath,"${TPCRECO_BUILD}/lib" -Wl,-rpath-link,"${TPCRECO_BUILD}/lib" "${TFLIB[@]}" \
    -lTPCReconstruction -lTPCMLReconstruction -lTPCEventSources -lTPCUtilsMC -lTPCGrawToROOT -lTPCDataFormats -lTPCUtilities \
    -lboost_program_options -lboost_filesystem -lboost_system -o "${PDIR}/prefilter_scan" || die "compilation of prefilter_scan.cpp"

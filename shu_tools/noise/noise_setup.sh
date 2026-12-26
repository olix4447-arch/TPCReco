#!/bin/bash
# noise_setup.sh - one-time preparation of the noise tools:
#   1) compiles noise_dump_graw (raw GRAW frames -> ROOT) and noise_dump_mc (MC PEventTPC -> ROOT),
#   2) checks the Python packages (numpy, scipy, matplotlib, uproot),
#   3) checks that the TPCReco build contains the TPCNoiseSimulator MC module (noise_module.patch).
#
# Usage: ./noise_setup.sh
source "$(dirname "$0")/../shu_settings.sh"
setup_libraries
NDIR="$(cd "$(dirname "$0")" && pwd)"
TFROOT="${TENSORFLOW_ROOT:-$(ls -d /opt/soft/tensorflow-* 2>/dev/null | tail -1)}"
CXXFLAGS=(-O2 -I"${TPCRECO_BUILD}/include" $(root-config --cflags))
[ -d "${TFROOT}/include" ] && CXXFLAGS+=(-I"${TFROOT}/include")
LDFLAGS=($(root-config --libs) -L"${TPCRECO_BUILD}/lib" -Wl,-rpath,"${TPCRECO_BUILD}/lib" -Wl,-rpath-link,"${TPCRECO_BUILD}/lib")
[ -d "${TFROOT}/lib" ] && LDFLAGS+=(-Wl,-rpath-link,"${TFROOT}/lib")

for tool in noise_dump_graw noise_dump_mc; do
    if [ ! -x "${NDIR}/${tool}" ] || [ "${NDIR}/${tool}.cpp" -nt "${NDIR}/${tool}" ]; then
        echo "== Compiling ${tool}"
        libs=(-lTPCDataFormats -lTPCUtilities)
        [ "$tool" = noise_dump_graw ] && libs=(-lTPCEventSources -lTPCGrawToROOT -lTPCDataFormats -lTPCUtilities)
        c++ "${CXXFLAGS[@]}" "${NDIR}/${tool}.cpp" "${LDFLAGS[@]}" "${libs[@]}" -o "${NDIR}/${tool}" || die "compilation of ${tool}"
    fi
    echo "   ${NDIR}/${tool}: OK"
done

echo "== Python packages"
python3 - <<'PYEOF' || die "missing Python packages (pip install numpy scipy matplotlib uproot)"
import importlib, sys
bad = []
for m in ("numpy", "scipy", "matplotlib", "uproot"):
    try:
        mod = importlib.import_module(m); print("   %-10s %s" % (m, getattr(mod, "__version__", "?")))
    except Exception as e:
        bad.append(m)
sys.exit(1 if bad else 0)
PYEOF

echo "== TPCNoiseSimulator in the TPCReco build"
if grep -q "TPCNoiseSimulator" "${TPCRECO_BUILD}/lib/libTPCMonteCarloModules.so" 2>/dev/null; then
    echo "   libTPCMonteCarloModules.so: TPCNoiseSimulator registered"
else
    echo "   WARNING: TPCNoiseSimulator not found in ${TPCRECO_BUILD}/lib/libTPCMonteCarloModules.so"
    echo "   apply noise_module.patch in ${TPCRECO_SRC} and rebuild: cd ${TPCRECO_BUILD} && make -j4 install"
fi

#!/bin/bash
# track3d.sh TABLE.root OUT.root - table of PreFit3D -> file with Track3D for the programs of TPCReco (see track3d.C)
# track3d.sh --check - only checks that ROOT and TPCReco are there
# TPCReco is looked for in the repository that holds PreFit3D/ (source) and in its folder build/.  Other places: variables TPCRECO_SOURCE, TPCRECO_BUILD (a build or an installation, with lib/) and TPCRECO_GEOMETRY (file)
set -e
here="$(dirname "$(readlink -f "$0")")"
base="$(readlink -f "$here/../..")"
source_dir="$TPCRECO_SOURCE"
if [ -z "$source_dir" ]; then
    for d in "$base" "$base/TPCReco_prefilter"; do
        if [ -d "$d/DataFormats/include" ]; then
            source_dir="$d"
            break
        fi
    done
fi
build_dir="$TPCRECO_BUILD"
if [ -z "$build_dir" ]; then
    for d in "$base/build" "$base/install" "$base/builds/build_prefilter"; do
        if [ -e "$d/lib/libTPCDataFormats.so" ]; then
            build_dir="$d"
            break
        fi
    done
fi
geometry="${TPCRECO_GEOMETRY:-$source_dir/resources/geometry_ELITPC_110mbar_1470Vdrift_25MHz.dat}"
fail() {
    echo "-Track3D: $1" >&2
    exit 1
}
command -v root >/dev/null || fail "no ROOT in this shell"
[ -d "$source_dir/DataFormats/include" ] || fail "no source of TPCReco, set TPCRECO_SOURCE"
[ -e "$build_dir/lib/libTPCDataFormats.so" ] || fail "no compiled TPCReco (lib/libTPCDataFormats.so), set TPCRECO_BUILD"
[ -s "$geometry" ] || fail "no geometry file $geometry, set TPCRECO_GEOMETRY"
[ "$1" != "--check" ] || exit 0
[ $# = 2 ] || fail "usage: track3d.sh TABLE.root OUT.root"
export LD_LIBRARY_PATH="$build_dir/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
export ROOT_INCLUDE_PATH="$source_dir/DataFormats/include:$source_dir/Utilities/include${ROOT_INCLUDE_PATH:+:$ROOT_INCLUDE_PATH}"
rm -f "$2"
log="$(mktemp)"
if root -l -b -q "$here/track3d.C(\"$1\", \"$2\", \"$geometry\")" >"$log" 2>&1 && [ -s "$2" ]; then
    grep " events -> " "$log"
    rm -f "$log"
else
    echo "Track3D file not made, messages in $log:"
    tail -5 "$log"
    exit 1
fi

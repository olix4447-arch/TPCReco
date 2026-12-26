#!/bin/bash
# build_lcg.sh - builds TPCReco_develAK in ~/HIgS_analysis/build_lcg with the LCG_107a stack (ROOT 6.34.04, gcc 14).
# For the AlmaLinux 9 JupyterLab image; TPCReco_develAK/build (Ubuntu ELITPC image) is not touched.
# Usage: ./build_lcg.sh [make jobs, default 32]
#   LIBDIR=lib       : RPATH and the shu_tools scripts expect lib, AlmaLinux would use lib64
#   -Wno-error=...   : LCG ROOT is built with C++20, which adds warnings that the code turns into errors
source "$(dirname "$0")/env_lcg.sh"
SRC="${TPCRECO_SRC:-/home/jovyan/HIgS_analysis/TPCReco_develAK}"
V=/cvmfs/sft.cern.ch/lcg/views/LCG_107a/x86_64-el9-gcc14-opt
mkdir -p "$TPCRECO_BUILD" && cd "$TPCRECO_BUILD" || exit 1
cmake "$SRC" -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="$TPCRECO_BUILD" -DCMAKE_INSTALL_LIBDIR=lib \
  -DTF_INCLUDE_DIR=$V/include -DTF_LIBRARIES=$V/lib/libtensorflow.so \
  -DCMAKE_CXX_FLAGS="-Wno-error=deprecated -Wno-error=cpp" || exit 1
nice make -j"${1:-32}" install

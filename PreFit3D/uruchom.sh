#!/bin/bash
# PreFit3D: reconstruction of the selected real 16O + 12C events (strict).  Usage: bash uruchom.sh [processes, default 4]
# Results: wyniki/PreFit3D_strict.csv and .root.  Takes about 1-2 minutes.
set -e
cd "$(dirname "$(readlink -f "$0")")"; export OMP_NUM_THREADS=1
nice python3 scripts/fit.py strict "${1:-4}" final4
python3 scripts/table.py strict final4 wyniki/PreFit3D_strict

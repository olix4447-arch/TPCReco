#!/bin/bash
# PreFit3D: reconstruction of the selected real 16O + 12C events (strict).  Usage: bash uruchom.sh [--18] [processes, default 4]
# Main version: 14 free parameters.  Results: wyniki/PreFit3D_strict.csv and .root
# --18: also the range scale and the gains of U, V, W are free.  Results: wyniki/PreFit3D_strict_18par.csv and .root
# Takes about 2-3 minutes.
set -e
cd "$(dirname "$(readlink -f "$0")")"; export OMP_NUM_THREADS=1; par=14; tag=final7; out=wyniki/PreFit3D_strict; n=4
for a in "$@"; do case "$a" in --18) par=18; tag=final6; out=wyniki/PreFit3D_strict_18par;; [1-9]|[1-9][0-9]) n=$a;; *) echo "usage: bash uruchom.sh [--18] [processes]"; exit 1;; esac; done
nice python3 scripts/fit.py strict "$n" "$tag" par="$par"
python3 scripts/table.py strict "$tag" "$out"

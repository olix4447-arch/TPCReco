#!/bin/bash
# PreFit3D: reconstruction of the selected real 16O + 12C events (strict).  Usage: bash uruchom.sh [--18] [--no-drift] [processes, default 4]
# Main version: 14 free parameters.  Results: wyniki/PreFit3D_strict.csv and .root
# --18: also the range scale and the gains of U, V, W are free.  Results: wyniki/PreFit3D_strict_18par.csv and .root
# --no-drift: the width of the track (drift distance) is not fitted, it stays as for the beam (9.8 cm).  Results: names with _nodrift; the columns drift_cm and long_drift are then empty (nan, -1)
# Takes about 2-3 minutes.
set -e
cd "$(dirname "$(readlink -f "$0")")"; export OMP_NUM_THREADS=1; par=14; tag=final7; out=wyniki/PreFit3D_strict; n=4; width=1
for a in "$@"; do case "$a" in --18) par=18; tag=final6; out=wyniki/PreFit3D_strict_18par;; --no-drift) width=0;; [1-9]|[1-9][0-9]) n=$a;; *) echo "usage: bash uruchom.sh [--18] [--no-drift] [processes]"; exit 1;; esac; done
[ $width = 0 ] && { tag=${tag}_nodrift; out=${out}_nodrift; }
nice python3 scripts/fit.py strict "$n" "$tag" par="$par" width="$width"
python3 scripts/table.py strict "$tag" "$out"

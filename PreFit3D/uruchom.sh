#!/bin/bash
# PreFit3D: reconstruction of the selected real 16O + 12C events (strict).  Usage: bash uruchom.sh [flags] [processes, default 4]
# Main version, without flags: 14 free parameters.  Results: wyniki/PreFit3D_strict.csv and .root
# --18: also the range scale and the gains of U, V, W are free.  Results: names with _18par
# Flags that switch off a part of the model (only for tests, the main version uses all parts; they can be combined, also with --18):
#   --no-drift: the width of the track (drift distance) stays as for the beam (9.8 cm), -1 parameter.  Names with _nodrift; the columns drift_cm and long_drift are then empty (nan, -1)
#   --no-bend: no smooth bend of the alpha track, -2 parameters.  Names with _nobend
#   --no-kink: no kink of the alpha track, -3 parameters.  Names with _nokink
#   --no-angle: 12C exactly opposite to the alpha in the centre of mass (16O only), -2 parameters.  Names with _noangle
# Takes about 2-3 minutes.
set -e
cd "$(dirname "$(readlink -f "$0")")"
export OMP_NUM_THREADS=1
par=14
tag=final7
out=wyniki/PreFit3D_strict
n=4
width=1
bend=1
kink=1
angle=1
for a in "$@"; do
    case "$a" in
        --18)
            par=18
            tag=final6
            out=wyniki/PreFit3D_strict_18par
            ;;
        --no-drift) width=0 ;;
        --no-bend) bend=0 ;;
        --no-kink) kink=0 ;;
        --no-angle) angle=0 ;;
        [1-9] | [1-9][0-9]) n=$a ;;
        *)
            echo "usage: bash uruchom.sh [--18] [--no-drift] [--no-bend] [--no-kink] [--no-angle] [processes]"
            exit 1
            ;;
    esac
done
off=""
[ $width = 0 ] && off=${off}_nodrift
[ $bend = 0 ] && off=${off}_nobend
[ $kink = 0 ] && off=${off}_nokink
[ $angle = 0 ] && off=${off}_noangle
tag=$tag$off
out=$out$off
nice python3 scripts/fit.py strict "$n" "$tag" par="$par" width="$width" bend="$bend" kink="$kink" angle="$angle"
python3 scripts/table.py strict "$tag" "$out"

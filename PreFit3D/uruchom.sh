#!/bin/bash
# PreFit3D: reconstruction of the selected real 16O + 12C events (strict).  Usage: bash uruchom.sh [flags] [processes, default 4]
# Main version, without flags: 14 free parameters.  Results: wyniki/PreFit3D_strict.csv and .root
# --18: also the range scale and the gains of U, V, W are free.  Results: names with _18par
# Flags that switch off a part of the model (only for tests, the main version uses all parts; they can be combined, also with --18):
#   --no-drift: the width of the track (drift distance) stays as for the beam (9.8 cm), -1 parameter.  Names with _nodrift; the columns drift_cm and long_drift are then empty (nan, -1)
#   --no-bend: no smooth bend of the alpha track, -2 parameters.  Names with _nobend
#   --no-kink: no kink of the alpha track, -3 parameters.  Names with _nokink
#   --no-angle: 12C exactly opposite to the alpha in the centre of mass (16O only), -2 parameters.  Names with _noangle
# --tmax=4.5: the largest reaction energy of the fit [MeV], 3.2 without the flag; needed for 17O / 18O at 9.84 MeV.  Above 3.2 the table of the ranges is results/bragg_wide.txt.  Names with _tmax4.5
# -Track3D (also -track3D): writes one more file, NAME_Track3D.root, with the tracks as Track3D of TPCReco (tree TPCRecoData, read by recoEventsAnalysis); the normal results do not change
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
tmax=3.2
track3d=0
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
        -Track3D | --Track3D | -track3D | --track3D | -track3d | --track3d) track3d=1 ;;
        --tmax=[1-9] | --tmax=[1-9].[0-9]) tmax=${a#--tmax=} ;;
        [1-9] | [1-9][0-9]) n=$a ;;
        *)
            echo "usage: bash uruchom.sh [--18] [--no-drift] [--no-bend] [--no-kink] [--no-angle] [--tmax=4.5] [-Track3D] [processes]"
            exit 1
            ;;
    esac
done
# the programs of TPCReco needed by -Track3D are checked before the long fit
[ $track3d = 0 ] || bash scripts/track3d.sh --check
off=""
[ $width = 0 ] && off=${off}_nodrift
[ $bend = 0 ] && off=${off}_nobend
[ $kink = 0 ] && off=${off}_nokink
[ $angle = 0 ] && off=${off}_noangle
[ $tmax = 3.2 ] || off=${off}_tmax$tmax
tag=$tag$off
out=$out$off
nice python3 scripts/fit.py strict "$n" "$tag" par="$par" width="$width" bend="$bend" kink="$kink" angle="$angle" tmax="$tmax"
python3 scripts/table.py strict "$tag" "$out"
if [ $track3d = 1 ]; then
    bash scripts/track3d.sh "$out.root" "${out}_Track3D.root"
fi

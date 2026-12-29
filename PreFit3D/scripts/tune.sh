#!/bin/bash
# tune.sh - settings of the fit on 200 events of 16O and 200 of 12C of MC v5 (v4 is kept for the final test)
cd "$(dirname "$(dirname "$(readlink -f "$0")")")"
export OMP_NUM_THREADS=1
{ for s in O16 3prong; do
    for c in "base" "f05 frac=.05" "f07 frac=.07" "f15 frac=.15" "f25 frac=.25" "l015 prior_lam=.015" "l06 prior_lam=.06" "h2 huber=2" "h5 huber=5" "more more=1"; do echo "v5_$s 1 $c seed=own max=200"; done
done; } | xargs -P ${1:-5} -L 1 nice python3 scripts/fit.py >log/tune.log 2>&1
tail -2 log/tune.log

#!/bin/bash
# analyse_no_beam.sh OUTDIR - pre-filter results of every group exactly as for the 8.26 MeV data (third plane 7 mm, cuts 180 000 ADC and 12 mm):
# OUTDIR/results_prefilter/<group>/{all_events,selected}/ ; then the figures of all algorithms and the PDF: report_no_beam.py
HERE="$(cd "$(dirname "$0")" && pwd)"; O="$(readlink -f "$1")"; mkdir -p "$O/results_prefilter"
for g in background AmBe_source likely_no_beam; do
    l="$O/results_prefilter/$g.txt"; awk -v g=$g 'NR == FNR {if ($1 == g) w[$2 " " $3] = 1; next} ($1 " " $2) in w' "$O/runs.txt" "$O/files.txt" > "$l"
    for m in all_events selected; do
        a=(-q 0 -b -1 -s); [ $m = selected ] && a=(-c 180000,12); d="$O/results_prefilter/$g/$m"; mkdir -p "$d"
        TAG=E826_110 TITLE="No beam: $g" FILES="$l" "$HERE/../prefilter/prefilter_only.sh" "${a[@]}" -o "$d" > "$d/run.log" 2>&1 || echo "ERROR $d/run.log" &
    done
done; wait
for g in background AmBe_source likely_no_beam; do for m in all_events selected; do for f in "$O/results_prefilter/$g/$m"/E826_110_*.root; do mv "$f" "${f%/*}/no_beam_${g}_prefilter.root"; done; grep -h "^events" "$O/results_prefilter/$g/$m/run.log" | sed "s/^/$g $m: /"; done; done

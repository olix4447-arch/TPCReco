#!/usr/bin/env python3
"""Tables for select_graw.py from all_in_beam_events.csv of two_options.py: uncertain region (loose cut), loose and strict cut of option 2 (16O + 12C).
Every table must hold the same events as its txt list. Usage: graw_tables.py OPTION2_DIR"""
import csv, os, sys
P = sys.argv[1]; R = list(csv.DictReader(open(P + "/listy_eventow/all_in_beam_events.csv"))); col = list(R[0])
for name, keep, txt in (("E826_in_beam_uncertain", lambda r: r["region_loose"] == "2", "option2_loose_uncertain.txt"), ("E826_in_beam_charge_length_strict", lambda r: r["region_strict"] == "1", "option2_strict_16O_12C.txt"), ("E826_in_beam_charge_length_loose", lambda r: r["region_loose"] == "1", "option2_loose_16O_12C.txt")):
    q = [r for r in R if keep(r)]; ids = {tuple(int(v) for v in l.split(",")[::2]) for l in open(P + "/listy_eventow/" + txt) if l.strip() and l[0] != "#"}
    assert ids == {(int(r["runId"]), int(r["eventId"])) for r in q} and len(ids) == len(q), name
    out = P + "/" + name + ".csv"
    if os.path.exists(out): print("exists, not changed:", out); continue
    with open(out, "w", newline="") as f: w = csv.writer(f, lineterminator="\n"); w.writerow(["graw_eventId"] + col); w.writerows([n] + [r[c] for c in col] for n, r in enumerate(q))
    print(name, len(q), "events, the same as", txt, "first run", q[0]["runId"], "runs", len({r["runId"] for r in q}))

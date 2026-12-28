#!/usr/bin/env python3
"""One GRAW file with the events of a table (length_selection.py). Frames are copied unchanged except the 4 bytes of the event number: it becomes graw_eventId = 0, 1, 2 ... because the original numbers repeat between runs.
Every event takes 4 frames, AsAd 0-3 (tpcReco: --input.singleAsadGrawFile false). Usage: select_graw.py TABLE.csv GRAW_DIR OUTPUT.graw         select_graw.py check TABLE.csv GRAW_DIR OUTPUT.graw"""
import csv, glob, os, re, sys, collections
CHECK = sys.argv[1] == "check"; TABLE, SRC, OUT = sys.argv[-3:]; SIZE = 278784; H = lambda b: (int.from_bytes(b[22:26], "big"), b[27])
idx = collections.defaultdict(dict)
for p in glob.glob(SRC + "/CoBo0_AsAd*_*.graw"): m = re.search(r"AsAd(\d)_(\d{4})-(\d\d)-(\d\d)T(\d\d):(\d\d):(\d\d)\.\d+_(\d+)\.graw$", p); idx[int("".join(m.group(*range(2, 8)))), int(m[1])][int(m[8])] = p
F, first = {}, {}
def fo(p):
    if p not in F: F[p] = open(p, "rb"); b = F[p].read(28); assert b[0] == 8 and int.from_bytes(b[1:4], "big") * 256 == SIZE and os.path.getsize(p) % SIZE == 0, p; first[p] = H(b)[0]
    return F[p]
def head(p, i):
    f = fo(p)
    if not 0 <= i < os.path.getsize(p) // SIZE: return None
    f.seek(i * SIZE); return H(f.read(28))[0]
def frame(run, chunk, asad, ev):      # expected place first, then the frames around it, then the neighbouring files
    for c in (chunk, chunk + 1, chunk - 1):
        p = idx[run, asad].get(c)
        if p is None: continue
        fo(p); g = ev - first[p]
        for k in [0] + [s * n for n in range(1, 200) for s in (-1, 1)]:
            if head(p, g + k) == ev: F[p].seek((g + k) * SIZE); b = F[p].read(SIZE); assert len(b) == SIZE and H(b) == (ev, asad) and int.from_bytes(b[5:7], "big") == 2; return b
    return None
n = bad = 0; o = open(OUT, "rb") if CHECK else open(OUT + ".part", "wb")
for r in csv.DictReader(open(TABLE)):
    N = int(r["graw_eventId"]); assert N == n; fr = [frame(int(r["runId"]), int(r["chunk"]), a, int(r["eventId"])) for a in range(4)]
    if None in fr: print("MISSING", r["runId"], r["eventId"], [x is None for x in fr]); bad += 1; assert not CHECK
    for a, b in enumerate(fr):
        if b is None: continue
        if CHECK: q = o.read(SIZE); assert H(q) == (N, a) and q[:22] == b[:22] and q[26:] == b[26:], (N, a)
        else: o.write(b[:22] + N.to_bytes(4, "big") + b[26:])
    n += 1
if CHECK: assert not o.read(1); print("CHECK OK: %d events, %d frames identical to the source except the event number" % (n, 4 * n))
else: o.close(); os.rename(OUT + ".part", OUT); print("written", n, "events, incomplete", bad, "size", os.path.getsize(OUT))

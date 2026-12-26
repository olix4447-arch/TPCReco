#!/usr/bin/env python3
"""Split a CoBo_*.graw file (frames of 4 AsAd boards in one file) into four CoBo0_AsAd<k>_*.graw files with unchanged frames. Usage: split_graw.py FILE OUTDIR"""
import collections, os, sys
src, out = sys.argv[1:]; os.makedirs(out, exist_ok=True); name = os.path.basename(src); assert name.startswith("CoBo_")
SIZE = 278784; f = open(src, "rb"); n = os.path.getsize(src); skip = n % SIZE; f.seek(skip)      # a short topology frame can precede the data
files = [open("%s/CoBo0_AsAd%d_%s" % (out, k, name[5:]), "wb") for k in range(4)]; ids = collections.defaultdict(list)
for i in range((n - skip) // SIZE):
    b = f.read(SIZE); assert (1 << (b[0] & 0x7f)) * int.from_bytes(b[1:4], "big") == SIZE and int.from_bytes(b[5:7], "big") == 2, (src, i)
    k = b[27]; ids[int.from_bytes(b[22:26], "big")].append(k); files[k].write(b)
[x.close() for x in files]; bad = {e: a for e, a in ids.items() if sorted(a) != [0, 1, 2, 3]}
print(name, "topology bytes", skip, "| events", len(ids), "| events without all four boards", len(bad), "| first, last event", min(ids), max(ids))

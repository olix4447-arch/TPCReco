#!/usr/bin/env python3
"""Splits a selected GRAW file (4 frames per event) into 4 files, one per AsAd card, the same layout as the original data: every event is then read once and event lists work.
Only the selected file is needed. Usage: rozdziel.py FILE.graw OUTPUT_DIR"""
import os, sys
SRC, OUT = sys.argv[1:]; SIZE = 278784; n = os.path.getsize(SRC) // (4 * SIZE); assert os.path.getsize(SRC) == n * 4 * SIZE; os.makedirs(OUT, exist_ok=True)
names = [os.path.join(OUT, "CoBo0_AsAd%d_2026-08-19T18:01:41.%s_0000.graw" % x) for x in enumerate(("079", "101", "104", "106"))]; assert not any(map(os.path.exists, names)), "files exist already in " + OUT
o = [open(x + ".part", "wb") for x in names]
with open(SRC, "rb") as f:
    for e in range(n):
        for a in range(4): b = f.read(SIZE); assert int.from_bytes(b[22:26], "big") == e and b[27] == a, (e, a); o[a].write(b)
for x, y in zip(o, names): x.close(); os.rename(y + ".part", y)
print(n, "events ->", OUT)

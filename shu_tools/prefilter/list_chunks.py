#!/usr/bin/env python3
"""List the GRAW chunks of a directory, smallest first: size of the AsAd files and number of events.
Usage: list_chunks.py DIRECTORY [MAX_ROWS] [MIN_EVENTS]
With MIN_EVENTS the smaller chunks are left out (first by size: a full event takes about 1.1 MB in 4 files)."""
import collections, os, re, sys
from concurrent.futures import ThreadPoolExecutor

def count_events(path):
    """Distinct event numbers in the GET frame headers (only the headers are read)."""
    events = set()
    size = os.path.getsize(path)
    with open(path, "rb") as f:
        pos = 0
        while pos + 28 <= size:
            f.seek(pos)
            h = f.read(28)
            order = "little" if h[0] & 0x80 else "big"
            length = int.from_bytes(h[1:4], order) << (h[0] & 0xF)
            if length == 0:
                break
            if int.from_bytes(h[5:7], order) in (1, 2):   # CoBo data frames
                events.add(int.from_bytes(h[22:26], order))
            pos += length
    return events

def main():
    directory = sys.argv[1]
    top = int(sys.argv[2]) if len(sys.argv) > 2 else 10
    groups = collections.defaultdict(list)
    for name in os.listdir(directory):
        m = re.match(r"CoBo\d+_AsAd\d+_(\d{4}-\d\d-\d\dT\d\d:\d\d:\d\d)\.\d+_(\d+)\.graw$", name)
        if m:
            groups[(m[1], int(m[2]))].append(os.path.join(directory, name))
    rows = sorted((sum(map(os.path.getsize, fs)), key, fs) for key, fs in groups.items())
    minimum = int(sys.argv[3]) if len(sys.argv) > 3 else 0
    rows = [r for r in rows if r[0] > 1.0e6 * minimum]
    print("%-16s %5s %10s %6s %7s" % ("RUNID", "chunk", "size [MB]", "files", "events"))
    for size, (run, chunk), files in rows[:top]:
        with ThreadPoolExecutor(4) as pool:
            n = len(set().union(*pool.map(count_events, files)))
        if n < minimum:
            continue
        print("%-16s %5d %10.1f %6d %7d" % (re.sub(r"\D", "", run), chunk, size / 1e6, len(files), n), flush=True)
    print("(%d chunks of this size)" % len(rows))

main()

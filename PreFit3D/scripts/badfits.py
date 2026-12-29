#!/usr/bin/env python3
"""badfits.py PORT [FILE] [PID] - small server for the box "Bad fits" of the WebGUI: keeps the list of events marked by the user in przeglad/zle_dopasowania.csv
GET /list -> JSON; POST /add {event, algorithm, comment}; POST /remove {event}.  Only this computer (127.0.0.1).  With PID it ends together with that program."""

import csv, json, os, sys, threading, time
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

H = os.path.dirname(os.path.dirname(os.path.abspath(__file__))) + "/"
PORT = int(sys.argv[1])
FILE = sys.argv[2] if len(sys.argv) > 2 and sys.argv[2] else H + "przeglad/zle_dopasowania.csv"
PID = int(sys.argv[3]) if len(sys.argv) > 3 else 0
T = {int(r["event"]): r for r in csv.DictReader(open(H + "wyniki/PreFit3D_strict.csv"))}
COLS = ["event", "run", "run_event", "reaction", "algorithm", "comment", "time"]
LOCK = threading.Lock()


def read():
    return (
        {int(r["event"]): r for r in csv.DictReader(open(FILE, newline=""))}
        if os.path.exists(FILE)
        else {}
    )


def write(L):
    t = FILE + ".tmp"
    with open(t, "w", newline="") as f:
        w = csv.DictWriter(f, COLS)
        w.writeheader()
        [w.writerow(L[k]) for k in sorted(L)]
    os.replace(t, FILE)


class Handler(BaseHTTPRequestHandler):
    def reply(s, code, obj):
        b = json.dumps(obj, ensure_ascii=False).encode()
        s.send_response(code)
        o = s.headers.get("Origin", "")
        if o.startswith(("http://127.0.0.1:", "http://localhost:")):
            s.send_header("Access-Control-Allow-Origin", o)
            s.send_header("Access-Control-Allow-Headers", "Content-Type")
        s.send_header("Content-Type", "application/json; charset=utf-8")
        s.send_header("Cache-Control", "no-store")
        s.send_header("Content-Length", str(len(b)))
        s.end_headers()
        s.wfile.write(b)

    def do_OPTIONS(s):
        s.reply(200, {})

    def do_GET(s):
        if s.path.split("?")[0] != "/list":
            return s.reply(404, dict(ok=False, error="unknown address"))
        with LOCK:
            s.reply(200, dict(ok=True, events=list(read().values())))

    def do_POST(s):
        try:
            if "application/json" not in s.headers.get("Content-Type", ""):
                raise ValueError("JSON expected")
            n = int(s.headers.get("Content-Length", 0))
            q = json.loads(s.rfile.read(min(n, 10000)))
            e = int(q["event"])
            r = T[e]
            with LOCK:
                L = read()
                if s.path == "/add":
                    L[e] = dict(
                        event=e,
                        run=r["run"],
                        run_event=r["run_event"],
                        reaction=r["reaction"],
                        algorithm=str(q.get("algorithm", ""))[:20],
                        comment=" ".join(str(q.get("comment", "")).split())[:500],
                        time=time.strftime("%Y-%m-%d %H:%M:%S"),
                    )
                elif s.path == "/remove":
                    L.pop(e, None)
                else:
                    return s.reply(404, dict(ok=False, error="unknown address"))
                write(L)
            s.reply(200, dict(ok=True, events=list(L.values())))
        except (KeyError, ValueError, TypeError) as x:
            s.reply(400, dict(ok=False, error="wrong request: %s" % x))
        except OSError as x:
            s.reply(500, dict(ok=False, error="cannot write the file: %s" % x))

    def log_message(s, *a):
        pass


def watch():
    while (
        os.path.exists("/proc/%d" % PID)
        and open("/proc/%d/stat" % PID).read().rsplit(")", 1)[1].split()[0] != "Z"
    ):
        time.sleep(2)
    os._exit(0)


if __name__ == "__main__":
    if PID:
        threading.Thread(target=watch, daemon=True).start()
    ThreadingHTTPServer(("127.0.0.1", PORT), Handler).serve_forever()

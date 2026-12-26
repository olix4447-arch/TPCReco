#!/usr/bin/env python3
"""Event browser of the pre-filter results (read only). Usage: prefilter_web.py RESULT_DIR PORT [TITLE]
RESULT_DIR = OUTDIR/runs_<ENERGY>/<RUNID>/prefilter_C<chunk>. Listens on 127.0.0.1 only (use the JupyterHub proxy)."""
import glob, json, math, os, sys
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from urllib.parse import parse_qs, urlparse
import numpy as np
import uproot

HERE = os.path.dirname(os.path.abspath(__file__))
COLUMNS = {   # name in the page: (branch of joined.root, label)
    "length": ("endpointDist3D", "total length (endpointDist3D) [mm]"), "energy": ("clusterTotalCharge", "Cluster total charge [ADC]"),
    "dQdx": ("sumDxDQ", "Σ dQ·dx [ADC·mm]"), "dQdx2": ("sumDx2DQ", "Σ dQ·dx² [ADC·mm²]"), "dQexp": ("sumExpDxDQ", "Σ dQ·exp(dx/1 mm) [ADC]"),
    "dQdx_norm": ("sumDxDQ_norm", "Σ dQ·dx / Q [mm]"), "dQdx2_norm": ("sumDx2DQ_norm", "Σ dQ·dx² / Q [mm²]"),
    "dQexp_norm": ("sumExpDxDQ_norm", "Σ dQ·exp(dx/1 mm) / Q"),
    "residual": ("thirdPlaneResidual", "third plane residual [mm]"), "avgDist": ("avgEndpointDist", "avgEndpointDist [mm]"),
    "tpcLength": ("tpc_length", "tpcReco length [mm]"), "tpcCharge": ("tpc_charge", "tpcReco charge [ADC]"),
    "lineLength": ("nv_lineLength", "TPCReco line length, no vertex [mm]")}


def clean(v):
    v = float(v)
    return None if not math.isfinite(v) or v == -999.0 else float("%.7g" % v)


class Data:
    def __init__(self, directory):
        files = glob.glob(os.path.join(directory, "prefilter_C*.root"))
        if len(files) != 1 or not os.path.exists(os.path.join(directory, "joined.root")):
            sys.exit("no pre-filter results in %s: run run_prefilter.sh first" % directory)
        self.png = os.path.join(directory, "png")
        self.pre = uproot.open(files[0])["prefilterTree"].arrays(library="np")
        joined = uproot.open(os.path.join(directory, "joined.root"))["joined"].arrays(library="np")
        assert np.array_equal(joined["eventID"], self.pre["eventID"]), "joined.root is from another run"
        self.summary = json.dumps({
            "labels": {k: v[1] for k, v in COLUMNS.items()}, "eventID": self.pre["eventID"].tolist(),
            "skipped": self.pre["skipped"].astype(int).tolist(),
            "columns": {k: [clean(x) for x in joined[b]] for k, (b, _) in COLUMNS.items()},
            "png": self.figures()}).encode()
        step = lambda name: float(np.median(np.diff(np.unique(np.concatenate([np.round(np.asarray(v), 4) for v in self.pre[name]])))))
        self.step = [step("pixelTime"), step("pixelStrip")]

    def figures(self):
        """png/lin/*.png and png/log/*.png, as paths below png/"""
        return sorted(k + "/" + f for k in ("lin", "log") if os.path.isdir(os.path.join(self.png, k))
                      for f in os.listdir(os.path.join(self.png, k)) if f.endswith(".png"))

    def event(self, i):
        p = self.pre
        col = lambda n: np.asarray(p[n][i])
        plane, planes = col("pixelPlane"), []
        for k, name in enumerate("UVW"):
            s = plane == k
            planes.append({"name": name, "t": np.round(col("pixelTime")[s], 3).tolist(), "s": np.round(col("pixelStrip")[s], 3).tolist(),
                           "q": np.round(col("dQ")[s], 1).tolist(), "dx": np.round(col("dx")[s], 3).tolist(),
                           "ends": [[clean(p["endpoint%d%s_%s" % (e, name, c)][i]) for c in ("time", "strip")] for e in (1, 2)],
                           "charge": clean(p["clusterTotalCharge" + name][i]), "pixels": int(p["litPixels" + name][i]),
                           "norm": clean(p["sumDxDQ_norm_" + name][i]), "dist": clean(p["endpointDist2D_" + name][i])})
        return json.dumps({"index": i, "eventID": int(p["eventID"][i]), "runId": int(p["runId"][i]), "pair": str(p["selectedPair"][i]),
                           "swapped": bool(p["endsSwapped"][i]), "skipped": bool(p["skipped"][i]), "step": self.step, "planes": planes,
                           "pairDist": {q: clean(p["distance" + q][i]) for q in ("UV", "UW", "VW")},
                           "ends3D": [[clean(p["endpoint%d_%s" % (e, c)][i]) for c in "xyz"] for e in (1, 2)]}).encode()


def main():
    data, port = Data(sys.argv[1]), int(sys.argv[2])
    title = sys.argv[3] if len(sys.argv) > 3 else ""

    class Handler(BaseHTTPRequestHandler):
        def reply(self, body, kind, code=200):
            self.send_response(code)
            self.send_header("Content-Type", kind)
            self.send_header("Content-Length", str(len(body)))
            self.send_header("Cache-Control", "no-cache")
            self.end_headers()
            self.wfile.write(body)

        def do_GET(self):
            url = urlparse(self.path)
            name = os.path.basename(url.path)
            if url.path in ("/", "/index.html"):
                with open(os.path.join(HERE, "prefilter_web.html"), encoding="utf-8") as f:
                    return self.reply(f.read().replace("@TITLE@", title).encode(), "text/html; charset=utf-8")
            if url.path == "/api/summary":
                return self.reply(data.summary, "application/json")
            if url.path == "/api/event":
                try:
                    i = int(parse_qs(url.query)["i"][0])
                except (KeyError, ValueError):
                    i = -1
                if 0 <= i < len(data.pre["eventID"]):
                    return self.reply(data.event(i), "application/json")
            if url.path[5:] in data.figures() and url.path.startswith("/png/"):
                with open(os.path.join(data.png, url.path[5:]), "rb") as f:
                    return self.reply(f.read(), "image/png")
            self.reply(b"not found", "text/plain", 404)

        def log_message(self, *args):
            pass

    server = ThreadingHTTPServer(("127.0.0.1", port), Handler)
    print("ready on port %d, %d events" % (port, len(data.pre["eventID"])), flush=True)
    server.serve_forever()


main()

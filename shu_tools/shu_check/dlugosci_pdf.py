#!/usr/bin/env python3
"""rozklady_dlugosci_reco_shu_prefilter.pdf: track length of the same strict events from standard tpcReco, shu and the pre-filter; REAL DATA and the MC (tag _geant, _srim: measured gas).   Usage: dlugosci_pdf.py strict|strict_uncertain [PNG_DIR]
strict_uncertain -> rozklady_dlugosci_strict_uncertain.pdf: the same pages for both sets together, uncertain marked
reco: length = sum of the segments of the track (one track: alpha + 12C or one ion, eventType 3 / 1 / 0); shu and pre-filter: distance between the two ends"""
import csv, glob, json, os, sys, textwrap
import numpy as np, uproot, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
H = os.path.dirname(os.path.abspath(__file__)); S = os.path.dirname(H); sys.path.insert(0, H); B = os.path.dirname(S); from porownanie import load
COL = dict(pf="#2378d9", shu="#e07b00", reco="#8e3fae", true="#222222"); NAME = dict(pf="pre-filter", shu="shu", reco="tpcReco (standard)"); md = np.median


def reco(files, off=lambda p: 0):
    R = {}
    for p in sorted(files):
        for x in uproot.open(p)["trackTree"]["track"].array(library="np"): R[off(p), int(x["eventId"])] = (float(x["length"]), int(x["eventType"]), float(x["alphaRange"]), float(x["carbonRange"]))
    return R


def attach(t, R, key): r = [R.get(k) for k in key]; t["miss"] = np.array([x is None for x in r]); a = np.array([x or (np.nan, -1, np.nan, np.nan) for x in r], float); t["Lreco"], t["type"] = a[:, 0], a[:, 1].astype(int); return t


import rozklady_inne as inne
SET = sys.argv[1]; PARTS = SET.split("_"); assert SET in ("strict", "strict_uncertain"), "strict or strict_uncertain"; BOTH = len(PARTS) == 2; SFX = "_" + SET if BOTH else ""; OUT = "rozklady_dlugosci_strict_uncertain" if BOTH else "rozklady_dlugosci_reco_shu_prefilter"; W = []
for name in PARTS:
    T = {"": load(name, "_geant"), "srim": load(name, "_srim")}; D = T[""]["data"]; attach(D, reco(glob.glob(B + "/analiza_wybrane/wyniki/%s_tpcReco/part_*/*.root" % name)), [(0, int(e)) for e in D["eventID"]]); MC = {}
    for tag, tt in (("geant", T[""]), ("srim", T["srim"])):
        for k, d in (("O16", "O16"), ("C12", "3prong")):   # the same event = file number, event id
            t = tt[k]; R = reco(glob.glob("%s/MC_nowe/%s/reco/%s/*/*.root" % (S, tag, d)), lambda p: int(p.split("/")[-2])); attach(t, R, [(int(n), int(e)) for n, e in zip(t["nfile"], t["eventID"])]); MC[tag, k] = t
    inne.prepare(D, MC, name); [t.__setitem__("unc", np.full(len(t["Lpf"]), name == "uncertain")) for t in (D, *MC.values())]; W.append((D, MC))
join = lambda l: {k: np.concatenate([x[k] for x in l]) for k in l[0] if k in l[-1]}; D = join([w[0] for w in W]); MC = {k: join([w[1][k] for w in W]) for k in W[0][1]}; UNC = D["unc"]; GOLD = "#f2b705"; TS = "strict + uncertain" if BOTH else "strict"
J = {}; p3 = lambda x: [round(float(v), 1) for v in np.nanpercentile(x, (16, 50, 84))]
for n, t in (("REAL DATA", D), *(("MC %s %s" % k, v) for k, v in MC.items())):
    J[n] = dict(events=len(t["Lpf"]), no_reco=int(t["miss"].sum()), two_prong=round(float((t["type"] == 3).mean()), 3), prefilter=p3(t["Lpf"]), shu=p3(t["Lshu"]), reco=p3(t["Lreco"]), reco_two_prong=p3(t["Lreco"][t["type"] == 3]), prefilter_of_two_prong=p3(t["Lpf"][t["type"] == 3]), reco_minus_prefilter=p3((t["Lreco"] - t["Lpf"])[t["type"] == 3]), shu_minus_prefilter=p3(t["Lshu"] - t["Lpf"]), reco_below_22=round(float((t["Lreco"] < 22).mean()), 3), reco_above_52=round(float((t["Lreco"] > 52).mean()), 3))
    if "Ltrue" in t: s = t["tLA"] + t["tLC"] if n.endswith("O16") else t["Ltrue"]; J[n].update(true=p3(s), **{k + "_minus_true": p3((t[k2] - s)[t["type"] == 3 if k == "reco" else slice(None)]) for k, k2 in (("prefilter", "Lpf"), ("shu", "Lshu"), ("reco", "Lreco"))})
json.dump(J, open(S + "/tabele/dlugosci%s.json" % SFX, "w"), indent=1); [print(k, json.dumps(v)) for k, v in J.items()]
with open(S + "/tabele/dlugosci_%s.csv" % SET, "w", newline="") as f:
    w = csv.writer(f); w.writerow("set,graw_eventId,runId,eventId,length_prefilter_mm,length_shu_mm,length_reco_mm,reco_eventType".split(",")); [w.writerow(["uncertain" if UNC[i] else "strict", D["eventID"][i], D["run"][i], D["original"][i], "%.2f" % D["Lpf"][i], "%.2f" % D["Lshu"][i], "%.2f" % D["Lreco"][i], D["type"][i]]) for i in range(len(D["Lpf"]))]
plt.rcParams.update({"font.size": 12, "axes.spines.top": False, "axes.spines.right": False, "axes.titlelocation": "left", "legend.frameon": False, "axes.grid": True, "grid.color": "#e6e6e6", "axes.axisbelow": True}); P = PdfPages(S + "/%s.pdf" % OUT); PNG = sys.argv[2] if len(sys.argv) > 2 else None; NP = 0; b = np.arange(0, 81, 1.); KEYS = (("pf", "Lpf"), ("shu", "Lshu"), ("reco", "Lreco"))


def page(f, title, text):
    global NP; NP += 1; f.text(.03, .972, title, fontsize=16, weight="bold", va="top"); f.text(.03, .925, "\n".join(textwrap.fill(x, 165) for x in text.split("\n")), fontsize=11.5, va="top", linespacing=1.4); f.text(.97, .012, str(NP), ha="right", fontsize=9, color="gray"); P.savefig(f); PNG and f.savefig("%s/%s%02d.png" % (PNG, "u" if BOTH else "d", NP), dpi=80); plt.close(f)


def one(a, x, c, title, tr=None, unc=None):
    if unc is not None and unc.any(): u = x[unc & np.isfinite(x)]; h = np.histogram(x[np.isfinite(x)], b)[0]; a.stairs(h, b, baseline=h - np.histogram(u, b)[0], fill=True, color=GOLD, label="uncertain, median %.1f mm" % md(u), zorder=3)
    x = x[np.isfinite(x)]; y = np.histogram(x, b)[0]; a.stairs(y, b, fill=True, color=c, alpha=.35); a.stairs(y, b, color=c, lw=1.6, zorder=4); m = md(x); a.axvline(m, color="#c4161c", ls="--", lw=1.5, label=("strict + uncertain, " if unc is not None and unc.any() else "") + "median %.1f mm" % m); a.plot([], [], " ", label="outside 0–80 mm: %d" % ((x < 0) | (x >= 80)).sum())
    if tr is not None: a.axvline(md(tr), color="black", lw=1.5, label="true median %.1f mm" % md(tr))
    a.set(title=title, xlabel="track length [mm]", ylabel="events / 1 mm", xlim=(0, 80)); a.set_ylim(0, a.get_ylim()[1] * 1.12); a.legend(fontsize=11, loc="upper right")


tf = S + "/tabele/teksty_dlugosci%s.json" % SFX; TEXT = json.load(open(tf)) if os.path.exists(tf) else [""] * 5
f, ax = plt.subplots(3, 1, figsize=(15, 10.5), sharex=True); top = 0
for a, (k, v) in zip(ax, KEYS): one(a, D[v], COL[k], "%s: REAL DATA, %s, %d events" % (NAME[k], TS, np.isfinite(D[v]).sum()), unc=UNC); top = max(top, a.get_ylim()[1])
[a.set_ylim(0, top) for a in ax]; [a.set_xlabel("") for a in ax[:2]]; f.tight_layout(rect=(0, .015, 1, .835), h_pad=1); page(f, "Rozkłady długości toru: prefilter, shu i reco (dane rzeczywiste%s)" % (", strict + uncertain" if BOTH else ""), TEXT[0])
f, ax = plt.subplots(1, 2, figsize=(15, 8)); a = ax[0]; e = np.arange(15, 66, 1.); [a.stairs(np.histogram(D[v], e)[0], e, color=COL[k], lw=2.2, label="%s, median %.1f mm" % (NAME[k], np.nanmedian(D[v]))) for k, v in KEYS]; a.set(title="The same %d events, %s" % (len(D["Lpf"]), TS), xlabel="track length [mm]", ylabel="events / 1 mm"); a.set_ylim(0, a.get_ylim()[1] * 1.2); a.legend(); a = ax[1]; two = D["type"] == 3
[a.stairs(np.histogram(D[v][two], e)[0], e, color=COL[k], lw=2.2, label="%s, median %.1f mm" % (NAME[k], np.nanmedian(D[v][two]))) for k, v in KEYS]; a.set(title="Only events with alpha + ¹²C in tpcReco: %d" % two.sum(), xlabel="track length [mm]", ylabel="events / 1 mm"); a.set_ylim(0, a.get_ylim()[1] * 1.2); a.legend(); f.tight_layout(rect=(0, .02, 1, .84), w_pad=2); page(f, "Trzy algorytmy na jednym wykresie (dane rzeczywiste%s)" % (", strict + uncertain" if BOTH else ""), TEXT[1])
f, ax = plt.subplots(1, 3, figsize=(15, 6.6)); cm = matplotlib.colors.LinearSegmentedColormap.from_list("g", ["#b4ecac", "#157a37", "#04240f"]); e = np.arange(10, 66, 1.)
for a, x, y in zip(ax, ("pf", "pf", "shu"), ("shu", "reco", "reco")): kx, ky = dict(KEYS)[x], dict(KEYS)[y]; h = a.hist2d(D[kx], np.nan_to_num(D[ky], nan=-1), [e, e], cmap=cm, cmin=1); f.colorbar(h[3], ax=a, label="events"); BOTH and a.scatter(D[kx][UNC], D[ky][UNC], s=14, color=GOLD, ec="#5a4300", lw=.5, label="uncertain", zorder=3); BOTH and a.legend(loc="upper left"); a.plot([10, 65], [10, 65], "--", color="#c4161c", lw=1.5); a.set(title="%s against %s" % (NAME[y].split(" (")[0], NAME[x]), xlabel="length, %s [mm]" % NAME[x], ylabel="length, %s [mm]" % NAME[y])
f.tight_layout(rect=(0, .02, 1, .82), w_pad=2); page(f, "Porównanie event po evencie (dane rzeczywiste%s)" % (", strict + uncertain" if BOTH else ""), TEXT[2])
for i, (g, nm, tt) in enumerate((("geant", "Geant4", "zasięgi z Geant4"), ("srim", "SRIM", "zasięgi z tablic SRIM"))):
    f, ax = plt.subplots(2, 3, figsize=(15, 9.5))
    for r, k, l in zip(ax, ("O16", "C12"), ("¹⁶O", "¹²C")):
        t = MC[g, k]
        for a, (q, v) in zip(r, KEYS): one(a, t[v], COL[q], "%s: MC %s, %s ranges" % (NAME[q].split(" (")[0], l, nm), t["tLA"] + t["tLC"] if k == "O16" else t["Ltrue"])
        m = 1.3 * max(a.get_ylim()[1] for a in r); [a.set_ylim(0, m) for a in r]
    f.tight_layout(rect=(0, .015, 1, .85), h_pad=1.5, w_pad=1.5); page(f, "To samo na MC, gdzie prawda jest znana: %s, gaz zmierzony 110,9 mbar" % tt, TEXT[3 + i])
SUM = []; TX = json.load(open(S + "/tabele/teksty_inne%s.json" % SFX)) if os.path.exists(S + "/tabele/teksty_inne%s.json" % SFX) else {}; plt.rcParams.update({"font.size": 11}); inne.pages(D, MC, page, TX, SUM)
with open(S + "/tabele/mediany_parametrow%s.csv" % SFX, "w", newline="") as f: w = csv.writer(f); w.writerow(["parameter (median)", "REAL DATA", "MC 16O Geant4", "MC 16O SRIM", "MC 12C Geant4", "MC 12C SRIM"]); w.writerows([[n] + ["%.4g" % x for x in v] for n, v in SUM])
P.close(); print(NP, "pages")

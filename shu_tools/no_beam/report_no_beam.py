#!/usr/bin/env python3
"""Figures and PDF of the no-beam data, three algorithms. Usage: report_no_beam.py OUTDIR OUTPUT.pdf [PNG_PREFIX] [--texts FILE.json]
Reads OUTDIR/results_prefilter/<group>/all_events/prefilter.root, OUTDIR/{tpcReco,shu}/<RUN>-<CHUNK>.root, OUTDIR/runs.txt.
Writes OUTDIR/results_{tpcReco,shu}/<group>/{png/{lin,log}/*.png,histograms.root,events.npz}, the PDF and OUTDIR/numbers.json"""
import json, os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../report"))
from common import *
O = os.path.abspath(sys.argv[1]) + "/"; out = sys.argv[2]; PNG = sys.argv[3] if len(sys.argv) > 3 else None
X = json.load(open(O + "texts.json")) if os.path.exists(O + "texts.json") else {}
G = ("background", "AmBe_source", "likely_no_beam"); GN = {"background": "background", "AmBe_source": "AmBe_source", "likely_no_beam": "likely_no_beam"}; GC = {"background": "#2a78d6", "AmBe_source": "#eb6834", "likely_no_beam": "#1baf7a"}
A = ("prefilter", "tpcReco", "shu"); AN = {"prefilter": "prefilter", "tpcReco": "tpcReco (merge_AK)", "shu": "shu"}; AC = {"prefilter": "#1b64be", "tpcReco": "#c2302e", "shu": "#c79a1e"}
RUNS = [l.split() for l in open(O + "runs.txt")]; NUM = {}
P130 = {int(r[1]) for r in RUNS if float(r[3]) > 120}
half = lambda x: np.subtract(*np.percentile(x, [84, 16])) / 2


def load(g):
    p = add(M.read(O + "results_prefilter/%s/all_events/prefilter.root" % g)); T = {"prefilter": p}
    key = {(int(r), int(c), int(e)): i for i, (r, c, e) in enumerate(zip(p["run"], p["chunk"], p["eventID"]))}; assert len(key) == len(p["run"]); N = len(key)
    names = {"tpcReco": ["length", "charge", "cosTheta", "xVtx", "yVtx", "zVtx", "xAlphaEnd", "yAlphaEnd", "zAlphaEnd", "xCarbonEnd", "yCarbonEnd", "zCarbonEnd"]}; names["shu"] = names["tpcReco"]; time = np.zeros(N)
    for a in ("tpcReco", "shu"):
        t = {k: np.full(N, np.nan) for k in names[a] + ["max", "chargeShu"]}; ok = np.zeros(N, bool)
        for x in RUNS:
            if x[0] != g: continue
            path = "%s%s/%s-%s.root" % (O, a, x[1], x[2])
            f = uproot.open(path); r = f["trackTree"]["track"].array(library="np"); j = np.array([key[int(x[1]), int(x[2]), int(e)] for e in r["eventId"]]); assert len(set(j)) == len(j); ok[j] = True
            for k in names[a]: t[k][j] = r[k]
            if a == "shu":
                s = f["trackTree"]["shu"].array(library="np"); t["max"][j] = s["cluster_max_charge"]; t["chargeShu"][j] = s["cluster_total_charge"]; ok[j[s["skipped"] > 0]] = False; time[j] = s["deltaTimeSec"]
        t["L3"] = t["length"]; t["Q"] = (t["chargeShu"] if a == "shu" else t["charge"]) / 1e5; t["ok"] = ok & np.isfinite(t["L3"]) & (t["L3"] > 0)
        t["cut2"] = t["ok"] & (t["Q"] > 1.8) & (t["L3"] > 12); t["cosBeam"] = abs(t["cosTheta"]); t["run"], t["chunk"], t["eventID"] = p["run"], p["chunk"], p["eventID"]
        t["xmid"], t["ymid"], t["zmid"] = (0.5 * (t[c + "AlphaEnd"] + t[c + "CarbonEnd"]) for c in "xyz"); T[a] = t
    p["time"] = time; p["maxT"] = uproot.open(O + "results_prefilter/%s/all_events/prefilter.root" % g)["prefilter/maxChargeTime"].array(library="np"); p["low"] = ~np.isin(p["run"], list(P130)); return T


T = {g: load(g) for g in G}; B = add(M.read(OUT + "first_cuts/all_E826_110_nSigma2.6/prefilter.root"))      # 8.26 MeV data for comparison
for g in G: assert np.array_equal(T[g]["prefilter"]["run"], T[g]["tpcReco"]["run"])
book = Book("HIγS 2026, dane bez wiązki: prefilter, tpcReco, shu"); page = book.page
LX = {"L3": LAB["L3"], "Q": "ładunek [10⁵ ADC]", "max": "max charge [ADC]", "L2": LAB["L2"], "cosBeam": "|cos| kąta z osią wiązki", "xmid": "środek toru X [mm]", "ymid": "środek toru Y [mm]", "zmid": "środek toru Z [mm]"}
BN = {"L3": np.arange(0, 301, 5), "Q": np.arange(0, 30.1, 0.5), "max": np.arange(0, 6001, 100), "L2": np.arange(0, 701, 10), "cosBeam": np.arange(0, 1.01, 0.05), "xmid": np.arange(-170, 171, 10), "ymid": np.arange(-110, 111, 10), "zmid": np.arange(-110, 111, 10)}
VAR = {"prefilter": ("L3", "Q", "max", "L2", "cosBeam", "xmid", "ymid", "zmid"), "tpcReco": ("L3", "Q", "cosBeam", "xmid", "ymid", "zmid"), "shu": ("L3", "Q", "max", "cosBeam", "xmid", "ymid", "zmid")}
MAXL = {"prefilter": "max charge piksela [ADC]", "shu": "max charge w przekroju czasowym [ADC]"}
lab = lambda a, v: MAXL[a] if v == "max" else LX[v]
LIM = {"L3": (0, 300), "Q": (0, 30), "max": (0, 6000), "L2": (0, 700)}; BN2 = dict(BN); BN["max"] = BN2["max"]; LIMS = {a: dict(LIM) for a in A}; LIMS["shu"]["max"] = (0, 12000)
bins = lambda a, v: np.arange(0, 12001, 200) if (a, v) == ("shu", "max") else BN[v]


def one(path, draw, log):
    f, ax = plt.subplots(figsize=(6.4, 4.4)); draw(ax)
    if log == "log": ax.set_yscale("log")
    english(f); f.tight_layout(); f.savefig(path, dpi=110); plt.close(f)


for a in ("tpcReco", "shu"):          # the pre-filter figures are made by prefilter_compare.py as for 8.26 MeV
    for g in G:
        D = "%sresults_%s/%s/" % (O, a, g); [os.makedirs(D + "png/" + k, exist_ok=True) for k in ("lin", "log", "maps")]; t = T[g][a]; H1 = {}
        for v in VAR[a]:
            for c in ("ok", "cut2"):
                h = np.histogram(t[v][t[c]], bins(a, v)); H1["%s_%s" % (v, "all" if c == "ok" else "selected")] = h
                for k in ("lin", "log"): one(D + "png/%s/%s_%s.png" % (k, v, "all" if c == "ok" else "selected"), lambda ax: (ax.stairs(*h, color=AC[a], lw=1.5), ax.set_xlabel(lab(a, v)), ax.set_ylabel("zdarzenia"), ax.set_title("%s, %s, %s: %d" % (GN[g], AN[a], "wszystkie" if c == "ok" else "po cięciach", t[c].sum()), loc="left")), k)
        for x, y in (("L3", "Q"), ("Q", "max"), ("L3", "max")):
            if a == "tpcReco" and "max" in (x, y): continue
            for c in ("ok", "cut2"): one(D + "png/maps/%s_%s_%s.png" % (y, x, "all" if c == "ok" else "selected"), lambda ax: (map2(ax, t[x][t[c]], t[y][t[c]], LIMS[a][x], LIMS[a][y]), ax.set_xlabel(lab(a, x)), ax.set_ylabel(lab(a, y))), "lin")
        with uproot.recreate(D + "histograms.root") as f:
            for k, h in H1.items(): f[k] = h
        np.savez_compressed(D + "events.npz", **{k: t[k] for k in ("run", "chunk", "eventID", "ok", "cut2") + VAR[a]})

p = page("Dane bez wiązki: trzy algorytmy", False)
p.text("Dane z folderu no_beam: background, AmBe_source i likely_no_beam (bez uncertain). Każde zdarzenie policzyły trzy algorytmy: prefilter, tpcReco ze źródeł TPCReco_merge_AK i shu. Bez symulacji MC.")
p.head("Najważniejsze wyniki"); [p.item(x) for x in X.get("results", [])]
p.head("Kolory"); g_ = p.axes(0.34, n=3, gap=0.15, left=0.05)
for a, k in zip(g_, G): a.set_facecolor(GC[k]); a.set_xticks([]); a.set_yticks([]); a.grid(False); a.text(0.5, 0.5, GN[k], transform=a.transAxes, ha="center", va="center", color="white", fontsize=9, fontweight="bold")
p.y -= 0.1; p.head("Spis treści"); TOC = len(book.pages)

p = page("1. Dane i warunki pomiaru"); rows = [("Grupa", "Run", "Zdarzenia", "Czas [h]", "Zdarzeń/s", "p [mbar]", "Dryf [V]", "v [cm/µs]")]; tot = {}
for x in RUNS:
    q = T[x[0]]["prefilter"]; m = (q["run"] == int(x[1])) & (q["chunk"] == int(x[2])); dt = q["time"][m]; pos = dt > 0; sec = dt.sum() * m.sum() / max(pos.sum(), 1) or 1e-9; tot.setdefault(x[0], [0, 0]); tot[x[0]][0] += m.sum(); tot[x[0]][1] += sec
    r = x[1]; near = x[0] == "likely_no_beam"; rows.append((x[0], "%s-%s %s:%s%s" % (r[6:8], r[4:6], r[8:10], r[10:12], " cz. 2" if x[2] == "1" else ""), n(m.sum()), pl(sec / 3600, 2), pl(m.sum() / sec, 3), pl(float(x[3])) + ("*" if near else ""), pl(float(x[4]), 0) + ("*" if near else ""), pl(float(x[5]), 3)))
p.table(rows + [("razem " + g, "", n(tot[g][0]), pl(tot[g][1] / 3600, 2), pl(tot[g][0] / tot[g][1], 3), "", "", "") for g in G], (0, 1.45, 2.65, 3.45, 4.15, 4.95, 5.6, 6.2)); NUM["rate"] = {g: [int(tot[g][0]), tot[g][1] / 3600] for g in G}
p.text("* Run bez wpisu w notatkach: warunki przyjęte z najbliższego runu. Czas liczony z odstępów między zdarzeniami.", size=9)

p = page("2. Jak to policzyłem"); p.head("Algorytmy")
p.table([("Algorytm", "Program", "Ustawienia"), ("prefilter", "prefilter_scan", "2,6σ, wyspa 8%, 3. płaszczyzna 7 mm: jak dla 8,26 MeV"), ("tpcReco", "tpcReco z TPCReco_merge_AK", "algorytm standard, opcje domyślne"), ("shu", "tpcReco z TPCReco_develAK", "algorithm shu, parametry domyślne (2,8σ), ziarno 12345")], (0, 1.1, 3.2))
p.head("Cięcia")
p.item("prefilter: te same co dla 8,26 MeV, czyli Cluster charge > 180 000 ADC i avgEndpointDist > 12 mm."); p.item("tpcReco i shu nie mają avgEndpointDist. Zamiast niego używam długości 3D > 12 mm. Cięcie na ładunek jest to samo, ale każdy algorytm liczy ładunek po swojemu.")
p.head("Prędkość dryfu"); p.item("Runy z napięciem 1470 V (110 mbar) oraz 1372 i 1568 V (130 mbar) mają gotowe pliki geometrii."); p.item("Runy Am-Be miały 1328 V, a ostatni 1492 V. Dla nich nie ma pliku, więc prędkość dryfu wyznaczyłem przez interpolację w napięciu podzielonym przez ciśnienie: 0,447 i 0,500 cm/µs. To przybliżenie wpływa na Z i na długość torów."); p.item("Run 09-08 19:57 leży między runami 1328 V i 1492 V i nie ma go w notatkach. Przyjąłem 1328 V.")
p.head("Pliki z czterema kartami"); p.item("Pięć plików CoBo_… zawiera cztery karty AsAd naraz. TPCReco podaje z nich każde zdarzenie cztery razy, a z pierwszego zdarzenia gubi jedną kartę. Rozdzieliłem je na osobne karty bez zmiany danych. Na runie 31-07 60 z 61 zdarzeń daje identyczny wynik, a pierwsze jest teraz kompletne.")
p.head("Czego nie robię"); p.item("Nie rozdzielam rodzajów cząstek i nie poprawiam na skuteczność. tpcReco i shu zakładają α i ¹²C ze wspólnego wierzchołka, więc dla cząstek tła ich energie nie mają sensu. Pokazuję tylko długość, ładunek, kierunek i położenie.")

p = page("3. Ile zdarzeń zostaje po cięciach"); rows = [("Grupa", "Algorytm", "Zdarzenia", "Z torem", "Po cięciach", "Część", "Na godz.")]; NUM["cuts"] = {}
for g in G:
    for a in A: t = T[g][a]; N = len(t["ok"]); c = int(t["cut2"].sum()); rows.append((g if a == A[0] else "", AN[a], n(N), n(t["ok"].sum()), n(c), pct(c, N), pl(c / tot[g][1] * 3600, 0))); NUM["cuts"][g + "_" + a] = [N, int(t["ok"].sum()), c]
p.table(rows, (0, 1.45, 3.0, 3.85, 4.65, 5.55, 6.15)); g_ = p.axes(2.2, n=2, gap=0.7)
for i, g in enumerate(G):
    for j, a in enumerate(A): g_[0].bar(i + (j - 1) * 0.26, 100 * T[g][a]["cut2"].mean(), 0.23, color=AC[a], label=AN[a] if i == 0 else None)
g_[0].set_xticks(range(3), G, fontsize=7.5); g_[0].set_ylabel("po cięciach [%]"); g_[0].legend(fontsize=7.5); g_[0].set_ylim(0, g_[0].get_ylim()[1] * 1.3)
for g in G: h = np.histogram(T[g]["prefilter"]["Q"], np.logspace(-3, 2, 60)); step(g_[1], T[g]["prefilter"]["Q"], np.logspace(-3, 2, 60), GC[g], g, lw=1.4)
g_[1].set_xscale("log"); finish(g_[1], "Cluster charge prefiltra [10⁵ ADC]", "ułamek zdarzeń", loc="upper left"); g_[1].axvline(1.8, color=RED, lw=1); [p.item(x) for x in X.get("cuts", [])]

p = page("4. Stabilność: run po runie"); p.text("Każdy punkt to jeden run, po cięciach prefiltra. Kółka: ok. 110 mbar, kwadraty: 131 mbar.", after=0); g_ = p.grid(2, 1, 2.3, vgap=1.0); PER = []
for x in RUNS:
    q = T[x[0]]["prefilter"]; m = (q["run"] == int(x[1])) & (q["chunk"] == int(x[2])); s = m & q["cut2"]; dt = q["time"][m]; h = dt.sum() * m.sum() / (dt > 0).sum() / 3600
    PER.append((x[1] + x[2], x[0], float(x[3]) > 120, s.sum() / h, s.sum() ** 0.5 / h, float(np.median(q["Q"][s] * 1e5 / q["L3"][s]))))
PER.sort(); NUM["per_run"] = [[a, b, float(c), float(d), e] for a, b, _, c, d, e in PER]; seen = set()
for i, (r, g, hp, rate, err, dq) in enumerate(PER):
    k = dict(color=GC[g], marker="s" if hp else "o", ms=6, ls="none", label=None if g in seen else g); seen.add(g); np.ravel(g_)[0].plot(i, dq / 1e3, **k); np.ravel(g_)[1].errorbar(i, rate, err, **k)
for b, y in zip(np.ravel(g_), ("ładunek na mm [10³ ADC/mm], mediana", "zdarzenia po cięciach na godzinę")): b.set_xticks(range(len(PER)), ["%s-%s %s:%s" % (r[6:8], r[4:6], r[8:10], r[10:12]) for r, *_ in PER], rotation=60, ha="right", fontsize=7); finish(b, "", y, legend=b is np.ravel(g_)[0], loc="lower right"); b.set_ylim(0, None)
p.y -= 0.1; [p.item(x) for x in X.get("stable", [])]
NO = 5
for a in A:
    for i, g in enumerate(G):
        t = T[g][a]; mp = MAPS if a == "prefilter" else ((("L3", "Q"),) if a == "tpcReco" else MAPS[:3])
        if a == "tpcReco":
            if i == 0: p = page("%d. %s: ładunek i długość" % (NO, AN[a])); g_ = p.grid(3, 2, 1.95, hgap=0.65)
            row = g_[i]
            for b, c in zip(row, ("ok", "cut2")): m = t[c]; map2(b, t["L3"][m], t["Q"][m], LIMS[a]["L3"], LIMS[a]["Q"]); b.set_title("%s, %s: %s" % (g, "przed" if c == "ok" else "po", n(m.sum())), loc="left", fontsize=8.5); b.set_xlabel(LX["L3"], fontsize=8.5); b.set_ylabel(LX["Q"], fontsize=8.5); b.tick_params(labelsize=8)
            continue
        p = page("%d. %s: ładunek, max charge i długość" % (NO, AN[a]) if i == 0 else "%s: %s" % (AN[a], g), i == 0); p.text("%s. Lewa kolumna: przed cięciami (%s), prawa: po cięciach (%s). Skala kolorów jest logarytmiczna." % (g, n(t["ok"].sum()), n(t["cut2"].sum())), after=0)
        g_ = p.grid(len(mp), 2, 1.05 if a == "prefilter" else 1.95, hgap=0.65, vgap=0.47 if a == "prefilter" else 0.6)
        for row, (x, y) in zip(g_, mp):
            for b, c in zip(row, ("ok", "cut2")): m = t[c]; map2(b, t[x][m], t[y][m], LIMS[a][x], LIMS[a][y]); b.set_xlabel(lab(a, x), fontsize=8); b.set_ylabel({"max": "max charge [ADC]"}.get(y, LX[y]), fontsize=8); b.tick_params(labelsize=7.5)
    NO += 1
    p = page("%s: rozkłady po cięciach" % AN[a], False); p.text("Porównanie grup. Każdy rozkład ma sumę 1. Lewa kolumna: skala liniowa, prawa: logarytmiczna.", after=0); vs = [v for v in VAR[a] if v in ("L3", "Q", "max", "L2")]; g_ = p.grid(len(vs), 2, {2: 2.4, 3: 2.0, 4: 1.5}[len(vs)], hgap=0.65, vgap=0.52)
    for row, v in zip(g_, vs):
        for k, b in enumerate(row):
            for g in G: step(b, T[g][a][v][T[g][a]["cut2"]], bins(a, v), GC[g], g, lw=1.3)
            finish(b, lab(a, v), "ułamek zdarzeń", legend=k == 0 and v == "L3")
            if k: b.set_yscale("log"); b.set_ylim(2e-4, None)
    p.table([("Mediana (16% – 84%) po cięciach",) + G] + [(lab(a, v),) + tuple(rng(T[g][a][v][T[g][a]["cut2"]], 0 if v in ("max", "L2") else 1) for g in G) for v in vs], (0, 2.5, 4.0, 5.45)); NUM["median_" + a] = {g: {v: float(np.median(T[g][a][v][T[g][a]["cut2"]])) for v in vs} for g in G}
    p = page("%s: kierunek i położenie po cięciach" % AN[a], False); g_ = p.grid(2, 2, 2.3, hgap=0.65)
    for b, v in zip(np.ravel(g_), ("cosBeam", "xmid", "ymid", "zmid")):
        for g in G: step(b, T[g][a][v][T[g][a]["cut2"]], BN[v], GC[g], g, lw=1.3)
        finish(b, LX[v], "ułamek zdarzeń", legend=v == "cosBeam", loc="upper right"); b.set_ylim(0, b.get_ylim()[1] * (1.35 if v == "cosBeam" else 1.03))
    p.text("X biegnie wzdłuż wiązki, Z wzdłuż dryfu. Położenie to środek między końcami toru; tory dłuższe niż okno czasu są ucięte." , size=9)

p = page("%d. Te same zdarzenia w trzech algorytmach" % NO); NO += 1; p.text("Zdarzenia po cięciach prefiltra, wszystkie trzy grupy razem.", after=0); C = {}
for a in A: C[a] = {k: np.concatenate([T[g][a][k] for g in G]) for k in ("L3", "Q", "ok", "cut2")}
g_ = p.grid(2, 2, 2.1, hgap=0.65); rows = [("Porównanie z prefiltrem", "Zdarzenia", "Δ długości [mm]", "|Δ| < 5 mm", "|Δ| < 15 mm", "ładunek")]; NUM["agree"] = {}
for i, a in enumerate(("tpcReco", "shu")):
    m = C["prefilter"]["cut2"] & C[a]["ok"]; dl = (C[a]["L3"] - C["prefilter"]["L3"])[m]; q = (C[a]["Q"] / C["prefilter"]["Q"])[m]; map2(g_[0][i], C["prefilter"]["L3"][m], C[a]["L3"][m], (0, 300), (0, 300)); g_[0][i].plot([0, 300], [0, 300], color=RED, lw=0.8); g_[0][i].set_xlabel("prefilter: długość 3D [mm]", fontsize=8.5); g_[0][i].set_ylabel(AN[a] + ": długość [mm]", fontsize=8.5); g_[0][i].tick_params(labelsize=8)
    step(g_[1][0], dl, np.arange(-40, 40.1, 1), AC[a], a, lw=1.4); step(g_[1][1], q, np.arange(0, 2.01, 0.04), AC[a], a, lw=1.4); rows.append((AN[a], n(m.sum()), rng(dl), pct((abs(dl) < 5).sum(), len(dl)), pct((abs(dl) < 15).sum(), len(dl)), rng(q, 2))); NUM["agree"][a] = [float(np.median(dl)), float((abs(dl) < 5).mean()), float((abs(dl) < 15).mean()), float(np.median(q))]
finish(g_[1][0], "długość: algorytm − prefilter [mm]", "ułamek zdarzeń", loc="upper left"); finish(g_[1][1], "ładunek: algorytm / prefilter", "ułamek zdarzeń", loc="upper left"); p.table(rows, (0, 1.7, 2.5, 3.9, 4.75, 5.65)); [p.item(x) for x in X.get("agree", [])]

p = page("%d. Trzy algorytmy, każda grupa osobno" % NO); NO += 1; g_ = p.grid(3, 2, 1.95, hgap=0.65)
for row, g in zip(g_, G):
    for b, v in zip(row, ("L3", "Q")):
        for a in A: b.stairs(np.histogram(T[g][a][v][T[g][a]["cut2"]], BN[v])[0], BN[v], color=AC[a], lw=1.3, label=AN[a])
        finish(b, LX[v], "zdarzenia"); b.set_title(g, loc="left", fontsize=9)
p.text("Po cięciach każdego algorytmu. Liczba zdarzeń na bin, bez normalizacji.", size=9)

p = page("%d. Tło a dane 8,26 MeV" % NO); NO += 1; p.text("Prefilter z tymi samymi cięciami. Tylko runy bez wiązki z ciśnieniem ok. 110 mbar, bo przy 131 mbar tory są krótsze. Dane 8,26 MeV: %s zdarzeń po cięciach." % n(B["cut2"].sum()), after=0); g_ = p.grid(3, 2, 1.8, hgap=0.65)
S_ = {g: {k: v[T[g]["prefilter"]["low"]] for k, v in T[g]["prefilter"].items() if isinstance(v, np.ndarray)} for g in G}; NUM["dots"] = {}
for row, v, bb in zip(g_, ("L3", "Q", "max"), (np.arange(0, 201, 4), np.arange(0, 30.1, 0.5), np.arange(0, 6001, 100))):
    for k, b in enumerate(row):
        step(b, B[v][B["cut2"]], bb, "#8a8a8a", "8,26 MeV", True); [step(b, S_[g][v][S_[g]["cut2"]], bb, GC[g], g, lw=1.3) for g in G]; finish(b, lab("prefilter", v), "ułamek zdarzeń", legend=v == "L3" and k == 0)
        if k: b.set_yscale("log"); b.set_ylim(2e-4, None)
rows = [("Prefilter, ok. 110 mbar", "Zdarzenia", "Po cięciach", "Kropki", "Całe w detektorze", "50 – 65 mm")]
for g, t in [("8,26 MeV", B)] + [(g, S_[g]) for g in G]: q = t["contained"]; k = is_dot(t) & (t["Q"] > 0.7) & (t["Q"] < 1.7) & (t["L3"] < 13); w = q & (t["L3"] > 50) & (t["L3"] < 65); N = len(t["ok"]); NUM["dots"][g] = [N, int(t["cut2"].sum()), int(k.sum()), int(q.sum()), int(w.sum())]; rows.append((g, n(N), "%s (%s)" % (n(t["cut2"].sum()), pct(t["cut2"].sum(), N)), "%s (%s)" % (n(k.sum()), pct(k.sum(), N)), "%s (%s)" % (n(q.sum()), pct(q.sum(), N)), "%s (%s)" % (n(w.sum()), pct(w.sum(), max(q.sum(), 1)))))
p.table(rows, (0, 1.5, 2.25, 3.35, 4.55, 5.8)); p.text("Kropki: poniżej obu progów, ładunek 70 000 – 170 000 ADC, długość < 13 mm. Ostatnia kolumna: część torów całych w detektorze o długości pików z danych 8,26 MeV.", size=9); [p.item(x) for x in X.get("beam", [])]

p = page("%d. Ciśnienie: 110 i 131 mbar" % NO); NO += 1; g_ = p.axes(2.4, n=2, gap=0.7); t = T["background"]["prefilter"]; rows = [("background, prefilter", "Zdarzenia", "Po cięciach", "długość 3D [mm]", "ładunek [10⁵ ADC]")]
for m, c, nm in ((t["low"], "#2a78d6", "110 mbar"), (~t["low"], "#0e3d7e", "131 mbar")): q = m & t["cut2"]; step(g_[0], t["L3"][q], BN["L3"], c, nm, lw=1.4); step(g_[1], t["Q"][q], BN["Q"], c, nm, lw=1.4); rows.append((nm, n(m.sum()), "%s (%s)" % (n(q.sum()), pct(q.sum(), m.sum())), rng(t["L3"][q]), rng(t["Q"][q])))
finish(g_[0], LX["L3"], "ułamek zdarzeń"); finish(g_[1], LX["Q"], "ułamek zdarzeń"); p.table(rows, (0, 1.6, 2.5, 3.75, 5.5)); [p.item(x) for x in X.get("pressure", [])]
p.head("Ograniczenia"); [p.item(x) for x in X.get("limits", [])]
p = page("%d. Gdzie są wyniki" % NO); p.table([("Folder w shu_output/no_beam/", "Zawartość")] + [tuple(x) for x in X.get("files", [])], (0, 3.6)); p.head("Polecenia"); p.formula([c.replace("$", r"\$") for c in X.get("commands", ["-"])])
book.contents(TOC); book.save(out, PNG); json.dump(NUM, open(O + "numbers.json", "w"), indent=1)

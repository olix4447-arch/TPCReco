#!/usr/bin/env python3
"""PDF (in Polish) that explains the endpoints, the 2D and 3D pictures and thirdPlaneResidual with two real events.
Usage: make_endpoint_pdf.py OUTPUT.pdf [PNG_PREFIX]      numbers and pixels are read from the pre-filter output"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../report"))
from labels_en import english
import numpy as np
import uproot
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import LinearSegmentedColormap

OUT = "/home/jovyan/HIgS_analysis/shu_output/"
NEW = OUT + "first_cuts/all_E826_110_third_plane/"
TYPICAL, FLAT = (20260820112857, 0, 848), (20260819180141, 1, 4233)
INK, MUTED, GRID = "#191919", "#666666", "#dddddd"
C1, C2, BAD, GOOD = "#1b64be", "#e0601c", "#c2302e", "#0a8f6c"
CMAP = LinearSegmentedColormap.from_list("b", ["#d5dde6", "#7d92a8", "#2f4256"])
A = np.array([[0.0, 1.0], [np.sqrt(3) / 2, -0.5], [-np.sqrt(3) / 2, -0.5]])
plt.rcParams.update({"font.family": ["Liberation Sans", "DejaVu Sans"], "font.size": 9, "pdf.fonttype": 42, "axes.edgecolor": MUTED,
                     "axes.labelcolor": INK, "text.color": INK, "xtick.color": MUTED, "ytick.color": MUTED, "axes.grid": True,
                     "grid.color": GRID, "grid.linewidth": 0.5, "axes.axisbelow": True, "axes.titlesize": 9.5,
                     "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False})
W, H, LEFT, WIDTH = 8.27, 11.69, 0.75, 6.77     # A4 [inch]


def pl(v, d=1):
    return ("%.*f" % (d, v + 0.0)).replace(".", ",").replace("-", "−")


class Event:
    def __init__(self, key, tree):
        run, chunk, ev = key
        i = np.flatnonzero((tree["run"] == run) & (tree["chunk"] == chunk) & (tree["eventID"] == ev))[0]
        self.v = {k: tree[k][i] for k in tree}; self.key = key
        assert self.v["pairCode"] == 0       # both examples: pair UV, third plane W
        self.T = np.array([[self.v["endpoint%d%s_time" % (e, p)] for e in (1, 2)] for p in "UVW"], float)
        self.S = np.array([[self.v["endpoint%d%s_strip" % (e, p)] for e in (1, 2)] for p in "UVW"], float)
        with uproot.open(OUT + "runs_E826/%d/prefilter_C%d/prefilter_C%d.root" % (run, chunk, chunk)) as f:
            t = f["prefilterTree"]; j = int(np.flatnonzero(t["eventID"].array(library="np") == ev)[0])
            self.pix = [t[k].array(library="np", entry_start=j, entry_stop=j + 1)[0] for k in ("pixelPlane", "pixelTime", "pixelStrip", "dQ")]

    def dist(self, cross):
        return np.hypot(self.T[0, 0] - self.T[1, 1 if cross else 0], self.T[0, 1] - self.T[1, 0 if cross else 1])

    def solve(self, cross):
        """ends (2, 3), prediction in W (2: time, strip), measured ends in the matching order, mean distance, length"""
        e3 = []
        for e in (0, 1):
            f = 1 - e if cross else e
            e3.append(np.append(np.linalg.solve(A[:2], [self.S[0, e], self.S[1, f]]), 0.5 * (self.T[0, e] + self.T[1, f])))
        e3 = np.array(e3); pred = np.column_stack([e3[:, 2], e3[:, :2] @ A[2]])
        meas = np.column_stack([self.T[2], self.S[2]])
        best = min((meas, meas[::-1]), key=lambda m: np.hypot(*(pred - m).T).mean())
        return e3, pred, best, np.hypot(*(pred - best).T), np.linalg.norm(e3[0] - e3[1])


class Page:
    def __init__(self, title, number):
        self.fig = plt.figure(figsize=(W, H)); self.y = H - 0.8
        self.fig.text(LEFT / W, self.y / H, title, fontsize=16, fontweight="bold", va="top"); self.y -= 0.42
        self.fig.text(1 - LEFT / W, 0.4 / H, str(number), fontsize=8.5, color=MUTED, ha="right")
        self.fig.text(LEFT / W, 0.4 / H, "HIγS 2026, 8,26 MeV, prefiltr: końce toru, obrazy 2D i 3D", fontsize=8.5, color=MUTED)
        self.renderer = self.fig.canvas.get_renderer()

    def width(self, s, size, weight="normal"):
        t = self.fig.text(0, 0, s, fontsize=size, fontweight=weight); w = t.get_window_extent(self.renderer).width / self.fig.dpi
        t.remove(); return w

    def head(self, s):
        self.y -= 0.08; self.fig.text(LEFT / W, self.y / H, s, fontsize=12, fontweight="bold", va="top", color=C1); self.y -= 0.28

    def text(self, s, size=10, indent=0.0, bullet="", after=0.09, color=INK):
        lines, line = [], ""
        for w in s.split(" "):
            if line and self.width(line + " " + w, size) > WIDTH - indent: lines.append(line); line = w
            else: line = (line + " " + w).strip()
        lines.append(line); step = size * 1.42 / 72
        if bullet: self.fig.text((LEFT + indent - 0.2) / W, self.y / H, bullet, fontsize=size, va="top", color=color)
        for l in lines:
            self.fig.text((LEFT + indent) / W, self.y / H, l, fontsize=size, va="top", color=color); self.y -= step
        self.y -= after

    def item(self, s, bullet="•"):
        self.text(s, indent=0.25, bullet=bullet, after=0.05)

    def formula(self, lines):
        h = 0.21 * len(lines) + 0.12
        self.fig.add_artist(plt.Rectangle((LEFT / W, (self.y - h) / H), WIDTH / W, h / H, transform=self.fig.transFigure, color="#f1f4f7", zorder=-1))
        for k, l in enumerate(lines):
            self.fig.text((LEFT + 0.2) / W, (self.y - 0.08 - 0.21 * k) / H, l, fontsize=10, va="top", family="DejaVu Sans Mono")
        self.y -= h + 0.12

    def table(self, rows, cols, bold=()):
        """cols: x position of every column [inch]; the first row is the header"""
        for i, row in enumerate(rows):
            for x, c in zip(cols, row):
                self.fig.text((LEFT + x) / W, self.y / H, c, fontsize=9.2, va="top", fontweight="bold" if i == 0 or i in bold else "normal")
            self.y -= 0.2
            self.fig.add_artist(plt.Line2D([LEFT / W, 1 - LEFT / W], [(self.y + 0.035) / H] * 2, color=MUTED if i == 0 else GRID, lw=0.8 if i == 0 else 0.5))
            self.y -= 0.03
        self.y -= 0.1

    def axes(self, height, n=1, gap=0.6, left=0.5, below=0.62, above=0.25, ratios=None, **kw):
        r = np.array(ratios or [1] * n, float); w = (WIDTH - left - kw.get('right', 0) - gap * (n - 1)) * r / r.sum(); x = LEFT + left; out = []
        self.y -= above
        for k in range(n):
            k3 = kw.get("proj", [None] * n)[k]
            out.append(self.fig.add_axes((x / W, (self.y - height) / H, w[k] / W, height / H), projection=k3)); x += w[k] + gap
        self.y -= height + below
        return out if n > 1 else out[0]


def plane_map(ax, ev, k, ends=True):
    p, t, s, q = ev.pix; m = p == k
    ax.scatter(t[m], s[m], c=q[m], cmap=CMAP, s=5, marker="s", linewidths=0)
    if ends:
        for e, c in ((0, C1), (1, C2)):
            ax.plot(ev.T[k, e], ev.S[k, e], "o", ms=9, mfc="none", mec=c, mew=2)
    ax.set_xlabel("czas = Z [mm]"); ax.set_ylabel("pasek %s [mm]" % "UVW"[k])


def main():
    tree = uproot.open(NEW + "prefilter.root")["prefilter"].arrays(library="np")
    a, b = Event(TYPICAL, tree), Event(FLAT, tree)
    # numbers of this document against the stored ones
    for ev, cross in ((a, bool(a.v["endsSwapped"])), (b, True)):
        e3, _, _, d, L = ev.solve(cross)
        assert abs(d.mean() - ev.v["thirdPlaneResidual"]) < 1e-6 and abs(L - ev.v["endpointDist3D"]) < 1e-6
    assert abs(b.solve(False)[3].mean() - b.v["thirdPlaneResidual_timeOnly"]) < 1e-6 and not a.v["endsSwapped"]
    pages = []

    # ---- 1
    p = Page("Jak z trzech płaszczyzn powstaje tor 3D", 1)
    p.text("Detektor nie mierzy punktu (X, Y, Z). Każda z trzech płaszczyzn pasków (U, V, W) mierzy tylko numer paska i czas. "
           "Prefiltr składa z tego tor w sześciu krokach:", after=0.1)
    for k, s in enumerate(("W każdej płaszczyźnie zostaje jedna wyspa pikseli, czyli ślad toru.",
                           "W każdej wyspie wybierane są dwa najdalsze piksele: to końce toru w tej płaszczyźnie.",
                           "Czas mówi, który koniec z jednej płaszczyzny odpowiada któremu końcowi z drugiej.",
                           "Z dwóch pasków wychodzi punkt XY, a z czasu Z. To daje koniec toru w 3D.",
                           "Dwa końce połączone odcinkiem to tor 3D. Jego widok z góry to obraz 2D (XY).",
                           "Trzecia płaszczyzna sprawdza wynik. Miarą zgodności jest thirdPlaneResidual.")):
        p.item(s, "%d." % (k + 1))
    p.head("Dlaczego jedna płaszczyzna nie wystarcza")
    p.text("Pasek jest linią, a nie punktem. Jeśli pasek U zebrał ładunek, wiadomo tylko, że cząstka była gdzieś nad tą linią. "
           "Dopiero przecięcie z paskiem drugiej płaszczyzny wyznacza jedno miejsce. Trzeci pasek nie jest już potrzebny do obliczenia, "
           "ale powinien przejść przez ten sam punkt.")
    ax = p.axes(2.6, 3, gap=0.45, left=0.45, above=0.1, below=0.5)
    pt = a.solve(False)[0][0]; x = np.array([-170, 170.])
    lines = [(lambda x: 0 * x + pt[1], "U", INK, "-"), (lambda x: (A[1, 0] * x - A[1] @ pt[:2]) / 0.5, "V", INK, "--"), (lambda x: (A[2, 0] * x - A[2] @ pt[:2]) / 0.5, "W", INK, ":")]
    for k, t in enumerate(("Jeden pasek: cała linia", "Dwa paski: jeden punkt", "Trzeci pasek: kontrola")):
        for f, n, c, ls in lines[:k + 1]:
            ax[k].plot(x, f(x), color=c, ls=ls, lw=1.5, label="pasek " + n)
        if k: ax[k].plot(pt[0], pt[1], "o", ms=8, color=C1)
        ax[k].set(xlim=(20, 140), ylim=(-45, 105), title=t, xlabel="X [mm]", aspect="equal"); ax[k].legend(loc="upper center", bbox_to_anchor=(0.51, 1.02), fontsize=7.5, handlelength=1.6, labelspacing=0.3)
    ax[0].set_ylabel("Y [mm]")
    p.text("Położenie paska i współrzędne XY (w mm) wiążą wzory:")
    p.formula(["U = Y", "V =  0,866·X − 0,5·Y", "W = −0,866·X − 0,5·Y"])
    p.text("Czas nie zależy od płaszczyzny: elektrony dryfują do wszystkich pasków jednakowo długo. Dlatego oś czasu, przeliczona "
           "na milimetry, to od razu współrzędna Z, wspólna dla U, V i W.")
    pages.append(p)

    # ---- 2
    p = Page("Kroki 1 i 2: wyspa pikseli i jej końce", 2)
    p.text("Przykład: run %d, chunk %d, zdarzenie %d. Każdy znacznik to piksel (czas × pasek), który został po odszumianiu; im ciemniejszy, "
           "tym większy ładunek. Kółka to znalezione końce." % a.key)
    ax = p.axes(2.5, 3, gap=0.62)
    for k in range(3):
        plane_map(ax[k], a, k); ax[k].set_title("Płaszczyzna " + "UVW"[k]); ax[k].margins(0.12)
        for e, c in ((0, C1), (1, C2)):
            left = e == 0
            ax[k].annotate(str(e + 1), (a.T[k, e], a.S[k, e]), xytext=(0, 9 if a.S[k, e] > a.S[k, 1 - e] else -9), textcoords="offset points",
                           ha="center", va="bottom" if a.S[k, e] > a.S[k, 1 - e] else "top", color=c, fontweight="bold")
    p.head("Co zostaje na mapie")
    p.item("Próg: zerowane są piksele poniżej średniej + 2,8 sigma danej mapy.")
    p.item("Wyspa: piksele powyżej 8% maksimum, stykające się bokami. Zostaje tylko wyspa o największej liczbie pikseli.")
    p.head("Jak wybierane są końce")
    p.text("Program liczy odległość między każdymi dwoma pikselami wyspy (w mm, czas i pasek razem) i bierze parę najbardziej oddaloną. "
           "Nie ma tu dopasowania prostej ani losowania. Końcem jest zawsze środek konkretnego piksela.")
    p.table([["Płaszczyzna", "Koniec 1: pasek; czas [mm]", "Koniec 2: pasek; czas [mm]"]] +
            [["UVW"[k]] + ["%s; %s" % (pl(a.S[k, e]), pl(a.T[k, e])) for e in (0, 1)] for k in range(3)], (0, 1.4, 4.0))
    p.text("Numer końca oznacza tylko kolejność: 1 to koniec o mniejszym czasie. Nie mówi, czy jest to alfa, czy węgiel.")
    p.head("O czym pamiętać")
    p.item("Końce leżą na brzegu wyspy, więc długość zawiera też szerokość śladu. Klaster będący okrągłą plamką też dostanie „długość” ok. 10 mm.")
    p.item("Jeden zbłąkany piksel połączony z wyspą przesuwa koniec.")
    p.item("Jeśli tor dzieli się na dwie wyspy, zostaje tylko większa i tor wychodzi za krótki.")
    pages.append(p)

    # ---- 3
    p = Page("Krok 3: który koniec z którym", 3)
    p.text("Ten sam koniec toru ma ten sam czas w każdej płaszczyźnie. Dla pary płaszczyzn są dwa możliwe połączenia: "
           "proste (1 z 1, 2 z 2) i odwrotne (1 z 2, 2 z 1). Dla każdego liczona jest niezgodność czasów:")
    p.formula(["d = √(Δt₁² + Δt₂²)      Δt₁, Δt₂: różnice czasu połączonych końców [mm]"])
    p.text("Tak sprawdzane są trzy pary płaszczyzn (UV, UW, VW) po dwa połączenia. Najmniejsze d wskazuje parę płaszczyzn i połączenie. "
           "W obu przykładach wygrywa para UV. Rysunki pokazują czasy końców w U i V: proste połączenie linią ciągłą, odwrotne przerywaną.")
    ax = p.axes(1.75, 2, gap=0.5, left=0.35)
    for q, ev, t in ((ax[0], a, "Zwykły tor: czasy końców są różne"), (ax[1], b, "Tor prawie poziomy: czasy prawie równe")):
        for e, c in ((0, C1), (1, C2)):
            q.plot([ev.T[0, e], ev.T[1, e]], [1, 0], color=INK, lw=1.6); q.plot([ev.T[0, e], ev.T[1, 1 - e]], [1, 0], color=MUTED, lw=1.2, ls="--")
            for k in (0, 1):
                q.plot(ev.T[k, e], 1 - k, "o", ms=9, color=c, zorder=3)
                q.annotate(str(e + 1), (ev.T[k, e], 1 - k), xytext=(0, 8 if k == 0 else -8), textcoords="offset points", ha="center", va="bottom" if k == 0 else "top", color=c, fontweight="bold")
        m = ev.T[:2].mean(); q.set(xlim=(m - 25, m + 25), ylim=(-0.45, 1.45), title=t, xlabel="czas = Z [mm]"); q.set_yticks([1, 0], ["U", "V"])
    p.table([["Zdarzenie", "d proste", "d odwrotne", "Różnica", "Wniosek"],
             ["zwykłe (%d)" % a.key[2], pl(a.dist(False), 2) + " mm", pl(a.dist(True), 2) + " mm", pl(a.dist(True) - a.dist(False)) + " mm", "czas rozstrzyga: połączenie proste"],
             ["prawie poziome (%d)" % b.key[2], pl(b.dist(False), 2) + " mm", pl(b.dist(True), 2) + " mm", pl(b.dist(True) - b.dist(False)) + " mm", "czas nie daje pewności"]], (0, 1.6, 2.5, 3.5, 4.35))
    p.head("Co, gdy czas nie rozstrzyga")
    p.text("Oś w obu rysunkach ma tę samą długość. Po prawej wszystkie cztery punkty leżą obok siebie, a oba połączenia różnią się tylko "
           "o ok. 2 mm. Dlatego obowiązuje reguła:")
    p.item("różnica obu d wynosi co najmniej 7 mm: decyduje czas;")
    p.item("różnica jest mniejsza niż 7 mm: decyduje trzecia płaszczyzna (krok 6).")
    p.y -= 0.05
    n = int(np.sum(tree["skipped"] == 0)); byThird = int(np.sum((tree["skipped"] == 0) & (tree["pairingTimeGap"] < 7))); ch = int(tree["pairingChanged"].sum())
    sp = lambda v: "{:,}".format(v).replace(",", " ")
    p.text("Trzecia płaszczyzna decydowała w %s z %s zdarzeń, a zmieniła wybór w %s. Wynik nigdy nie jest losowy: te same dane zawsze dają "
           "to samo połączenie. Wcześniejsza wersja (folder all_E826_110) używała tylko czasu." % (sp(byThird), sp(n), sp(ch)))
    pages.append(p)

    # ---- 4
    e3, _, _, _, L = a.solve(False)
    p = Page("Kroki 4 i 5: punkt 3D, obraz XY i tor", 4)
    p.text("Dla zwykłego zdarzenia (%d) koniec 1 z U łączy się z końcem 1 z V. Z pasków wychodzi X i Y, z czasów Z:" % a.key[2])
    u, v = a.S[0, 0], a.S[1, 0]
    p.formula(["Y = U                 = %s mm" % pl(u), "X = (V + U/2) / 0,866 = (%s + %s) / 0,866 = %s mm" % (pl(v), pl(u / 2, 2), pl(e3[0, 0])),
               "Z = (czas U + czas V) / 2 = (%s %s) / 2 = %s mm" % (pl(a.T[0, 0]), pl(a.T[1, 0]).replace("−", "− "), pl(e3[0, 2]))])
    p.table([["", "X [mm]", "Y [mm]", "Z [mm]"]] + [["Koniec %d" % (e + 1)] + [pl(c) for c in e3[e]] for e in (0, 1)], (0, 1.6, 3.0, 4.4))
    ax = p.axes(3.0, 2, gap=0.35, left=0.5, proj=[None, "3d"], ratios=[1, 1.0], right=0.35)
    q = ax[0]; x = np.array([-20, 160.])
    for e, c in ((0, C1), (1, C2)):
        q.plot(x, 0 * x + a.S[0, e], color=c, lw=0.9); q.plot(x, (A[1, 0] * x - a.S[1, e]) / 0.5, color=c, lw=0.9, ls="--")
        q.annotate("koniec %d" % (e + 1), e3[e, :2], xytext=(9, 7) if e == 0 else (-9, -14), textcoords="offset points", color=c, fontweight="bold", ha="left" if e == 0 else "right")
    q.plot(e3[:, 0], e3[:, 1], color=INK, lw=2.6); q.scatter(e3[:, 0], e3[:, 1], c=[C1, C2], s=55, zorder=3)
    c = e3.mean(0); q.set(xlim=(c[0] - 42, c[0] + 42), ylim=(c[1] - 45, c[1] + 45), aspect="equal", xlabel="X [mm]", ylabel="Y [mm]", title="Obraz 2D (XY): ciągłe U, przerywane V")
    q = ax[1]; floor = -60
    q.plot(*e3.T, color=INK, lw=2.6); q.plot(e3[:, 0], e3[:, 1], [floor] * 2, color=MUTED, lw=1.8, ls="--")
    for e, c in ((0, C1), (1, C2)):
        q.scatter(*e3[e], color=c, s=45, depthshade=False); q.plot([e3[e, 0]] * 2, [e3[e, 1]] * 2, [floor, e3[e, 2]], color=c, lw=0.8, ls=":")
        q.text(e3[e, 0], e3[e, 1], e3[e, 2] + 9, "koniec %d" % (e + 1), color=c, fontweight="bold", ha="center")
    q.set(xlim=(20, 105), ylim=(-30, 50), zlim=(floor, 15), title="Tor 3D i jego rzut na XY (przerywany)"); q.set_xlabel("X [mm]"); q.set_ylabel("Y [mm]"); q.set_zlabel("Z [mm]")
    q.view_init(22, -60); q.tick_params(labelsize=7.5); q.locator_params(nbins=5)
    p.text("Długość toru to odległość obu końców: endpointDist3D = %s mm. Środek toru to połowa odcinka." % pl(L))
    p.head("Co jest pomiarem, a co obliczeniem")
    p.table([["Obraz", "Skąd pochodzi"], ["Mapy U, V, W (czas × pasek)", "pomiar: każdy piksel ma zmierzony ładunek"],
             ["Obraz 2D (XY)", "obliczenie: dwa końce i odcinek między nimi, Z pominięte"], ["Tor 3D", "obliczenie: ten sam odcinek z dodanym Z"]], (0, 2.6))
    p.text("Obraz XY nie jest sumą ani nałożeniem map. Z całej wyspy trafiają do niego tylko dwa końce, więc nie pokazuje rozkładu "
           "ładunku, a zakrzywiony tor i tak będzie na nim prosty.")
    pages.append(p)

    # ---- 5
    p = Page("Krok 6: kontrola, czyli thirdPlaneResidual", 5)
    p.text("Tor policzono z U i V. Płaszczyzna W widziała ten sam tor, ale nie brała udziału w obliczeniu, więc może je sprawdzić. "
           "Z każdego końca 3D liczone jest miejsce, w którym W powinna go zobaczyć, i porównywane z końcem, który W naprawdę zmierzyła:")
    p.formula(["pasek przewidziany = −0,866·X − 0,5·Y        czas przewidziany = Z", "odległość = √(różnica pasków² + różnica czasów²)      [mm]", "thirdPlaneResidual = średnia z odległości obu końców"])
    p.text("Przykład: tor prawie poziomy (run %d, chunk %d, zdarzenie %d). Kółka to końce zmierzone w W, krzyżyki to przewidywania. "
           "Kreska między nimi to odległość, o którą chodzi." % b.key)
    ax = p.axes(2.6, 2, above=0.35, gap=0.65)
    rows = [["Połączenie U z V", "Koniec", "Pasek W: przew. / zmierz.", "Czas: przew. / zmierz.", "Odległość"]]
    for q, cross, name, col in ((ax[0], False, "proste", BAD), (ax[1], True, "odwrotne", GOOD)):
        _, pred, meas, d, L = b.solve(cross)
        k, t, s, w = b.pix; m = k == 2
        q.scatter(t[m], s[m], c=w[m], cmap=CMAP, s=6, marker="s", linewidths=0)
        for e in (0, 1):
            q.plot([pred[e, 0], meas[e, 0]], [pred[e, 1], meas[e, 1]], color=col, lw=2)
            rows.append([name if e == 0 else "", str(e + 1), "%s / %s" % (pl(pred[e, 1]), pl(meas[e, 1])), "%s / %s" % (pl(pred[e, 0]), pl(meas[e, 0])), pl(d[e]) + " mm"])
        q.plot(meas[:, 0], meas[:, 1], "o", ms=10, mfc="none", mec=INK, mew=1.8, ls="", label="zmierzone"); q.plot(pred[:, 0], pred[:, 1], "x", ms=9, mew=2.4, color=col, ls="", label="przewidziane")
        q.set(xlim=(-52, -20), ylim=(-32, 82), xlabel="czas = Z [mm]", ylabel="pasek W [mm]", title="Połączenie %s\nresidual %s mm, długość %s mm" % (name, pl(d.mean()), pl(L)))
        q.legend(loc="center left", fontsize=8.5)
    p.table(rows, (0, 1.35, 2.0, 3.95, 5.75))
    p.text("Połączenie proste ma minimalnie lepszy czas, ale przewiduje w W końce, których tam nie ma. Odwrotne zgadza się z pomiarem, "
           "więc zostaje wybrane, a długość spada z %s do %s mm." % (pl(b.solve(False)[4]), pl(b.solve(True)[4])))
    ok = tree["skipped"] == 0; r = tree["thirdPlaneResidual"][ok]
    p.head("Jak czytać wartość")
    p.item("1–2 mm: dobrze. Zera nie należy oczekiwać, bo paski są co 1,5 mm. Mediana wszystkich zdarzeń to %s mm, a %s%% ma mniej niż 5 mm." % (pl(np.median(r)), pl(100 * np.mean(r < 5))))
    p.item("Powyżej ok. 5 mm: płaszczyzny się nie zgadzają. Albo końce są źle połączone (drugie połączenie daje wtedy małą wartość), albo w którejś płaszczyźnie wybrano zły klaster (wtedy zwykle oba dają dużą).")
    p.item("Residual nie jest błędem długości ani położenia. Mówi tylko, czy trzy płaszczyzny opisują ten sam tor.")
    p.item("Gdy o połączeniu decydowała trzecia płaszczyzna, residual nie jest już niezależną kontrolą, bo wybrano mniejszy z dwóch.")
    pages.append(p)

    with PdfPages(sys.argv[1], metadata={"Title": "Prefiltr: końce toru, obrazy 2D i 3D, thirdPlaneResidual"}) as pdf:
        for i, p in enumerate(pages):
            print("page", i + 1, "free space [inch]", round(p.y - 0.6, 2)); english(p.fig); pdf.savefig(p.fig)
            if len(sys.argv) > 2: p.fig.savefig(sys.argv[2] + "%d.png" % (i + 1), dpi=110)


if __name__ == "__main__":
    main()

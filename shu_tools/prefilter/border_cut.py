"""Border cut: both 3D endpoints at least MARGIN mm inside the active area in XY (UVW readout plane). Z is not used."""
import numpy as np
AREA = "/home/jovyan/HIgS_analysis/shu_output/all_E826_110/active_area.txt"      # columns: margin [mm], x, y; margin 0 = the edge of the active area
MARGIN = 3.0       # [mm], chosen on 2026-12-26 (5 and 2 mm were compared)


def outline(margin=0.0):
    b = np.loadtxt(AREA); return b[b[:, 0] == margin][:, 1:]


def edge_distance(x, y):
    """distance to the edge of the active area [mm], negative outside"""
    from matplotlib.path import Path
    p = outline(); p = p[:-1] if np.allclose(p[0], p[-1]) else p; q = np.roll(p, -1, 0); xy = np.column_stack([x, y]).astype(float); best = np.full(len(xy), np.inf)
    for a, b in zip(p, q):
        v = b - a; L = (v ** 2).sum()
        if L == 0: continue
        t = np.clip(((xy - a) @ v) / L, 0, 1); best = np.minimum(best, np.hypot(*(xy - a - t[:, None] * v).T))
    return np.where(Path(p).contains_points(xy), best, -best)


def inside(t, margin=MARGIN):
    """the border cut: endpoints 1 and 2 inside the outline moved inwards by the margin (same outline as in the 9.84 MeV analysis)"""
    from matplotlib.path import Path
    if margin not in (0.0, 5.0): return border_distance(t) > margin       # the file has only these two outlines
    p = Path(outline(margin)); return np.logical_and.reduce([p.contains_points(np.column_stack([t["endpoint%d_x" % e], t["endpoint%d_y" % e]])) for e in (1, 2)])


def border_distance(t):
    """the smaller of the distances of endpoints 1 and 2"""
    return np.minimum(edge_distance(t["endpoint1_x"], t["endpoint1_y"]), edge_distance(t["endpoint2_x"], t["endpoint2_y"]))

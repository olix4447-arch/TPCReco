"""beam_cut: the track (segment between endpoints 1 and 2) passes through the beam band YMIN <= Y_DET <= YMAX. It splits the data, nothing is removed."""
import numpy as np
YMIN, YMAX = -10.0, 9.0      # [mm], given by the user on 2026-12-26 (first version: -9, +8)
ZMIN, ZMAX, DZMAX = -46.2, 46.2, 98.0      # [mm], Z of both endpoints and |delta Z|; user, 2026-12-26 (first version: -48, +49)


def in_beam(t, lo=YMIN, hi=YMAX):
    y = np.array([t["endpoint1_y"], t["endpoint2_y"]], float); return (y.min(0) <= hi) & (y.max(0) >= lo)


def z_window(t, lo=ZMIN, hi=ZMAX):
    z = np.array([t["endpoint1_z"], t["endpoint2_z"]], float); return (z.min(0) >= lo) & (z.max(0) <= hi)


def delta_z(t):
    """Z(end with the larger X) - Z(end with the smaller X): signed. Z(endpoint 2) - Z(endpoint 1) is never negative, endpoint 1 is the earlier one"""
    d = np.asarray(t["endpoint2_z"], float) - t["endpoint1_z"]; return np.where(np.asarray(t["endpoint2_x"]) >= t["endpoint1_x"], d, -d)

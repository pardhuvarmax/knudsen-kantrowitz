#!/usr/bin/env python3
"""Figures and tables of the proposal from data/runs. usage: runs.py"""

import glob
import lzma
import re
import sys
import os
import numpy as np

H = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, H)
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from duct_layer import capture, K

R = H + "/../data/runs/"
O = H + "/../proposal/fig/"
FIELDS = H + "/../data/fields/"
C = dict(navy="#1F4E79", brick="#B8352A", teal="#1B8A7A", gold="#C98A12", plum="#6D4A94", mid="#6B6B6B")
plt.rcParams.update(
    {
        "font.family": "serif",
        "font.serif": ["TeX Gyre Pagella", "DejaVu Serif"],
        "mathtext.fontset": "stix",
        "font.size": 8.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "grid.alpha": 0.22,
        "legend.frameon": False,
        "legend.fontsize": 7.2,
        "savefig.bbox": "tight",
    }
)


def load():
    D = {}
    for f in sorted(glob.glob(R + "*.hist")):
        n = os.path.basename(f)[:-5]
        m = re.match(r"(\w+?)_m(\d)_M([\d.]+)_K([\d.]+)_e([\d.]+)_a([\d.]+)_t([\d.]+)_s([\d.]+)$", n)
        h = np.loadtxt(R + n + ".hist")
        t = h[:, 0]
        T = t[-1]
        q = h[t > 0.75 * T, 1]
        p = h[(t > 0.5 * T) & (t <= 0.75 * T), 1]
        D[(m[1], int(m[2])) + tuple(float(x) for x in m.groups()[2:])] = dict(
            C=q.mean(), se=q.std(ddof=1) / len(q) ** 0.5, drift=q.mean() - p.mean(), n=n, h=h
        )
    return D


def get(D, **k):
    o = []
    F = ("tag", "mode", "M", "Kn", "eta", "al", "tw", "sig")
    for a, v in D.items():
        r = dict(zip(F, a))
        if all(r[x] == y if not isinstance(y, (tuple, set)) else r[x] in y for x, y in k.items()):
            o.append((r, v))
    return o


def read_field(path):
    """Field file: int32 nx, ny, 2; float64 x0, dx, duct length, eta; float32 [side][ny][nx][rho, u, v, T, T_rot].
    A fresh .fld is used if present, otherwise the compressed copy shipped with the repository."""
    if os.path.exists(path):
        raw = open(path, "rb").read()
    else:
        raw = lzma.open(path + ".xz").read()
    h = np.frombuffer(raw, "i4", 3)
    d = np.frombuffer(raw, "f8", 4, 12)
    return h, d, np.frombuffer(raw, "f4", offset=44).reshape(h[2], h[1], h[0], 5)


def fld(n):
    fresh = R + n + ".fld"
    return read_field(fresh if os.path.exists(fresh) else FIELDS + n + ".fld")


if __name__ == "__main__":
    D = load()
    for k in sorted(D):
        print(*k, "C %.4f se %.4f drift %+.4f" % (D[k]["C"], D[k]["se"], D[k]["drift"]))

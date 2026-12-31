#!/usr/bin/env python3
"""Cover figure: one inlet, continuum shocks (exact oblique-shock relations) below the axis, molecules sampled from a DSMC field at Kn = 0.2 above it."""

from runs import *
from scipy.optimize import brentq
import matplotlib.colors as mc

al, Lt, eta = 1.6, 0.7, 0.45
g = 1.4
th = np.arctan((0.5 - 0.5 * eta) / al)
L = al + Lt
yt = 0.5 * eta


def beta(M, t):
    f = lambda b: 2 / np.tan(b) * (M * M * np.sin(b) ** 2 - 1) / (M * M * (g + np.cos(2 * b)) + 2) - np.tan(t)
    return brentq(f, np.arcsin(1 / M) + 1e-6, 1.1)


def after(M, t):
    b = beta(M, t)
    m = M * np.sin(b)
    m2 = np.sqrt((1 + 0.2 * m * m) / (g * m * m - 0.2))
    return m2 / np.sin(b - t), b


f, a = plt.subplots(figsize=(7.0, 3.5))
a.set_aspect("equal")
a.axis("off")


def grad(poly, c0, c1, x0, x1):
    p = plt.Polygon(poly, fc="none", ec="none")
    a.add_patch(p)
    im = a.imshow(
        np.linspace(0, 1, 200)[None],
        extent=(x0, x1, -0.62, 0.02),
        aspect="auto",
        cmap=mc.LinearSegmentedColormap.from_list("", [c0, c1]),
        interpolation="bilinear",
        zorder=1,
    )
    im.set_clip_path(p)


yw = lambda x: 0.5 - (0.5 - yt) * min(x, al) / al
M2, b1 = after(6, th)
xa = 0.5 / np.tan(b1)
M3, b2 = after(M2, th)
s2 = np.tan(b2 - th) if xa < al else 0
xb = brentq(lambda x: (x - xa) * np.tan(b2) - yw(x) if False else (x - xa) * np.tan(b2) - yw(x), xa + 1e-6, 20)
print("beta", np.degrees([b1, b2]), "M", M2, M3, "axis hit", xa, "wall hit", xb)
W = lambda x: (x, -yw(x))
wh = lambda h: tuple(int(h[i : i + 2], 16) / 255 for i in (1, 3, 5))
mix = lambda h, t: tuple(1 - t * (1 - c) for c in wh(h))
xe = min(xb, L)
grad(
    [(0, -0.5), (xa, 0), (xe, -(xe - xa) * np.tan(b2)), W(al), (0, -0.5)] if xb > al else [(0, -0.5), (xa, 0), W(xb)],
    mix("#1F4E79", 0.10),
    mix("#6D4A94", 0.50),
    0,
    xe,
)
grad([(xa, 0), (xe, -(xe - xa) * np.tan(b2)), (L, -yt), (L, 0)], mix("#B8352A", 0.50), mix("#C98A12", 0.60), xa, L)
S = [(0, -0.5), (xa, 0), (xe, -(xe - xa) * np.tan(b2))]
x, y, up = S[-1][0], S[-1][1], True
a.plot(*zip(*S), c=C["brick"], lw=1.8, zorder=5, solid_joinstyle="round")
if xb < L:  # further reflections, same angle in the constant section
    while x < L:
        t = np.tan(b2 * 0.95)
        n = x + yt / t
        ye = 0 if up else -yt
        e = min(n, L)
        a.plot([x, e], [y, y + (1 if up else -1) * (e - x) * t], c=C["brick"], lw=1.8, zorder=5)
        x, y, up = n, ye, not up
# molecules
h, d, q = read_field(FIELDS + "cover.fld")
xg = d[0] + np.arange(h[0]) * d[1]
yg = np.arange(h[1]) * d[1]
rg = np.random.default_rng(4)
r = q[0, ..., 0] + q[1, ..., 0]
T = np.where(q[0, ..., 0] > 0, (3 * q[0, ..., 3] + 2 * q[0, ..., 4]) / 5, (3 * q[1, ..., 3] + 2 * q[1, ..., 4]) / 5)
XX, YY = np.meshgrid(xg, yg)
inside = (YY < 0.86) & (XX > -0.75)
lam = r * 420 * d[1] ** 2 * inside
n = rg.poisson(lam)
i, j = np.where(n)
i, j = np.repeat(i, n[i, j]), np.repeat(j, n[i, j])
px = xg[j] + rg.random(len(i)) * d[1]
py = yg[i] + rg.random(len(i)) * d[1]
ok = np.array(
    [not (0 < X_ < L and abs(Y_ - yw(X_)) < 0.03) and not (X_ > 0 and Y_ > yw(X_)) for X_, Y_ in zip(px, py)]
) & (py > 0.012)
cm = mc.LinearSegmentedColormap.from_list("", [C["navy"], C["plum"], C["brick"], C["gold"]])
a.scatter(px[ok], py[ok], s=3.4, c=T[i, j][ok], cmap=cm, vmin=1, vmax=6.5, lw=0, zorder=4)
for s in (1, -1):
    a.fill(
        [0, al, L, L, al, 0.06],
        [s * 0.5, s * yt, s * yt, s * (yt + 0.055), s * (yt + 0.06), s * 0.535],
        c="k",
        zorder=6,
    )
a.plot([-0.78, L + 0.05], [0, 0], c="k", lw=0.6, ls=(0, (5, 4)), zorder=7)
for y in (-0.1, -0.23, -0.36, -0.49):
    a.annotate("", (-0.12, y), (-0.62, y), arrowprops=dict(arrowstyle="-|>", lw=0.9, color="k", mutation_scale=8))
a.text(-0.37, -0.62, "$M_\\infty\\gg1$", ha="center", fontsize=11)
a.text(L - 0.02, 0.43, "$\\mathrm{Kn}=0.2$", ha="right", fontsize=11)
a.text(L - 0.02, -0.47, "$\\mathrm{Kn}\\to0$", ha="right", fontsize=11)
a.set(xlim=(-0.8, L + 0.06), ylim=(-0.68, 0.62))
f.savefig(O + "cover.pdf")

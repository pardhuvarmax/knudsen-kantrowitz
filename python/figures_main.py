#!/usr/bin/env python3
import csv
import numpy as np
from runs import *
from boundary_layer import march
from scipy.optimize import brentq

D = load()
etaK = K(6)
WALL = [
    ((0.15, 1), "cold, $\\sigma=1$", C["navy"], "o"),
    ((0.15, 0.5), "cold, $\\sigma=0.5$", C["teal"], "s"),
    ((0.875, 0.1), "hot, $\\sigma=0.1$", C["gold"], "D"),
    ((0.875, 0.5), "hot, $\\sigma=0.5$", C["plum"], "^"),
    ((0.875, 1), "hot, $\\sigma=1$", C["brick"], "o"),
]


def disc(tw, s, al=1.0, M=6.0, e=0.5):  # discharge factor against Kn; long runs preferred
    r = {}
    for tag in ("L", "M", "S", "W", "X"):
        for a, v in get(D, tag=tag, mode=1, M=M, eta=e, al=al, tw=tw, sig=s):
            r[a["Kn"]] = (v["C"] * K(M) / e, v["se"] * K(M) / e)
    k = sorted(x for x in r if x >= 0.01)
    return np.array(k), np.array([r[x][0] for x in k]), (r[0.0][0] if 0.0 in r else None)


def save(f, n):
    f.savefig(O + n + ".pdf")
    plt.close(f)


# ---- altitude
h = np.array([20, 25, 30, 40, 50, 60, 70, 80, 90, 100])
rho = np.array([8.891e-2, 4.008e-2, 1.841e-2, 3.996e-3, 1.027e-3, 3.097e-4, 8.283e-5, 1.846e-5, 3.416e-6, 5.604e-7])
T = np.array([216.65, 221.55, 226.51, 250.35, 270.65, 247.02, 219.59, 198.64, 186.87, 195.08])
mu = 1.458e-6 * T**1.5 / (T + 110.4)
lam = mu / rho * np.sqrt(np.pi / (2 * 287.05 * T))
f, a = plt.subplots(figsize=(4.9, 2.9))
a.axvspan(1e-2, 1e-1, color=C["gold"], alpha=0.13, lw=0)
a.axvspan(1e-1, 10, color=C["plum"], alpha=0.12, lw=0)
for H_, c, l in (
    (1, C["navy"], "1 m"),
    (0.1, C["teal"], "10 cm"),
    (0.01, C["brick"], "1 cm"),
    (0.001, C["mid"], "1 mm"),
):
    a.semilogx(lam / H_, h, c=c, lw=1.4, label="$H=$ " + l)
    print(
        "H", H_, "alt at Kn 1e-3,1e-2,1e-1:", np.round(np.interp(np.log([1e-3, 1e-2, 1e-1]), np.log(lam / H_), h), 1)
    )
a.text(3.2e-2, 21, "slip", ha="center", fontsize=7.5)
a.text(1, 21, "transitional", ha="center", fontsize=7.5)
a.set(xlabel="Knudsen number $\\lambda_\\infty/H$", ylabel="altitude (km)", xlim=(5e-7, 10), ylim=(19, 101))
a.legend(loc="upper left")
save(f, "altitude")
# ---- slip relief of a Mach-6 plate layer
f, a = plt.subplots(figsize=(4.7, 2.7))
Re = np.geomspace(20, 1e6, 100)
kn = 6 * np.sqrt(1.4 * np.pi / 2) / Re
for tw, c, n in ((0.15, C["navy"], "cold wall"), (0.875, C["brick"], "hot wall")):
    z = march(6, tw * 8.2, [1e6], slip=False)[0, 0]
    for s, ls in ((1, "-"), (0.5, "--"), (0.1, ":")):
        y = 1 - march(6, tw * 8.2, Re, sig=s)[:, 0] / z
        a.semilogx(kn, 100 * y, ls, c=c, lw=1.3, label=f"{n}, $\\sigma={s}$")
        i = np.argmin(abs(kn - 0.01))
        print("slip relief at Kn_L .01", tw, s, y[i])
        q = np.polyfit(
            np.log(kn[(kn > 3e-4) & (kn < 3e-3)]), np.log(np.maximum(y[(kn > 3e-4) & (kn < 3e-3)], 1e-6)), 1
        )
        print("   slope", q[0])
a.axhline(0, c="k", lw=0.6)
a.set(xlabel="$\\lambda_\\infty/L$", ylabel="reduction of $\\delta^*$ by slip (%)", xlim=(1e-5, 0.2), ylim=(-8, 100))
a.legend(ncol=1)
save(f, "slip")
# ---- discharge factor
f, a = plt.subplots(figsize=(6.1, 3.35))
kk = np.geomspace(2e-4, 0.02, 9)
for (tw, s), l, c, m in WALL:
    k, y, fm = disc(tw, s)
    a.semilogx(k, y, m + "-", c=c, ms=4, lw=1.2, label=l)
    print("D", tw, s, dict(zip(k, y.round(3))), "FM", fm)
    if fm:
        a.plot(
            [18, 45],
            [
                fm + (0.006 if (tw, s) in ((0.15, 1), (0.15, 0.5)) else 0) * -1,
                fm - (0.006 if (tw, s) in ((0.15, 1), (0.15, 0.5)) else 0),
            ],
            c=c,
            lw=2,
        )
    if s != 0.5:
        a.semilogx(kk, [capture(6, q, 0.5, 1, tw, s) * etaK / 0.5 for q in kk], ":", c=c, lw=1)
a.axhline(1, c="k", lw=0.7)
a.axvspan(1e-2, 1e-1, color=C["gold"], alpha=0.1, lw=0)
a.axvspan(0.1, 10, color=C["plum"], alpha=0.09, lw=0)
a.text(29, 1.33, "free\nmolecular", ha="center", va="top", fontsize=7)
a.set(xlabel="Kn", ylabel="discharge factor $\\mathcal{D}$", xlim=(2e-4, 60), ylim=(0.55, 1.35))
a.legend(loc="lower left", bbox_to_anchor=(0, 0))
save(f, "discharge")
# ---- starting map
f, ax = plt.subplots(1, 2, figsize=(6.4, 3.1), sharey=True)
B = {}
for a, tw, nm in ((ax[0], 0.15, "cold wall, $T_w=0.15\\,T_0$"), (ax[1], 0.875, "hot wall, $T_w=0.875\\,T_0$")):
    P = {}
    for tag in ("W", "S", "X"):
        for r, v in get(D, tag=tag, M=6.0, al=1.0, tw=tw, sig=1.0):
            P.setdefault((r["Kn"], r["eta"]), {})[r["mode"]] = v
    for (k, e), v in sorted(P.items()):
        if not 0.003 <= k <= 0.4:
            continue
        b = v.get(1)
        w_ = v.get(0)
        hi = lambda z: z["C"] > 0.985
        col, mk = (
            (C["mid"], "x")
            if b is None or w_ is None
            else (
                (C["teal"], "o")
                if hi(b) and hi(w_)
                else (C["gold"], "D") if w_["C"] - b["C"] > 0.03 or (hi(w_) and not hi(b)) else (C["brick"], "v")
            )
        )
        if b is not None and w_ is None:
            col, mk = (C["teal"], "o") if hi(b) else (C["mid"], "x")
        a.semilogx(k, e, mk, c=col, ms=5.5)
        print(
            "MAP",
            tw,
            k,
            e,
            "blocked",
            b and round(b["C"], 3),
            b and round(b["drift"], 3),
            "flowing",
            w_ and round(w_["C"], 3),
            w_ and round(w_["drift"], 3),
            mk,
        )
    ks, es = [], []
    for k in sorted({q[0] for q in P if 0.01 <= q[0] <= 0.4}):  # steady unstarted captures extrapolated to C = 1
        q = sorted((e, v[1]["C"]) for (kk_, e), v in P.items() if kk_ == k and 1 in v and v[1]["C"] < 0.97)
        (e1, c1), (e2, c2) = q[-2:]
        ks.append(k)
        es.append(e2 + (1 - c2) * (e2 - e1) / (c2 - c1))
        print("  last two", k, q[-2:])
    k5, d5, _ = disc(tw, 1)
    Df = lambda q: np.interp(np.log(q), np.log(k5), d5)
    kf = np.geomspace(0.01, 0.3, 25)
    pr = lambda q: brentq(lambda e: e * Df(max(0.5 * q / e, 0.01)) - etaK, 0.3, 1.4)
    sc = [pr(q) for q in ks]
    B[tw] = (ks, es, sc, [etaK / Df(q) for q in ks])
    print("BOUNDARY", tw, *(np.round(z, 3) for z in B[tw]))
    a.semilogx(kf, [pr(q) for q in kf], c="k", lw=1.2, label="prediction, eq. (3.5)")
    a.semilogx(ks, es, "--", c=C["navy"], lw=1.3, label="observed, $C\\to1$")
    a.axhline(etaK, c=C["mid"], lw=0.8, ls=":")
    a.set(title=nm, xlabel="Kn", ylim=(0.24, 1.06), xlim=(0.007, 0.43))
    a.title.set_fontsize(9)
    a.text(0.0073, etaK + 0.012, "$\\eta_{\\mathrm{K}}$", fontsize=8)
from matplotlib.lines import Line2D

ax[0].set_ylabel("throat ratio $\\eta$")
hs = [
    Line2D([], [], ls="", marker=m, c=c, label=l)
    for m, c, l in (
        ("o", C["teal"], "starts when blocked"),
        ("D", C["gold"], "two states"),
        ("v", C["brick"], "one unstarted state"),
        ("x", C["mid"], "blocked start only"),
    )
]
f.legend(
    handles=hs + ax[0].get_legend_handles_labels()[0],
    ncol=3,
    loc="lower center",
    bbox_to_anchor=(0.5, -0.13),
    fontsize=7.2,
)
f.tight_layout()
save(f, "map")


# ---- fields and cover
def mach(n, s=1):
    h_, d, F = fld(n)
    g_ = 1.4
    ny, nx = h_[1], h_[0]
    x = d[0] + (np.arange(nx) + 0.5) * d[1]
    y = (np.arange(ny) + 0.5) * d[1]
    Le, eta = d[2], d[3]
    al = Le - 0.3
    X, Y = np.meshgrid(x, y)
    yw = np.where(X < al, 0.5 - (0.5 - 0.5 * eta) * X / al, 0.5 * eta)
    m0, m1 = F[0], F[1]
    q = np.where(((X > 0) & (Y > yw))[..., None], m1, m0)
    Tt = (3 * q[..., 3] + 2 * q[..., 4]) / 5
    M_ = np.hypot(q[..., 1], q[..., 2]) / np.sqrt(g_ * np.maximum(Tt, 1e-6))
    M_[q[..., 0] <= 0] = np.nan
    return x, y, M_, q[..., 0], Tt, al, Le, eta


def panel(a, n, sgn=1, **k):
    x, y, m, r, t, al, Le, eta = mach(n)
    c = a.pcolormesh(x, sgn * y, m, cmap="viridis", vmin=0, vmax=6.2, rasterized=True, shading="nearest", **k)
    a.contour(x, sgn * y, np.nan_to_num(m), [1], colors="w", linewidths=0.9)
    a.plot([0, al, Le], [sgn * 0.5, sgn * 0.5 * eta, sgn * 0.5 * eta], "k", lw=1.6)
    return c


def nm(mode, k, e, tw, tags=("X", "S", "W")):
    for t in tags + ("R",):
        r = get(D, tag=t, mode=mode, Kn=k, eta=e, tw=tw, al=1.0, sig=1.0, M=6.0)
        if r:
            return r[0][1]["n"]


try:
    f, ax = plt.subplots(2, 2, figsize=(6.5, 5.0), sharex=True, sharey=True)
    for a, (k, tw, t) in zip(
        ax.flat,
        (
            (0.03, 0.15, "(a) Kn = 0.03, cold wall"),
            (0.03, 0.875, "(b) Kn = 0.03, hot wall"),
            (0.1, 0.15, "(c) Kn = 0.1, cold wall"),
            (0.1, 0.875, "(d) Kn = 0.1, hot wall"),
        ),
    ):
        panel(a, nm(0, k, 0.5, tw))
        c = panel(a, nm(1, k, 0.5, tw), -1)
        a.axhline(0, c="k", lw=0.7)
        a.set_title(t, fontsize=8.5)
        a.set(aspect="equal", ylim=(-1.1, 1.1), xlim=(-0.78, 1.3))
        a.grid(False)
        a.text(-0.72, 0.93, "flowing start", color="w", fontsize=7)
        a.text(-0.72, -1.03, "blocked start", color="w", fontsize=7)
    for a in ax[:, 0]:
        a.set_ylabel("$y/H$")
    for a in ax[1]:
        a.set_xlabel("$x/H$")
    f.tight_layout()
    f.colorbar(c, ax=ax, shrink=0.7, label="Mach number", pad=0.02)
    f.savefig(O + "fields.pdf", dpi=220)
    plt.close(f)
    pass  # the cover is drawn by cover.py
except Exception as e:
    print("fields:", e)
# ---- hysteresis, length, Mach
f, ax = plt.subplots(1, 3, figsize=(6.6, 2.5))
for tw, c, l in ((0.15, C["navy"], "cold"), (0.875, C["brick"], "hot")):
    for e, ls in ((0.4, "--"), (0.5, "-")):
        k = []
        y = []
        for q in (0.01, 0.03, 0.1, 0.3):
            a0, a1 = nm(0, q, e, tw), nm(1, q, e, tw)
            if a0 and a1:
                g0 = [v for v in D.values() if v["n"] == a0][0]["C"]
                g1 = [v for v in D.values() if v["n"] == a1][0]["C"]
                k.append(q)
                y.append(g0 - g1)
        if k:
            ax[0].semilogx(k, y, "o" + ls, c=c, ms=3.5, lw=1.1, label=f"{l}, $\\eta={e}$")
            print("HYST", tw, e, dict(zip(k, np.round(y, 3))))
    for al, ls in ((0.5, ":"), (1.0, "-"), (2.0, "--")):
        k, y, _ = disc(tw, 1, al=al)
        s_ = (k >= 0.02) & (k <= 0.4)
        ax[1].semilogx(k[s_], y[s_], "o" + ls, c=c, ms=3.5, lw=1.1, label=f"{l}, $\\alpha={al:g}$")
        print("LEN", tw, al, dict(zip(k, y.round(3))))
    for q, ls in ((0.03, "-"), (0.1, "--")):
        y = [disc(tw, 1, M=M_) for M_ in (4.0, 6.0, 8.0)]
        z = [float(d_[1][d_[0] == q][0]) if (d_[0] == q).any() else np.nan for d_ in y]
        ax[2].plot((4, 6, 8), z, "o" + ls, c=c, ms=3.5, lw=1.1, label=f"{l}, Kn={q}")
        print("MACH", tw, q, np.round(z, 3))
for al in (0.5, 1.0, 2.0):
    k, y, _ = disc(0.875, 0.5, al=al)
    print("LEN sig .5", al, dict(zip(k, y.round(3))))
ax[0].axhline(0, c="k", lw=0.6)
ax[1].axhline(1, c="k", lw=0.6)
ax[2].axhline(1, c="k", lw=0.6)
ax[0].set(xlabel="Kn", ylabel="$C_{\\mathrm{flowing}}-C_{\\mathrm{blocked}}$", title="(a) hysteresis")
ax[1].set(xlabel="Kn", ylabel="$\\mathcal{D}$", title="(b) duct length")
ax[2].set(xlabel="$M_\\infty$", ylabel="$\\mathcal{D}$", title="(c) Mach number", xticks=(4, 6, 8))
ax[1].set_xticks([0.03, 0.1, 0.3], ["0.03", "0.1", "0.3"])
ax[1].minorticks_off()
ax[1].set_ylim(0.2, 1.2)
ax[2].set_ylim(0.35, 1.2)
ax[0].set_ylim(-0.08, 0.42)
for a, lo in zip(ax, ("upper right", "lower left", "lower left")):
    a.title.set_fontsize(9)
    a.legend(fontsize=5.8, loc=lo, ncol=1 if a is ax[0] else 2, handlelength=1.6, columnspacing=0.8)
f.tight_layout()
save(f, "direct")
# ---- valley: capture at fixed geometry
f, ax = plt.subplots(1, 2, figsize=(6.4, 2.85), sharey=True)
col = {0.3: C["navy"], 0.5: C["teal"], 0.7: C["gold"], 0.9: C["brick"]}
for a, tw, t in ((ax[0], 0.875, "hot wall"), (ax[1], 0.15, "cold wall")):
    for e, c in col.items():
        for mode, ls, mk in ((0, "-", "o"), (1, ":", "x")):
            r = {}
            for tag in ("W", "S", "R", "X"):
                for q, v in get(D, tag=tag, mode=mode, M=6.0, eta=e, al=1.0, tw=tw, sig=1.0):
                    r[q["Kn"]] = v["C"]
            k = [x for x in sorted(r) if x > 0 and (mode == 0 or r[x] < 1.0)]
            a.semilogx(
                k, [r[x] for x in k], mk + ls, c=c, ms=3.5, lw=1.1, label=f"$\\eta={e}$" if mode == 0 else None
            )
            print("VALLEY", tw, e, mode, {x: round(r[x], 3) for x in sorted(r)})
            if mode == 0 and 0.0 in r:
                a.plot([8, 16], [r[0.0]] * 2, c=c, lw=2)
    a.axhline(1, c="k", lw=0.6)
    a.set(title=t, xlabel="Kn", xlim=(0.008, 18), ylim=(0.2, 1.06))
    a.title.set_fontsize(9)
ax[0].set_ylabel("capture $C$")
f.legend(*ax[1].get_legend_handles_labels(), ncol=4, loc="lower center", bbox_to_anchor=(0.5, -0.07))
f.tight_layout()
save(f, "valley")
import json

json.dump(
    {
        "B": {str(k): [[float(x) for x in z] for z in v] for k, v in B.items()},
        "D": {
            f"{t}_{s_}": [list(map(float, disc(t, s_)[0])), list(map(float, disc(t, s_)[1])), disc(t, s_)[2]]
            for (t, s_), *_ in WALL
        },
        "n": len(D),
        "BL": [capture(6, 0.01, 0.5, 1, 0.875, 1) * etaK / 0.5],
    },
    open(H + "/../data/summary.json", "w"),
    default=float,
)
for r, v in get(D, tag=("G2", "G3", "G4")):
    print("GRID", v["n"], round(v["C"], 4), round(v["se"], 4), round(v["drift"], 4))

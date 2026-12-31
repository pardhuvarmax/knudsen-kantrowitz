#!/usr/bin/env python3
"""Additional figures of the extended proposal. usage: figures_extended.py [name ...]"""

import sys
from runs import *
import formula as Cl
import free_molecular as Fm
from scipy.interpolate import RegularGridInterpolator

Q = load()
G = 1.4
NV, BR, TE, GO, PL, MI = (C[k] for k in ("navy", "brick", "teal", "gold", "plum", "mid"))
SEQ = plt.get_cmap("viridis")
KC = lambda k: SEQ(np.interp(np.log10(k), [-2, 0.5], [0, 0.92]))


def save(f, n, **k):
    f.savefig(O + n + ".pdf", **k)
    plt.close(f)


def pick(mode, k, e, tw, al=1.0, s=1.0, M=6.0, tags=("X", "W", "S", "R", "T", "V", "L")):
    for t in tags:
        r = get(Q, tag=t, mode=mode, Kn=k, eta=e, tw=tw, al=al, sig=s, M=M)
        if r:
            return r[0][1]


def field(v):
    h, d, F = fld(v["n"])
    ny, nx = h[1], h[0]
    x = d[0] + (np.arange(nx) + 0.5) * d[1]
    y = (np.arange(ny) + 0.5) * d[1]
    Le, eta = d[2], d[3]
    al = Le - 0.3
    X, Y = np.meshgrid(x, y)
    yw = np.where(X < al, 0.5 - (0.5 - 0.5 * eta) * X / al, 0.5 * eta)
    q = np.where(((X > 0) & (Y > yw))[..., None], F[1], F[0]).astype(float)
    T = (3 * q[..., 3] + 2 * q[..., 4]) / 5
    r = q[..., 0]
    bad = r <= 0
    M_ = np.hypot(q[..., 1], q[..., 2]) / np.sqrt(G * np.maximum(T, 1e-6))
    [z.__setitem__(bad, np.nan) for z in (M_, T)]
    return dict(x=x, y=y, r=r, u=q[..., 1], v=q[..., 2], T=T, M=M_, al=al, Le=Le, eta=eta, dx=d[1])


def walls(a, g, **k):
    for s in (1, -1):
        a.plot([0, g["al"], g["Le"]], [s * 0.5, s * 0.5 * g["eta"], s * 0.5 * g["eta"]], "k", lw=1.5, **k)


def both(a, g, z, **k):
    z = np.vstack([z[::-1], z])
    y = np.r_[-g["y"][::-1], g["y"]]
    return a.pcolormesh(g["x"], y, z, rasterized=True, shading="nearest", **k), y, z


def F_kant():
    M = np.linspace(1.02, 10, 400)
    eK = np.array([Cl.K(m) for m in M])
    eI = M * (1.2 / (1 + 0.2 * M * M)) ** 3
    f, a = plt.subplots(figsize=(4.9, 3.1))
    a.plot(M, eK, c=BR, lw=1.7, label="Kantrowitz limit $\\eta_{\\mathrm{K}}$")
    a.plot(M, eI, c=NV, lw=1.7, label="isentropic limit")
    a.fill_between(M, eK, 1, color=TE, alpha=0.12, lw=0)
    a.fill_between(M, eI, eK, color=GO, alpha=0.15, lw=0)
    a.fill_between(M, 0, eI, color=MI, alpha=0.15, lw=0)
    a.axhline(0.6, c=MI, lw=0.7, ls=":")
    a.text(6.3, 0.8, "starts by itself", ha="center")
    a.text(6.6, 0.32, "two states possible", ha="center")
    a.text(1.75, 0.1, "cannot run\nstarted", ha="center", fontsize=7.2)
    a.set(xlabel="$M_\\infty$", ylabel="throat ratio $\\eta$", xlim=(1, 10), ylim=(0, 1))
    a.legend(loc="upper right", bbox_to_anchor=(1, 0.56))
    save(f, "kant")


def F_verif():
    f, ax = plt.subplots(1, 3, figsize=(6.6, 2.4))
    b = open(H + "/../data/verification/reflected_shock.fld", "rb")
    h = np.fromfile(b, "i4", 3)
    d = np.fromfile(b, "f8", 4)
    q = np.fromfile(b, "f4").reshape(h[2], h[1], h[0], 5)[0].mean(0)
    x = (np.arange(h[0]) + 0.5) * d[1]
    ax[0].plot(x, q[:, 0], c=NV, lw=1.3)
    ax[0].axhline(4.492, c=BR, ls="--", lw=1)
    ax[0].set(title="(a) reflected shock", xlabel="$x$", ylabel="density", ylim=(0, 5.2))
    t = np.loadtxt(H + "/../data/verification/equilibrium_box.hist")
    for c, l, k in ((4, "$T_x$", BR), (5, "$T_\\perp$", NV), (6, "$T_{\\mathrm{rot}}$", GO)):
        ax[1].plot(t[:, 0], t[:, c], c=k, lw=1.2, label=l)
    e = (1.8 + 0.6 + 2) / 5
    ax[1].axhline(e, c="k", ls=":", lw=0.9)
    ax[1].set(title="(b) equilibrium box", xlabel="time", ylabel="temperature")
    ax[1].legend()
    es = np.linspace(0.3, 0.95, 14)
    for s, c, m in ((1.0, BR, "o"), (0.5, PL, "^"), (0.1, GO, "D")):
        ax[2].plot(es, [Fm.trans(e_, 0.875, s, 100000) for e_ in es], c=c, lw=1.1, label=f"$\\sigma={s:g}$")
        p = [(r["eta"], v["C"]) for r, v in get(Q, mode=1, M=6.0, Kn=0.0, al=1.0, tw=0.875, sig=s)]
        ax[2].plot(*zip(*p), m, c=c, ms=4)
    ax[2].set(title="(c) collisionless duct", xlabel="$\\eta$", ylabel="capture $C$")
    ax[2].legend()
    [a.title.set_fontsize(9) for a in ax]
    f.tight_layout()
    save(f, "verif")


def F_hist():
    f, ax = plt.subplots(1, 2, figsize=(6.4, 2.6), sharey=True)
    for a, sel, t in (
        (
            ax[0],
            [(0, 0.5, 0.15, NV, "flowing"), (1, 0.5, 0.15, TE, "blocked")],
            "(a) cold wall, Kn = 0.03, $\\eta=0.5$",
        ),
        (
            ax[1],
            [(0, 0.5, 0.875, GO, "flowing"), (1, 0.5, 0.875, BR, "blocked")],
            "(b) hot wall, Kn = 0.03, $\\eta=0.5$",
        ),
    ):
        for m, e, tw, c, l in sel:
            h = pick(m, 0.03, e, tw, tags=("X",))["h"]
            a.plot(h[:, 0], h[:, 1], c=c, lw=1.1, label=l)
        a.axvspan(0.75 * h[-1, 0], h[-1, 0], color=MI, alpha=0.12, lw=0)
        a.set(title=t, xlabel="time $t\\sqrt{RT_\\infty}/H$")
        a.title.set_fontsize(9)
        a.legend(loc="lower right" if a is ax[0] else "center right")
    ax[0].set(ylabel="capture $C$", ylim=(0.3, 1.12))
    f.tight_layout()
    save(f, "hist")


def F_seq():
    ks = (0.01, 0.03, 0.1, 0.3, 1.0, 3.0)
    for tw, n in ((0.875, "seqhot"), (0.15, "seqcold")):
        f, ax = plt.subplots(2, 3, figsize=(6.6, 5.2), sharex=True, sharey=True)
        for a, k in zip(ax.flat, ks):
            g = field(pick(1, k, 0.5, tw))
            c, y, z = both(a, g, g["M"], cmap="viridis", vmin=0, vmax=6.2)
            a.contour(g["x"], y, np.nan_to_num(z), [1], colors="w", linewidths=0.8)
            walls(a, g)
            a.set(aspect="equal", ylim=(-1.1, 1.1), xlim=(-0.78, 1.3))
            a.grid(False)
            a.set_title(f"Kn = {k:g}", fontsize=9)
        [a.set_xlabel("$x/H$") for a in ax[1]]
        [a.set_ylabel("$y/H$") for a in ax[:, 0]]
        f.tight_layout()
        f.colorbar(c, ax=ax, shrink=0.6, pad=0.02, label="Mach number")
        save(f, n, dpi=200)


def F_rhoT():
    f, ax = plt.subplots(2, 2, figsize=(6.4, 5.0), sharex=True, sharey=True)
    for j, (tw, t) in enumerate(((0.15, "cold wall"), (0.875, "hot wall"))):
        g = field(pick(1, 0.1, 0.5, tw))
        c0, *_ = both(ax[0, j], g, np.log10(np.maximum(g["r"], 0.3)), cmap="magma", vmin=-0.3, vmax=1.6)
        c1, *_ = both(ax[1, j], g, g["T"] / 8.2, cmap="inferno", vmin=0, vmax=1)
        ax[0, j].set_title(t, fontsize=9)
        for a in ax[:, j]:
            walls(a, g)
            a.lines[-1].set_color("w")
            a.lines[-2].set_color("w")
            a.set(aspect="equal", ylim=(-1.1, 1.1), xlim=(-0.78, 1.3))
            a.grid(False)
    [a.set_xlabel("$x/H$") for a in ax[1]]
    [a.set_ylabel("$y/H$") for a in ax[:, 0]]
    f.tight_layout()
    f.colorbar(c0, ax=ax[0], shrink=0.8, pad=0.02, label="$\\log_{10}\\rho/\\rho_\\infty$")
    f.colorbar(c1, ax=ax[1], shrink=0.8, pad=0.02, label="$T/T_0$")
    save(f, "rhot", dpi=200)


def F_axis():
    f, ax = plt.subplots(2, 3, figsize=(6.6, 4.2), sharex=True)
    for i, (tw, n) in enumerate(((0.15, "cold"), (0.875, "hot"))):
        for k in (0.01, 0.03, 0.1, 0.3, 1.0, 3.0):
            g = field(pick(1, k, 0.5, tw))
            w = max(1, int(0.04 / g["dx"]))
            av = lambda z: z[:w].mean(0)
            s = lambda z: np.convolve(z, np.ones(3) / 3, "same")[1:-1]
            for a, z in zip(ax[i], (av(g["r"]), av(g["T"]) / 8.2, av(g["M"]))):
                a.plot(g["x"][1:-1], s(z), c=KC(k), lw=1.1, label=f"{k:g}")
        for a, l in zip(ax[i], ("$\\rho/\\rho_\\infty$", "$T/T_0$", "$M$")):
            a.set_title(f"{l}, {n} wall", fontsize=9)
        ax[i, 2].axhline(1, c="k", lw=0.6, ls=":")
    [a.set_xlabel("$x/H$") for a in ax[1]]
    [a.set_xlim(-1.5, 1.3) for a in ax.flat]
    ax[0, 1].legend(title="Kn", fontsize=6, title_fontsize=6.5, ncol=1, loc="upper left")
    f.tight_layout()
    save(f, "axis")


def F_throat():
    f, ax = plt.subplots(1, 2, figsize=(6.4, 2.7), sharey=True)
    for a, tw, n in ((ax[0], 0.15, "(a) cold wall"), (ax[1], 0.875, "(b) hot wall")):
        for k in (0.01, 0.03, 0.1, 0.3, 1.0, 3.0):
            g = field(pick(1, k, 0.5, tw))
            i = (g["x"] > 1.03) & (g["x"] < 1.12)
            j = g["y"] < 0.25 - 0.3 * g["dx"]
            m = (g["r"] * g["u"])[:, i].mean(1)[j] / (6 * G**0.5)
            a.plot(m, g["y"][j] / 0.25, c=KC(k), lw=1.2, label=f"{k:g}")
        a.axvline(0.5 / Cl.K(6) / 0.5, c="k", lw=0.8, ls="--")
        a.set(title=n, xlabel="mass flux $\\rho u/\\rho_\\infty u_\\infty$", xlim=(0, None))
        a.title.set_fontsize(9)
    ax[0].set(ylabel="$2y/H_t$", ylim=(0, 1))
    ax[0].legend(title="Kn", fontsize=6.5, title_fontsize=7)
    f.tight_layout()
    save(f, "throat")


def F_wallT():
    f, ax = plt.subplots(1, 2, figsize=(6.5, 2.9))
    ts = (0.15, 0.3, 0.5, 0.7, 0.875)
    tt = np.linspace(0.05, 1, 60)
    kk = np.geomspace(0.004, 6, 90)
    cr = []
    for k in (0.01, 0.03, 0.1, 0.3, 1.0, 3.0):
        ax[0].plot(ts, [pick(1, k, 0.5, t)["C"] * Cl.K(6) / 0.5 for t in ts], "o", c=KC(k), ms=4)
        ax[0].plot(tt, Cl.D(6, k, 0.5, 1, tt, 1), c=KC(k), lw=1, label=f"{k:g}")
    for t in ts:
        c = plt.get_cmap("coolwarm")(np.interp(t, [0.15, 0.875], [0.02, 0.98]))
        ax[1].semilogx(
            (0.01, 0.03, 0.1, 0.3, 1, 3),
            [pick(1, float(k), 0.5, t)["C"] * Cl.K(6) / 0.5 for k in (0.01, 0.03, 0.1, 0.3, 1, 3)],
            "o",
            c=c,
            ms=4,
        )
        ax[1].semilogx(kk, Cl.D(6, kk, 0.5, 1, t, 1), c=c, lw=1.1, label=f"{t:g}")
    for a in ax:
        a.axhline(1, c="k", lw=0.7)
    ax[0].set(
        xlabel="wall temperature $\\tau_w=T_w/T_0$",
        ylabel="discharge factor $\\mathcal{D}$",
        title="(a) against wall temperature",
    )
    ax[1].set(xlabel="Kn", title="(b) against Knudsen number")
    ax[0].legend(title="Kn", ncol=2, fontsize=6.5, title_fontsize=7)
    ax[1].legend(title="$\\tau_w$", fontsize=6.5, title_fontsize=7, loc="lower left")
    [a.title.set_fontsize(9) for a in ax]
    f.tight_layout()
    save(f, "wallt")
    from scipy.optimize import brentq

    print(
        "CROSS measured",
        {
            k: round(float(np.interp(-1, [-pick(1, k, 0.5, t)["C"] * Cl.K(6) / 0.5 for t in ts], ts)), 3)
            for k in (0.03, 0.1, 0.3)
        },
        "formula",
        {k: round(brentq(lambda t: Cl.D(6, k, 0.5, 1, t, 1) - 1, 0.01, 0.9), 3) for k in (0.01, 0.03, 0.1, 0.3)},
    )


def F_fm():
    f, ax = plt.subplots(1, 2, figsize=(6.4, 2.7), sharey=True)
    es = np.linspace(0.3, 0.98, 15)
    for s, c in ((0.1, GO), (0.3, TE), (0.5, PL), (1.0, BR)):
        y = [Fm.trans(e, 0.875, s, 200000) for e in es]
        ax[0].plot(es, y, "o", c=c, ms=3.2, label=f"$\\sigma={s:g}$")
        ax[0].plot(es, es ** (0.85 * s), c=c, lw=1)
        print("FM", s, np.round(np.array(y) - es ** (0.85 * s), 3))
    for al, c in ((0.25, MI), (0.5, NV), (1, TE), (2, GO), (4, BR)):
        Fm.al = float(al)
        ax[1].plot(es, [Fm.trans(e, 0.875, 1.0, 200000) for e in es], c=c, lw=1.1, label=f"$\\alpha={al:g}$")
    Fm.al = 1.0
    ax[1].plot(es, es**0.85, "k--", lw=1)
    ax[0].set(xlabel="$\\eta$", ylabel="transmission", title="(a) surface, $\\alpha=1$")
    ax[1].set(xlabel="$\\eta$", title="(b) length, $\\sigma=1$")
    [a.legend() for a in ax]
    [a.title.set_fontsize(9) for a in ax]
    f.tight_layout()
    save(f, "fm")


def F_gll():
    f, ax = plt.subplots(1, 3, figsize=(6.7, 2.5), sharex=True, sharey=True)
    from scipy.ndimage import gaussian_filter as gf

    for a, (k, tw, t) in zip(
        ax, ((0.01, 0.875, "Kn = 0.01, hot"), (0.03, 0.875, "Kn = 0.03, hot"), (0.03, 0.15, "Kn = 0.03, cold"))
    ):
        g = field(pick(1, k, 0.5, tw))
        X, Y = np.meshgrid(g["x"], g["y"])
        inn = Y < np.where(X < g["al"], 0.5 - (0.5 - 0.5 * g["eta"]) * X / g["al"], 0.5 * g["eta"])
        m = np.where(X > 0, inn, True).astype(float)
        sm = lambda z: gf(np.nan_to_num(z) * m, 1.5) / np.maximum(gf(m, 1.5), 1e-3)
        R_, T_ = sm(g["r"]), sm(g["T"])
        lam = k * T_**0.24 / R_
        gr = np.hypot(*np.gradient(np.log(np.maximum(R_, 1e-3)), g["dx"]))
        gt = np.hypot(*np.gradient(np.log(np.maximum(T_, 1e-3)), g["dx"]))
        z = lam * np.maximum(gr, gt)
        z[m < 0.5] = np.nan
        c, *_ = both(a, g, z, cmap="cividis", vmin=0, vmax=0.2)
        walls(a, g)
        y2 = np.r_[-g["y"][::-1], g["y"]]
        a.contour(g["x"], y2, np.nan_to_num(np.vstack([z[::-1], z])), [0.05], colors=BR, linewidths=0.7)
        a.set(aspect="equal", xlim=(-0.78, 1.3), ylim=(-0.75, 0.75), xlabel="$x/H$")
        a.set_title(t, fontsize=9)
        a.grid(False)
        L = (X > 0) & (m > 0.5)
        print("GLL frac>.05 inside", k, tw, round(float(np.nanmean(z[L] > 0.05)), 3))
    ax[0].set_ylabel("$y/H$")
    f.tight_layout()
    f.colorbar(c, ax=ax, shrink=0.75, pad=0.02, label="$\\mathrm{Kn}_{\\mathrm{GLL}}$")
    save(f, "gll", dpi=200)


hh = np.array([20, 25, 30, 40, 50, 60, 70, 80, 90, 100])
rr = np.array([8.891e-2, 4.008e-2, 1.841e-2, 3.996e-3, 1.027e-3, 3.097e-4, 8.283e-5, 1.846e-5, 3.416e-6, 5.604e-7])
TT = np.array([216.65, 221.55, 226.51, 250.35, 270.65, 247.02, 219.59, 198.64, 186.87, 195.08])


def lamb(rho, T):
    return 1.458e-6 * T**1.5 / (T + 110.4) / rho * np.sqrt(np.pi / (2 * 287.05 * T))


def atm(h):
    return np.exp(np.interp(h, hh, np.log(rr))), np.interp(h, hh, TT)


def F_parity():
    f, ax = plt.subplots(1, 2, figsize=(6.4, 3.1))
    X = Cl.data()
    M, Kn, eta, al, tau, sig, c, se, dr = X.T
    KM = np.array([Cl.K(m) for m in M])
    y = c * KM / eta
    p = Cl.D(M, Kn, eta, al, tau, sig)
    s = ax[0].scatter(y, p, c=np.log10(Kn), cmap="viridis", s=13, lw=0)
    f.colorbar(s, ax=ax[0], label="$\\log_{10}\\mathrm{Kn}$", shrink=0.85)
    B = Cl.data(True)
    if len(B):
        bM = np.array([Cl.K(m) for m in B[:, 0]])
        by = B[:, 6] * bM / B[:, 2]
        bp = Cl.D(*B[:, :6].T)
        ax[1].plot(by, bp, "D", c=BR, ms=4.5)
    for a, t in zip(ax, ("(a) runs used for the fit", "(b) blind cases")):
        q = np.array([0.4, 1.35])
        a.plot(q, q, "k", lw=0.8)
        a.fill_between(q, 0.95 * q, 1.05 * q, color=MI, alpha=0.18, lw=0)
        a.set(aspect="equal", xlim=q, ylim=q, xlabel="$\\mathcal{D}$, particle method", title=t)
        a.title.set_fontsize(9)
    ax[0].set_ylabel("$\\mathcal{D}$, formula")
    f.tight_layout()
    save(f, "parity")


def F_formula():
    f, ax = plt.subplots(1, 2, figsize=(6.5, 2.95), sharey=True)
    k = np.geomspace(0.001, 8, 200)
    kk = (0.01, 0.03, 0.1, 0.3, 1.0, 3.0)
    for a, tw, ss, t in ((ax[0], 0.875, (1.0, 0.5, 0.1), "(a) hot wall"), (ax[1], 0.15, (1.0, 0.5), "(b) cold wall")):
        for s, c, m in zip(ss, (BR, PL, GO), "o^D"):
            r = [(q, pick(1, q, 0.5, tw, s=s)) for q in kk]
            a.semilogx([q for q, v in r if v], [v["C"] * Cl.K(6) / 0.5 for q, v in r if v], m, c=c, ms=4)
            a.semilogx(k, Cl.D(6, k, 0.5, 1, tw, s), c=c, lw=1.3, label=f"$\\sigma={s:g}$")
            a.plot([9, 16], [Cl.K(6) * 0.5 ** (Cl.FROZEN[4] * s - 1)] * 2, c=c, lw=2)
        a.axhline(1, c="k", lw=0.7)
        a.set(xlabel="Kn", title=t, xlim=(0.001, 18), ylim=(0.5, 1.35))
        a.title.set_fontsize(9)
        a.legend(loc="upper left")
    ax[0].set_ylabel("discharge factor $\\mathcal{D}$")
    f.tight_layout()
    save(f, "formula")


def F_anatomy():
    A, B, Cc, k0, E = Cl.FROZEN
    f, ax = plt.subplots(1, 2, figsize=(6.5, 2.8))
    k = np.geomspace(1e-4, 10, 300)
    eta = 0.5
    for a, tw, t in ((ax[0], 0.875, "(a) hot wall, $\\sigma=1$"), (ax[1], 0.15, "(b) cold wall, $\\sigma=1$")):
        x = np.sqrt(1.3 * k) / eta
        fr = np.exp(-x * B * tw / (1 + Cc * np.sqrt(k / eta)))
        co = np.exp(x * A * (1 - tw))
        z = (k / k0) ** 2
        Dm = Cl.K(6) * eta ** (E - 1)
        a.semilogx(k, fr, ":", c=BR, lw=1.3, label="friction with slip")
        a.semilogx(k, co, ":", c=NV, lw=1.3, label="cooling")
        a.semilogx(k, fr * co, "--", c=PL, lw=1.2, label="$\\mathcal{D}_v$, product")
        a.axhline(Dm, c=GO, lw=1.2, ls="-.", label="$\\mathcal{D}_m$, molecular")
        a.semilogx(k, Cl.D(6, k, eta, 1, tw, 1), c="k", lw=1.8, label="$\\mathcal{D}$")
        a.set(ylim=(0.3, 1.6), xlabel="Kn", title=t)
        a.title.set_fontsize(9)
    ax[0].legend(fontsize=6.5, loc="upper left")
    f.tight_layout()
    save(f, "anatomy")


def F_surface():
    f, ax = plt.subplots(1, 2, figsize=(6.6, 3.0))
    ks = np.geomspace(1e-3, 3, 70)
    ts = np.linspace(0.05, 1, 45)
    ss = np.linspace(0.05, 1, 45)
    lev = np.arange(0.45, 1.001, 0.05)
    for a, vs, fn, t, yl in (
        (ax[0], ts, lambda k, v: Cl.bound(6, k, 1, v, 1), "(a) diffuse wall", "$\\tau_w$"),
        (ax[1], ss, lambda k, v: Cl.bound(6, k, 1, 0.875, v), "(b) hot wall", "$\\sigma$"),
    ):
        Z = np.array([[fn(k, v) for k in ks] for v in vs])
        a.set_facecolor("#dddddd")
        c = a.contourf(ks, vs, Z, lev, cmap="RdYlBu_r")
        l = a.contour(ks, vs, Z, lev[::1], colors="k", linewidths=0.4)
        a.clabel(l, fmt="%.2f", fontsize=6)
        a.contour(ks, vs, np.nan_to_num(Z, nan=2), [Cl.K(6)], colors="k", linewidths=1.6)
        a.set(xscale="log", xlabel="Kn", ylabel=yl, title=t)
        a.title.set_fontsize(9)
        a.grid(False)
    f.tight_layout()
    f.colorbar(c, ax=ax, label="$\\eta_{\\mathrm{K}\\circ}$", shrink=0.9, pad=0.02)
    save(f, "surface")


def F_flight():
    f, ax = plt.subplots(1, 2, figsize=(6.5, 3.0), sharey=True)
    z = np.linspace(30, 95, 90)
    rho, T = atm(z)
    l = lamb(rho, T)
    for a, tw, t in ((ax[0], 0.15, "(a) $\\tau_w=0.15$"), (ax[1], 0.875, "(b) $\\tau_w=0.875$")):
        for H_, c, n in ((1, NV, "1 m"), (0.1, TE, "10 cm"), (0.01, BR, "1 cm")):
            a.plot([Cl.bound(6, k, 1, tw, 1) if k < 5 else np.nan for k in l / H_], z, c=c, lw=1.5, label="$H=$ " + n)
        a.axvline(Cl.K(6), c="k", lw=0.8, ls=":")
        a.set(xlabel="starting limit $\\eta_{\\mathrm{K}\\circ}$", title=t, xlim=(0.45, 1.0))
        a.title.set_fontsize(9)
    ax[0].set(ylabel="altitude (km)", ylim=(30, 95))
    ax[1].legend(loc="lower right")
    f.tight_layout()
    save(f, "flight")


def F_soak():
    f, a = plt.subplots(figsize=(4.9, 3.0))
    t = np.linspace(0.05, 0.95, 150)
    for k, c in ((0.003, NV), (0.01, TE), (0.03, GO), (0.1, BR)):
        a.plot(t, [Cl.bound(6, k, 1, q, 1) for q in t], c=c, lw=1.5, label=f"Kn = {k:g}")
    a.axhline(Cl.K(6), c="k", lw=0.8, ls=":")
    a.axhline(0.68, c=PL, lw=1, ls="--")
    a.text(0.93, 0.686, "design, $\\eta=0.68$", ha="right", fontsize=7.5, color=PL)
    a.set(xlabel="wall temperature $T_w/T_0$", ylabel="$\\eta_{\\mathrm{K}\\circ}$")
    a.legend()
    save(f, "soak")
    from scipy.optimize import brentq

    print(
        "SOAK eta .68:",
        {
            k: round(brentq(lambda q: float(Cl.cap(6, k, 0.68, 1, q, 1)) - 1, 0.05, 0.98), 3)
            for k in (0.01, 0.03, 0.1)
        },
        {k: float(Cl.cap(6, k, 0.68, 1, 0.98, 1)) for k in (0.003,)},
    )


def F_tunnel():
    f, a = plt.subplots(figsize=(5.0, 3.2))
    p0 = np.geomspace(2e3, 1e7, 60)  # stagnation pressure (Pa); minimum height for |D-1|<5% at eta_K
    from scipy.optimize import brentq

    for M, T0, Tw, c, l in (
        (6, 450.0, 300.0, BR, "$T_0=450$ K, $\\tau_w=0.67$"),
        (6, 600.0, 300.0, GO, "$T_0=600$ K, $\\tau_w=0.50$"),
        (6, 800.0, 300.0, NV, "$T_0=800$ K, $\\tau_w=0.375$"),
    ):
        th = 1 + 0.2 * M * M
        T = T0 / th
        rho = p0 / (287.05 * T0) * th**-2.5
        lam = lamb(rho, T)
        tau = Tw / T0
        g_ = lambda k: abs(float(Cl.D(M, k, Cl.K(M), 1, tau, 1)) - 1) - 0.05
        ks = np.geomspace(1e-6, 3, 600)
        v = np.array([g_(k) for k in ks])
        i = np.where(v > 0)[0]
        kc = ks[i[0]] if len(i) else np.nan
        a.loglog(p0 / 1e5, lam / kc * 1e3, c=c, lw=1.5, label=l)
        print(
            "TUNNEL",
            l,
            "tau %.2f Kn_c %.4g  H(mm) at 0.1,1,10 bar" % (tau, kc),
            [round(float(np.interp(np.log(q), np.log(p0 / 1e5), lam / kc * 1e3)), 2) for q in (0.1, 1, 10)],
        )
    a.set(xlabel="stagnation pressure (bar)", ylabel="smallest inlet height $H$ (mm)")
    a.legend()
    save(f, "tunnel")


def F_restart():
    f, ax = plt.subplots(1, 2, figsize=(6.6, 3.0), sharey=True)
    out = {}
    for a, eta in zip(ax, (0.72, 0.75)):
        for m, c, mk, l, ls in ((0, TE, "o", "flowing start", "-"), (1, BR, "s", "blocked start", "-")):
            r = {}
            for t in ("Z", "X", "Y"):
                for q, v in get(Q, tag=t, mode=m, eta=eta, al=2.0, sig=0.3, tw=0.875, M=6.0):
                    r[q["Kn"]] = v
            k = sorted(r)
            y = [min(r[q]["C"], 1.03) for q in k]
            a.semilogx(k, y, mk + ls, c=c, ms=4.5, lw=1.2, mfc="none" if m == 0 else c, label=l)
            out[eta, m] = {q: (round(r[q]["C"], 3), round(r[q]["drift"], 3)) for q in k}
        a.plot([8, 16], [Fm_(eta)] * 2, c=MI, lw=2.2)
        a.axhline(1, c="k", lw=0.7)
        a.set(xlabel="Kn", title=f"$\\eta={eta}$", ylim=(0.84, 1.05), xlim=(0.007, 18))
        a.title.set_fontsize(9)
    ax[0].set_ylabel("capture $C$")
    ax[1].legend(loc="lower left")
    f.tight_layout()
    save(f, "restart")
    [print("RST", k, v) for k, v in out.items()]


def Fm_(eta):
    Fm.al = 2.0
    r = Fm.trans(eta, 0.875, 0.3, 200000)
    Fm.al = 1.0
    return r


def F_window():
    f, ax = plt.subplots(2, 3, figsize=(6.7, 4.0), sharex=True, sharey=True)
    ks = (0.1, 0.3, 1.0)
    for i, m in enumerate((0, 1)):
        for a, k in zip(ax[i], ks):
            r = pick(m, k, 0.75, 0.875, al=2.0, s=0.3, tags=("Y", "X", "Z"))
            g = field(r)
            c, y, z = both(a, g, g["M"], cmap="viridis", vmin=0, vmax=6.2)
            a.contour(g["x"], y, np.nan_to_num(z), [1], colors="w", linewidths=0.8)
            walls(a, g)
            a.set(aspect="equal", xlim=(-0.78, 2.3), ylim=(-0.9, 0.9))
            a.grid(False)
            a.set_title(("flowing" if m == 0 else "blocked") + f", Kn = {k:g}, $C={r['C']:.2f}$", fontsize=8)
    [a.set_xlabel("$x/H$") for a in ax[1]]
    [a.set_ylabel("$y/H$") for a in ax[:, 0]]
    f.tight_layout()
    f.colorbar(c, ax=ax, shrink=0.7, pad=0.02, label="Mach number")
    save(f, "window", dpi=200)


def F_long():
    f, a = plt.subplots(figsize=(5.4, 2.9))
    for k, c in ((0.3, BR), (0.4, TE)):
        v = get(Q, tag="Y", mode=1, Kn=k, eta=0.72)[0][1]
        h = v["h"]
        a.plot(h[:, 0], h[:, 1], c=c, lw=1.2, label=f"blocked start, Kn = {k:g}")
        print("LONG", k, h[::8, 0].round(1), h[::8, 1].round(3))
    a.axhline(1, c="k", lw=0.7)
    a.set(xlabel="time $t\\sqrt{RT_\\infty}/H$", ylabel="capture $C$")
    a.legend(loc="lower right")
    save(f, "long")


def F_mech():
    f, ax = plt.subplots(1, 2, figsize=(6.4, 2.7))

    def prof(v):
        g = field(v)
        i = (g["x"] > g["al"] + 0.02) & (g["x"] < g["al"] + 0.15)
        j = g["y"] < 0.5 * g["eta"] - 0.55 * g["dx"]
        return (
            g["y"][j] / (0.5 * g["eta"]),
            g["u"][:, i].mean(1)[j],
            (g["r"] * g["u"])[:, i].mean(1)[j] / (6 * G**0.5),
            g,
        )

    out = {}
    for k in (0.1, 0.2, 0.3):
        y, u, m, g = prof(pick(1, k, 0.72, 0.875, al=2.0, s=0.3, tags=("Y", "Z", "X")))
        ax[0].plot(u / u[0], y, c=KC(k), lw=1.3, label=f"$\\sigma=0.3$, Kn = {k:g}")
        out[0.3, k] = (
            round(float(np.polyval(np.polyfit(y[-3:], u[-3:] / u[0], 1), 1)), 3),
            round(float(m.mean()), 3),
        )
    for k in (0.1, 0.3):
        y, u, m, g = prof(pick(1, k, 0.7, 0.875, al=1.0, s=1.0))
        ax[0].plot(u / u[0], y, "--", c=KC(k), lw=1.3, label=f"$\\sigma=1$, Kn = {k:g}")
        out[1.0, k] = (
            round(float(np.polyval(np.polyfit(y[-3:], u[-3:] / u[0], 1), 1)), 3),
            round(float(m.mean()), 3),
        )
    ax[0].set(
        xlabel="$u/u_{\\mathrm{axis}}$",
        ylabel="$2y/H_t$",
        xlim=(0.2, 1.02),
        ylim=(0, 1),
        title="(a) velocity at the throat",
    )
    ax[0].legend(fontsize=6.3, loc="lower left")
    for s_, c, l, src in (
        (
            0.3,
            TE,
            "$\\sigma=0.3$, $\\alpha=2$",
            [(k, pick(1, k, 0.72, 0.875, al=2.0, s=0.3, tags=("Y", "Z", "X")), 0.72) for k in (0.1, 0.2, 0.3)],
        ),
        (
            1.0,
            BR,
            "$\\sigma=1$, $\\alpha=1$",
            [(k, pick(1, k, 0.7, 0.875), 0.7) for k in (0.01, 0.03, 0.1, 0.3, 1.0, 3.0)],
        ),
    ):
        ax[1].semilogx(
            [q[0] for q in src], [q[1]["C"] * Cl.K(6) / q[2] for q in src], "o-", c=c, ms=4, lw=1.2, label=l
        )
    ax[1].axhline(1, c="k", lw=0.7)
    ax[1].legend()
    ax[1].set(xlabel="Kn", ylabel="$\\mathcal{D}$", title="(b) discharge factor")
    [a.title.set_fontsize(9) for a in ax]
    f.tight_layout()
    save(f, "mech")
    print("MECH wall/axis velocity, mean flux", out)


if __name__ == "__main__":
    for n in sys.argv[1:] or [k[2:] for k in list(globals()) if k.startswith("F_")]:
        print("--", n)
        globals()["F_" + n]()

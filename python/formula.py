#!/usr/bin/env python3
"""Closed formula for the discharge factor D and the Knudsen-Kantrowitz boundary eta_KK, its fit to the particle runs and its blind test.
x = sqrt(Lam Kn)/eta,  s = (2-sig)/sig,  D_v = exp{x [A(1-tau) - B tau/(1 + C s sqrt(Kn/eta))]},  D_m = eta_K eta^(E sig - 1),  D = (D_v + z D_m)/(1+z),  z = (Kn/K0)^2
Lam = total duct length / H (converging part + throat section). usage: formula.py fit | blind | holdout-list"""

import numpy as np
import sys
import os
from scipy.optimize import least_squares, brentq

FROZEN = (
    0.23,
    0.85,
    0.70,
    0.80,
    0.85,
)  # A, B, C, K0, E: rounded least-squares values, fixed before the blind cases were drawn


def K(M):
    M2 = np.sqrt((1 + 0.2 * M * M) / (1.4 * M * M - 0.2))
    return M2 * (1.2 / (1 + 0.2 * M2 * M2)) ** 3


def D(M, Kn, eta, al, tau, sig, p=FROZEN, Lt=0.3):
    A, B, Cc, k0, E = p
    s = (2 - sig) / sig
    x = np.sqrt((al + Lt) * Kn) / eta
    dv = np.exp(x * (A * (1 - tau) - B * tau / (1 + Cc * s * np.sqrt(Kn / eta))))
    z = (Kn / k0) ** 2
    dm = K(M) * eta ** (E * sig - 1)
    return np.where(np.asarray(Kn) > 100, dm, (dv + z * dm) / (1 + z))


def cap(M, Kn, eta, *a, **k):
    return eta / K(M) * D(M, Kn, eta, *a, **k)


def bound(M, Kn, al, tau, sig, full=1.0, **k):
    """smallest eta in (0.3, 1) with predicted capture >= full; nan if none"""
    e = np.linspace(0.3, 1, 1401)
    c = cap(M, Kn, e, al, tau, sig, **k) - full
    i = np.where(c >= 0)[0]
    return np.nan if not len(i) else e[i[0]]


def data(blind=False, maxC=0.97):
    from runs import load

    Q = load()
    best = {}
    order = dict(L=0, M=0, S=0, W=0, R=0, T=2, V=2, X=3)
    if blind:
        order = dict(H=1)
    for a, v in Q.items():
        if (
            a[0] not in order
            or a[1] != 1
            or a[3] < 0.009
            or (v["C"] > maxC and not blind)
            or abs(v["drift"]) > (0.025 if not blind else 9)
        ):
            continue
        if a[2:] not in best or order[a[0]] > best[a[2:]][0]:
            best[a[2:]] = (order[a[0]], v["C"], v["se"], v["drift"])
    return np.array([k + v[1:] for k, v in sorted(best.items())])


def stat(e):
    return "rms %.4f  mean %+.4f  max %.4f" % (np.sqrt((e**2).mean()), e.mean(), abs(e).max())


def holdout():
    r = np.random.default_rng(20270101)
    o = []
    while len(o) < 16:
        M = round(r.uniform(4.5, 10), 1)
        k = float("%.2g" % np.exp(r.uniform(np.log(0.02), np.log(2))))
        e = round(r.uniform(0.5, 0.8), 2)
        a = round(r.uniform(0.6, 1.9), 1)
        t = round(r.uniform(0.2, 0.95), 2)
        s = round(r.uniform(0.2, 1), 2)
        if cap(M, k, e, a, t, s) < 0.95:
            o.append((M, k, e, a, t, s))
    return o


if __name__ == "__main__":
    c = sys.argv[1] if len(sys.argv) > 1 else "fit"
    if c == "holdout-list":
        for M, k, e, a, t, s in holdout():
            dx, ppc = (
                (0.01, 9) if k < 0.06 else (0.0125, 10) if k < 0.15 else (0.025, 16) if k < 0.3 else (0.0333, 20)
            )
            print("H 1", M, k, e, a, 0.3, t, s, dx, ppc, 8 if k < 0.06 else 10 if k < 0.15 else 14)
    if c == "fit":
        X = data()
        M, Kn, eta, al, tau, sig, C, se, dr = X.T
        KM = np.array([K(m) for m in M])
        y = C * KM / eta
        print(len(X), "points")
        f = lambda p, w=slice(None): D(*(q[w] for q in (M, Kn, eta, al, tau, sig)), p=p) - y[w]
        opt = dict(loss="soft_l1", f_scale=0.03)
        r = least_squares(f, FROZEN, **opt)
        print("fit", r.x.round(3))
        g = np.random.default_rng(1)
        B = np.array([least_squares(lambda p: f(p, w), r.x, **opt).x for w in g.integers(0, len(y), (300, len(y)))])
        print("bootstrap sd", B.std(0).round(3))
        e = D(M, Kn, eta, al, tau, sig) / y - 1
        print("frozen all", stat(e))
        print("frozen eta>=0.5", stat(e[eta >= 0.5]), (eta >= 0.5).sum())
        print("no model (D=1)", stat(1 / y - 1))
    if c == "blind":
        X = data(True)
        M, Kn, eta, al, tau, sig, C, se, dr = X.T
        y = C * np.array([K(m) for m in M]) / eta
        p = D(M, Kn, eta, al, tau, sig)
        e = p / y - 1
        for i in range(len(X)):
            print(
                *X[i, :6],
                "C %.3f se %.4f drift %+.3f  D %.3f formula %.3f err %+.1f%%"
                % (C[i], se[i], dr[i], y[i], p[i], 100 * e[i])
            )
        print(stat(e))
        print("no model", stat(1 / y - 1))

#!/usr/bin/env python3
"""Laminar layers in the choked, unstarted duct: Levy-Lees equations in total-enthalpy form with the quasi-1D isentropic pressure
gradient, first-order velocity slip and temperature jump. Gives the throat displacement thickness and the capture of the unstarted inlet.
"""

import numpy as np
from scipy.linalg import solve_banded
from scipy.optimize import brentq

g, w, Pr = 1.4, 0.74, 0.72


def K(M):
    M2 = np.sqrt((1 + 0.2 * M * M) / (g * M * M - 0.2))
    return M2 * (1.2 / (1 + 0.2 * M2 * M2)) ** 3


def AR(m):
    return ((1 + 0.2 * m * m) / 1.2) ** 3 / m


def capture(M, Kn, eta, al=1.0, tw=0.15, sig=1.0, slip=True, jump=True, Lt=0.3, n=240, nx=160, full=False):
    """returns captured fraction of the free-stream mass flow (<1: unstarted)"""
    x = np.r_[np.linspace(0, 1, nx // 2 + 1)[1:] ** 1.6 * al, al + np.linspace(0, Lt, nx // 4 + 1)[1:]]
    A = np.where(x < al, 1 - (1 - eta) * x / al, eta)
    m = np.array([1.0 if a <= eta * (1 + 1e-9) else brentq(lambda q: AR(q) - a / eta, 1e-4, 1) for a in A])
    T0 = 1 + 0.2 * M * M
    r0 = (M / np.sqrt(1.0)) * 1.0  # stagnation density below, free-stream units
    p02 = (1.2 * M * M / (1 + 0.2 * M * M)) ** 3.5 * (2.4 / (2.8 * M * M - 0.4)) ** 2.5 * T0**3.5
    r0 = p02 / T0
    Te = T0 / (1 + 0.2 * m * m)
    re = r0 * (Te / T0) ** 2.5
    ue = m * np.sqrt(g * Te)
    mu0 = Kn * np.sqrt(2 / np.pi)  # mu_inf in units rho sqrt(RT) H
    mu = mu0 * Te**w
    xi = np.cumsum(np.r_[re[0] * mu[0] * ue[0] * x[0], 0.5 * np.diff(x) * ((re * mu * ue)[1:] + (re * mu * ue)[:-1])])
    be = np.gradient(ue, xi, edge_order=1) * 2 * xi / ue
    be[x > al] = 0
    s = np.linspace(0, 1, n + 1)
    e = 8 * (np.exp(3 * s) - 1) / (np.exp(3) - 1)
    h = np.diff(e)
    hm = 0.5 * (h[1:] + h[:-1])
    ci = lambda q: np.r_[0, np.cumsum(0.5 * h * (q[1:] + q[:-1]))]
    F = 1 - np.exp(-1.2 * e)
    S = tw + (1 - tw) * F
    f = ci(F)
    Fo, fo, So, xo = F, f, S, None
    a1 = (2 - sig) / sig
    a2 = a1 * 2 * g / (g + 1) / Pr
    ds = []

    def lin(cf, conv, sink, src, b0, b1):
        cm = 0.5 * (cf[1:] + cf[:-1])
        B = np.zeros((3, n + 1))
        r = np.zeros(n + 1)
        lo = cm[:-1] / h[:-1] / hm
        up = cm[1:] / h[1:] / hm
        cc = conv[1:-1] / (h[1:] + h[:-1])
        B[2, :-2] = lo - cc
        B[1, 1:-1] = -lo - up - sink[1:-1]
        B[0, 2:] = up + cc
        r[1:-1] = -src[1:-1]
        B[1, 0] = 1 + b1 / h[0]
        B[0, 1] = -b1 / h[0]
        r[0] = b0
        B[1, -1] = 1
        r[-1] = 1
        return solve_banded((1, 1), B, r)

    for i in range(len(x)):
        ec = 0.2 * m[i] ** 2 / (1 + 0.2 * m[i] ** 2)
        tr = T0 / Te[i]
        b = 0 if xo is None else 2 * xi[i] / (xi[i] - xo)
        for it in range(300):
            th = np.maximum((S - ec * F * F) * tr, 0.02)
            C = th ** (w - 1)
            tg = th[0]
            lam = mu0 * (tg * Te[i]) ** w / (re[i] * Te[i]) * np.sqrt(np.pi * tg * Te[i] / 2)
            kk = lam * (re[i] / tg) * ue[i] / np.sqrt(2 * xi[i]) if slip else 0.0
            conv = f + b * (f - fo)
            Fn = lin(C, conv, b * F + be[i] * F, b * F * Fo + be[i] * th, 0, a1 * kk)
            dF = np.gradient(Fn, e, edge_order=2)
            q = 2 * ec * C * (1 - 1 / Pr) * Fn * dF
            Sn = lin(
                C / Pr, conv, b * Fn, b * Fn * So + np.gradient(q, e), tw + ec * Fn[0] ** 2, (a2 if jump else 0) * kk
            )
            er = abs(Fn - F).max() + abs(Sn - S).max()
            F = 0.5 * (F + Fn)
            S = 0.5 * (S + Sn)
            f = ci(F)
            if er < 1e-7:
                break
        ds.append(np.sqrt(2 * xi[i]) / (re[i] * ue[i]) * ci(np.maximum((S - ec * F * F) * tr, 0.02) - F)[-1])
        Fo, fo, So, xo = F, f, S, xi[i]
    c = (
        eta / K(M) * (1 - 2 * np.array(ds)[A <= eta * (1 + 1e-9)] / eta).min()
        if Lt
        else eta / K(M) * (1 - 2 * ds[-1] / eta)
    )
    return (c, x, np.array(ds), m) if full else c


if __name__ == "__main__":
    D = {
        (0.15, 1): (0.8251, 0.8732),
        (0.875, 1): (0.6313, 0.5503),
        (0.875, 0.5): (0.6717, 0.6236),
        (0.875, 0.1): (0.7465, 0.7382),
        (0.15, 0.5): (0.8286, 0.8589),
    }
    for (t, s), v in D.items():
        print(
            t,
            s,
            "DSMC",
            v,
            "model",
            [round(capture(6, k, 0.5, 1, t, s), 3) for k in (0.003, 0.01, 0.03, 0.1)],
            "no slip",
            [round(capture(6, k, 0.5, 1, t, s, slip=False), 3) for k in (0.003, 0.01, 0.03, 0.1)],
        )

#!/usr/bin/env python3
"""Compressible laminar flat-plate boundary layer with Maxwell slip and Smoluchowski jump, Levy-Lees variables, marched in x
(non-similar terms kept). Constant edge state, mu ~ T^w, constant Pr. Returns D = (delta*/x) sqrt(Re_x) against Re_x.
"""

import numpy as np
from scipy.linalg import solve_banded


def march(M, gw, Re, sig=1.0, sigT=None, slip=True, g=1.4, w=0.74, Pr=0.72, n=400, emax=None, jump=True):
    """gw = Tw/Te; Re = increasing array of Re_x stations; first station solved as locally similar."""
    sigT = sig if sigT is None else sigT
    T0 = 1 + (g - 1) / 2 * M * M
    em = emax or 9.0
    s = np.linspace(0, 1, n + 1)
    e = em * (np.exp(3 * s) - 1) / (np.exp(3) - 1)
    h = np.diff(e)
    F = 1 - np.exp(-1.2 * e)
    th = gw + (1 - gw) * F + (T0 - 1) * F * (1 - F)
    f = np.r_[0, np.cumsum(0.5 * h * (F[1:] + F[:-1]))]
    a1, a2 = 1.0 * (2 - sig) / sig, (2 - sigT) / sigT * 2 * g / (g + 1) / Pr
    out = []
    Fo, fo, to = F.copy(), f.copy(), th.copy()
    xo = None
    for i, R in enumerate(Re):
        for it in range(400):
            C = th ** (w - 1)
            Tw = th[0]
            K = (
                np.sqrt(np.pi * g / 2) * M * Tw ** (w - 0.5) / np.sqrt(2 * R) if slip else 0.0
            )  # slip length in units of eta
            b = 0 if xo is None else 2 * R / (R - xo)  # 2 xi d/dxi, backward difference

            def lin(
                coef, conv, sink, src, bc
            ):  # (coef y')' + conv y' - sink y + src = 0, y(0) = bc0 + bc1 y'(0), y(inf) = 1
                cm = 0.5 * (coef[1:] + coef[:-1])
                A = np.zeros((3, n + 1))
                r = np.zeros(n + 1)
                hm = 0.5 * (h[1:] + h[:-1])
                lo = cm[:-1] / h[:-1] / hm
                up = cm[1:] / h[1:] / hm
                cc = conv[1:-1] / (h[1:] + h[:-1])
                A[2, :-2] = lo - cc
                A[1, 1:-1] = -lo - up - sink[1:-1]
                A[0, 2:] = up + cc
                r[1:-1] = -src[1:-1]
                A[1, 0] = 1 + bc[1] / h[0]
                A[0, 1] = -bc[1] / h[0]
                r[0] = bc[0]
                A[1, -1] = 1
                r[-1] = 1
                return solve_banded((1, 1), A, r)

            conv = f + b * (f - fo)
            Fn = lin(C, conv, b * F, b * F * Fo, (0, a1 * K))
            dF = np.gradient(Fn, e, edge_order=2)
            tn = lin(C / Pr, conv, b * Fn, b * Fn * to + C * (g - 1) * M * M * dF**2, (gw, a2 * K if jump else 0))
            err = max(abs(Fn - F).max(), abs(tn - th).max() / T0)
            F = 0.5 * F + 0.5 * Fn
            th = 0.5 * th + 0.5 * tn
            f = np.r_[0, np.cumsum(0.5 * h * (F[1:] + F[:-1]))]
            if err < 1e-9:
                break
        y = th - F
        out.append((np.sqrt(2) * np.sum(0.5 * h * (y[1:] + y[:-1])), F[0], th[0], K))
        Fo, fo, to, xo = F.copy(), f.copy(), th.copy(), R
    return np.array(out)


def taw(M, Pr=0.72, g=1.4):
    return 1 + np.sqrt(Pr) * (g - 1) / 2 * M * M


if __name__ == "__main__":
    print("Blasius (M=0): %.4f (exact 1.7208)" % march(0.01, 1.0, [1e6], slip=False, w=1.0, Pr=1.0, n=800)[0, 0])
    for M in (4, 6):
        T0 = 1 + 0.2 * M * M
        ex = 1.7208 * 0.5 * T0 + 0.6641 * 0.2 * M * M
        print(
            "C=1, Pr=1, M",
            M,
            "D %.4f exact %.4f" % (march(M, 0.5 * T0, [1e6], slip=False, w=1.0, Pr=1.0, n=800)[0, 0], ex),
        )
    for tw in (0.15, 0.5, 0.875):
        T0 = 8.2
        Re = np.geomspace(3, 3e6, 121)
        a = march(6, tw * T0, Re)
        z = march(6, tw * T0, [1e6], slip=False)[0, 0]
        j = march(6, tw * T0, Re, jump=False)
        s5 = march(6, tw * T0, Re, sig=0.5)
        i = [np.argmin(abs(Re - r)) for r in (1e2, 1e3, 1e4, 1e5)]
        print(
            "M6 Tw/T0",
            tw,
            "no slip D %.3f" % z,
            "slip/no-slip at Re 1e2..1e5",
            (a[i, 0] / z).round(4),
            "velocity slip only",
            (j[i, 0] / z).round(4),
            "sigma .5",
            (s5[i, 0] / z).round(4),
        )

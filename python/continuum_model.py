#!/usr/bin/env python3
"""Continuum-side model of the unstarted inlet: normal shock, isentropic acceleration to a sonic throat, laminar layer with slip on both walls."""

import numpy as np
from boundary_layer import march

g = 1.4


def K(M):
    M2 = np.sqrt((1 + 0.2 * M * M) / (g * M * M - 0.2))
    return M2 * ((1 + 0.2) / (1 + 0.2 * M2 * M2)) ** 3


def capture(M, Kn, eta, al, tw, sig, slip=True, w=0.74, Lt=0.3, Lf=1.0):
    T0 = 1 + 0.2 * M * M
    Ts = T0 / 1.2
    Rel = M * np.sqrt(g * np.pi / 2) / Kn * (1 / K(M)) / Ts**w  # rho* u* / mu* per capture height
    L = Lf * al + Lt
    Re = Rel * L
    st = np.geomspace(max(Re / 1e4, 0.5), Re, 80)
    D = march(1.0, tw * 1.2, st, sig=sig, slip=slip)[-1, 0]
    d = D * L / np.sqrt(Re)
    return eta / K(M) * (1 - 2 * d / eta), D, Re


if __name__ == "__main__":
    print("eta_K", [(M, round(K(M), 4)) for M in (3, 4, 5, 6, 8, 10)])
    data = {
        (0.15, 1): (0.8251, 0.8732),
        (0.875, 1): (0.6313, 0.5503),
        (0.875, 0.5): (0.6717, 0.6236),
        (0.875, 0.1): (0.7465, 0.7382),
        (0.15, 0.5): (0.8286, 0.8589),
    }
    for (tw, s), v in data.items():
        print(
            tw,
            s,
            "DSMC",
            v,
            "model slip",
            [round(capture(6, k, 0.5, 1, tw, s)[0], 3) for k in (0.03, 0.1)],
            "no slip",
            [round(capture(6, k, 0.5, 1, tw, s, slip=False)[0], 3) for k in (0.03, 0.1)],
            "D,Re",
            np.round(capture(6, 0.03, 0.5, 1, tw, s)[1:], 2),
        )

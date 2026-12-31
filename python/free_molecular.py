#!/usr/bin/env python3
"""Independent check of the collisionless limit: ray tracing of single molecules through the duct (numpy, no DSMC code)."""

import numpy as np

r = np.random.default_rng(1)
g = 1.4
M = 6
U = M * g**0.5
T0 = 8.2
al, Lt = 1.0, 0.3


def trans(eta, tw, sig, N=400000):
    Tw = tw * T0
    y = r.random(N) * 0.5
    u = np.empty(0)
    while len(u) < N:
        c = U + r.standard_normal(2 * N)
        u = np.r_[u, c[(c > 0) & (r.random(2 * N) < c / (U + 6))]]
    u = u[:N]
    v = r.standard_normal(N)
    x = np.zeros(N)
    out = 0
    s = (0.5 - 0.5 * eta) / al
    L = al + Lt
    ang = np.arctan(s)
    for _ in range(2000):
        tx = np.where(u > 0, (L - x) / np.where(u > 0, u, 1), np.where(u < 0, -x / np.where(u < 0, u, -1), 1e9))
        tb = np.where(v < 0, -y / np.where(v < 0, v, -1), 1e9)
        d = v + s * u
        t1 = np.where(d > 1e-12, (0.5 - s * x - y) / np.where(d > 1e-12, d, 1), 1e9)
        t1 = np.where((t1 > 1e-9) & (x + u * t1 <= al), t1, 1e9)
        t2 = np.where(v > 1e-12, (0.5 * eta - y) / np.where(v > 1e-12, v, 1), 1e9)
        t2 = np.where((t2 > 1e-9) & (x + u * t2 > al), t2, 1e9)
        k = np.argmin([tx, tb, t1, t2], 0)
        t = np.choose(k, [tx, tb, t1, t2])
        x = x + u * t
        y = y + v * t
        e = k == 0
        out += (e & (u > 0)).sum()
        w = k == 1
        v[w] = -v[w]
        y[w] = 0
        for q, a in ((2, -ang), (3, 0.0)):
            w = np.where(k == q)[0]
            nx_, ny_ = -np.sin(-a) * 1, -np.cos(a)
            tx_, ty_ = np.cos(a), np.sin(a)
            nx_, ny_ = ty_, -tx_
            un = u[w] * nx_ + v[w] * ny_
            ut = u[w] * tx_ + v[w] * ty_
            df = r.random(len(w)) < sig
            un = np.where(df, np.sqrt(-2 * np.log(r.random(len(w))) * Tw), -un)
            ut = np.where(df, r.standard_normal(len(w)) * Tw**0.5, ut)
            u[w] = un * nx_ + ut * tx_
            v[w] = un * ny_ + ut * ty_
            y[w] -= 1e-9
        m = ~e
        x, y, u, v = x[m], y[m], u[m], v[m]
        if not len(x):
            break
    f = (np.exp(-U * U / 2) / np.sqrt(2 * np.pi) + U) / U
    return out / N * f


if __name__ == "__main__":
    for e, t, s in (
        (0.5, 0.875, 1.0),
        (0.5, 0.875, 0.5),
        (0.5, 0.875, 0.1),
        (0.5, 0.15, 1.0),
        (0.9, 0.875, 1.0),
        (0.3, 0.875, 1.0),
    ):
        print(e, t, s, round(trans(e, t, s), 4))

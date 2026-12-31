#!/usr/bin/env python3
"""The Knudsen-Kantrowitz boundary from the closed formula. Standard library only, gamma = 1.4.

    python3 python/kk_boundary.py M Kn alpha tau_w sigma [Lt]
    python3 python/kk_boundary.py 6 0.05 1 0.6 1          -> 0.716

M free-stream Mach number, Kn = mean free path / inlet height, alpha = contraction length / height,
tau_w = wall temperature / total temperature, sigma = accommodation, Lt = throat length / height (0.3).
"""
import sys
from math import exp, sqrt

A, B, C, KN_C, E = 0.23, 0.85, 0.70, 0.80, 0.85


def eta_k(M):
    """Kantrowitz limit: throat ratio at which the flow behind a normal shock is just choked."""
    M2 = sqrt((1 + 0.2 * M * M) / (1.4 * M * M - 0.2))
    return M2 * (1.2 / (1 + 0.2 * M2 * M2)) ** 3


def discharge(M, Kn, eta, Lam, tau, sigma):
    """Discharge factor of the unstarted inlet: actual / inviscid choked mass flow."""
    if Kn > 100:  # molecular limit; the viscous exponential would outgrow the bridge far beyond this
        return eta_k(M) * eta ** (E * sigma - 1)
    x = sqrt(Lam * Kn) / eta
    slip = 1 + C * (2 - sigma) / sigma * sqrt(Kn / eta)
    d_v = exp(x * (A * (1 - tau) - B * tau / slip))
    d_m = eta_k(M) * eta ** (E * sigma - 1)
    z = (Kn / KN_C) ** 2
    return (d_v + z * d_m) / (1 + z)


def boundary(M, Kn, Lam, tau, sigma):
    """Smallest throat ratio that starts from the blocked state; None if no contracting inlet does."""
    eta = eta_k(M)
    for _ in range(200):
        new = eta_k(M) / discharge(M, Kn, eta, Lam, tau, sigma)
        if new > 1:
            return None
        if abs(new - eta) < 1e-6:
            return new
        eta = 0.5 * (eta + new)
    return eta


if __name__ == "__main__":
    if len(sys.argv) not in (6, 7):
        sys.exit(__doc__)
    M, Kn, alpha, tau, sigma, *rest = map(float, sys.argv[1:])
    Lam = alpha + (rest[0] if rest else 0.3)
    b = boundary(M, Kn, Lam, tau, sigma)
    print(f"Kantrowitz limit            {eta_k(M):.3f}")
    print(f"Knudsen-Kantrowitz boundary {b:.3f}" if b else "no contracting inlet starts from the blocked state")

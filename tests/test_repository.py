"""Checks of the formula, the reference theory and the stored data. Run: python3 -m pytest -q tests"""
import csv
import os
import subprocess
import sys

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "python"))
import boundary_layer
import formula
import free_molecular
import kk_boundary as kk


def cases():
    return list(csv.DictReader(open(ROOT + "/cases/cases.csv")))


def test_kantrowitz_limit():
    assert kk.eta_k(6) == pytest.approx(0.6342, abs=1e-4)
    assert kk.eta_k(1.0001) == pytest.approx(1, abs=1e-3)


def test_worked_example():
    assert kk.boundary(6, 0.05, 1.3, 0.6, 1) == pytest.approx(0.716, abs=5e-4)


def test_limits_of_the_formula():
    assert kk.discharge(6, 1e-12, 0.5, 1.3, 0.875, 1) == pytest.approx(1, abs=1e-5)  # Kantrowitz as Kn -> 0
    for tau in (0.15, 0.875):
        molecular = kk.eta_k(6) * 0.5 ** (0.85 - 1)
        for Kn in (1e3, 1e6):
            assert kk.discharge(6, Kn, 0.5, 1.3, tau, 1) == pytest.approx(molecular)
        assert kk.discharge(6, 100, 0.5, 2.3, tau, 1) == pytest.approx(molecular, rel=0.03)
    assert kk.boundary(6, 1.0, 1.3, 0.875, 1) is None  # hot diffuse wall: nothing starts above Kn = 0.9


def test_wall_temperature_sets_the_sign():
    assert kk.boundary(6, 0.1, 1.3, 0.15, 1) < kk.eta_k(6) < kk.boundary(6, 0.1, 1.3, 0.875, 1)


def test_two_implementations_agree():
    for M, Kn, eta, al, tau, s in ((6, 0.1, 0.5, 1, 0.15, 1), (8, 0.7, 0.6, 1.5, 0.7, 0.3)):
        assert kk.discharge(M, Kn, eta, al + 0.3, tau, s) == pytest.approx(formula.D(M, Kn, eta, al, tau, s))


def test_blasius():
    d = boundary_layer.march(0, 1.0, np.geomspace(1, 1e8, 60), slip=False)
    assert d[-1, 0] == pytest.approx(1.7208, abs=2e-3)


def test_blind_cases_are_the_ones_drawn_from_the_recorded_seed():
    drawn = {tuple(map(float, c)) for c in formula.holdout()}
    stored = {
        tuple(float(c[k]) for k in ("mach", "kn", "eta", "alpha", "tau_w", "sigma"))
        for c in cases() if c["group"] == "blind_test"
    }
    assert drawn == stored and len(stored) == 16


def test_blind_test_score():
    X = formula.data(True)
    d = X[:, 6] * np.array([formula.K(m) for m in X[:, 0]]) / X[:, 2]
    e = formula.D(*X[:, :6].T) / d - 1
    assert np.sqrt((e**2).mean()) == pytest.approx(0.036, abs=5e-4)
    assert (abs(e) < 0.05).sum() == 13


def test_fit_score():
    X = formula.data()
    d = X[:, 6] * np.array([formula.K(m) for m in X[:, 0]]) / X[:, 2]
    e = formula.D(*X[:, :6].T) / d - 1
    assert len(X) == 143
    assert np.sqrt((e**2).mean()) == pytest.approx(0.032, abs=5e-4)


def test_every_case_has_a_history_and_every_history_a_case():
    names = {c["name"] for c in cases()}
    files = {f[:-5] for f in os.listdir(ROOT + "/data/runs") if f.endswith(".hist")}
    assert names == files and len(names) == 389


def test_collisionless_runs_agree_with_ray_tracing():
    import runs

    for sigma, tau in ((1.0, 0.875), (0.5, 0.875), (0.1, 0.875)):
        v = runs.get(runs.load(), mode=1, Kn=0.0, eta=0.5, tw=tau, sig=sigma, al=1.0, M=6.0)[0][1]
        assert v["C"] == pytest.approx(free_molecular.trans(0.5, tau, sigma, 200000), abs=0.01)


@pytest.mark.skipif(not os.path.exists(ROOT + "/bin/dsmc"), reason="solver not built; run make")
def test_solver_conserves_energy_and_is_repeatable(tmp_path):
    a = "3 1 0.05 1 1 0 1 0 0.05 50 0.3 5".split()
    for n in ("a", "b"):
        subprocess.run([ROOT + "/bin/dsmc"] + a + [str(tmp_path / n)], check=True, capture_output=True)
    h = np.loadtxt(tmp_path / "a.hist")
    assert (h == np.loadtxt(tmp_path / "b.hist")).all()
    energy = h[:, 4] + 2 * h[:, 5] + 2 * h[:, 6]  # one axial, two transverse, two rotational degrees of freedom
    assert np.ptp(energy) < 1e-4 * energy[0]
    assert h[-1, 4:7].std() < h[0, 4:7].std() / 3  # the three temperatures approach each other

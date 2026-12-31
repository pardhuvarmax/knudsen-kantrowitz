#!/usr/bin/env python3
"""One line per run: inputs from cases/cases.csv, results from data/runs. Writes data/results.csv."""
import csv
import os

import numpy as np

from kk_boundary import eta_k

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")

with open(ROOT + "/cases/cases.csv") as f, open(ROOT + "/data/results.csv", "w", newline="") as g:
    r = csv.DictReader(f)
    w = csv.writer(g, lineterminator="\n")
    w.writerow(r.fieldnames + ["capture", "std_error", "drift", "discharge_factor"])
    for c in r:
        t, q = np.loadtxt(f"{ROOT}/data/runs/{c['name']}.hist")[:, :2].T
        T = t[-1]
        last, before = q[t > 0.75 * T], q[(t > 0.5 * T) & (t <= 0.75 * T)]
        C = last.mean()
        # the discharge factor is only defined for a blocked inlet that stays unstarted
        d = f"{C * eta_k(float(c['mach'])) / float(c['eta']):.4f}" if c["start"] == "1" and C < 0.97 else ""
        w.writerow(list(c.values()) + [f"{C:.4f}", f"{last.std(ddof=1) / len(last) ** 0.5:.4f}", f"{C - before.mean():+.4f}", d])

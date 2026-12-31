#!/usr/bin/env python3
"""Run cases from a case list with the particle solver.

    python3 scripts/run_cases.py --list                       groups and number of cases
    python3 scripts/run_cases.py --group blind_test --jobs 4  run one group into data/rerun/
    python3 scripts/run_cases.py --name X_m1_M6_K0.3_e0.5_a1_t0.875_s1 --check
                                                              rerun one case and compare it with the stored history

Results go to data/rerun/ by default, so the stored runs in data/runs/ are never overwritten.
A case whose output already exists in the output folder is skipped.
"""
import argparse
import collections
import csv
import filecmp
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SOLVER = os.path.join(ROOT, "bin", "dsmc")
ORDER = ["start", "mach", "kn", "eta", "alpha", "lt", "tau_w", "sigma", "dx", "ppc", "t_end", "seed"]


def run(case, out):
    stem = os.path.join(out, case["name"])
    if os.path.exists(stem + ".hist"):
        return case["name"], "skipped"
    env = dict(os.environ, DSMC_X0="-" + case["x_up"], DSMC_Y1=case["y_top"])
    part = stem + ".part"
    r = subprocess.run([SOLVER] + [case[k] for k in ORDER] + [part], env=env, capture_output=True, text=True)
    if r.returncode:
        return case["name"], "FAILED " + r.stderr.strip()
    with open(stem + ".txt", "w") as f:
        f.write(r.stdout.replace(part, case["name"]))
    os.replace(part + ".fld", stem + ".fld")
    os.replace(part + ".hist", stem + ".hist")  # last, so that an interrupted run is not mistaken for a finished one
    return case["name"], r.stdout.strip().split("capture ")[-1]


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("--cases", default=os.path.join(ROOT, "cases", "cases.csv"))
    a.add_argument("--group", action="append")
    a.add_argument("--name", action="append")
    a.add_argument("--all", action="store_true")
    a.add_argument("--jobs", type=int, default=2)
    a.add_argument("--out", default=os.path.join(ROOT, "data", "rerun"))
    a.add_argument("--check", action="store_true", help="compare each history with the one in data/runs")
    a.add_argument("--list", action="store_true")
    o = a.parse_args()
    cases = list(csv.DictReader(open(o.cases)))
    if o.list:
        for g, n in collections.Counter(c["group"] for c in cases).items():
            print(f"{g:16s} {n}")
        return 0
    todo = [c for c in cases if o.all or c["group"] in (o.group or []) or c["name"] in (o.name or [])]
    if not todo:
        a.error("no cases selected; use --all, --group or --name (see --list)")
    if not os.path.exists(SOLVER):
        a.error("solver not built; run make first")
    os.makedirs(o.out, exist_ok=True)
    bad = 0
    with ThreadPoolExecutor(o.jobs) as pool:
        for name, msg in pool.map(lambda c: run(c, o.out), todo):
            if msg.startswith("FAILED"):
                bad += 1
            elif o.check:
                ref = os.path.join(ROOT, "data", "runs", name + ".hist")
                same = filecmp.cmp(ref, os.path.join(o.out, name + ".hist"), shallow=False)
                bad += not same
                msg += "  identical to the stored run" if same else "  DIFFERS from the stored run"
            print(f"{name:52s} {msg}", flush=True)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())

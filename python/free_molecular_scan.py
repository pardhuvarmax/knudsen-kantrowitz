import free_molecular as F
import sys

print("eta al: capture at sigma 0 .05 .1 .2 .5 1 (hot wall)")
for al in (0.25, 0.5, 1, 2, 4):
    F.al = float(al)
    for e in (0.5, 0.64, 0.7, 0.8):
        print(al, e, *("%.3f" % F.trans(e, 0.875, s, 60000) for s in (0, 0.05, 0.1, 0.2, 0.5, 1.0)), flush=True)

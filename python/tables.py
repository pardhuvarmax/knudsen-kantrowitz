#!/usr/bin/env python3
"""LaTeX tables of all runs and of the blind test. usage: tables.py"""

from runs import *
import formula as Cl

Q = load()
rows = []
for a, v in sorted(Q.items(), key=lambda t: (t[0][2], t[0][6], t[0][7], t[0][5], t[0][4], t[0][3], t[0][1], t[0][0])):
    t, m, M, k, e, al, tw, s = a
    rows.append(
        "%g&%s&%g&%g&%g&%g&%s&%.3f&$%+.3f$\\\\"
        % (M, "0" if k == 0 else "%g" % k, e, al, tw, s, "FB"[m], v["C"], v["drift"])
    )
hd = "\\begin{tabular}[t]{@{}c@{\\ \\ }c@{\\ \\ }c@{\\ \\ }c@{\\ \\ }c@{\\ \\ }c@{\\ \\ }c@{\\ \\ }c@{\\ \\ }c@{}}\\toprule$M$&$\\Kn$&$\\eta$&$\\alpha$&$\\tw$&$\\sigma$&&$C$&drift\\\\\\midrule\n"
N = 57
N0 = 34
o = []
ch = [rows[:N0], rows[N0 : 2 * N0]] + [rows[i : i + N] for i in range(2 * N0, len(rows), N)]
for i in range(0, len(ch), 2):
    o.append(
        "\\noindent\\begin{minipage}[t]{\\linewidth}\\centering\\fontsize{7.6}{10.6}\\selectfont\n"
        + "\\hfill\n".join(hd + "\n".join(c) + "\n\\bottomrule\\end{tabular}" for c in ch[i : i + 2])
        + "\n\\end{minipage}\\par\n"
        + ("\\clearpage\n" if i + 2 < len(ch) else "")
    )
open(H + "/../proposal/ch/runs.tex", "w").write("\n".join(o))
print(len(rows), "runs")
X = Cl.data(True)
if len(X):
    y = X[:, 6] * np.array([Cl.K(m) for m in X[:, 0]]) / X[:, 2]
    p = Cl.D(*X[:, :6].T)
    e = p / y - 1
    open(H + "/../proposal/ch/blindrows.tex", "w").write(
        "\n".join(
            "%.1f&%.2g&%.2f&%.1f&%.2f&%.2f&%.3f&%.3f&%.3f&$%+.1f\\%%$\\\\" % (*r[:6], r[6], a, b, 100 * c)
            for r, a, b, c in zip(X, y, p, e)
        )
    )
    print(Cl.stat(e), "| D=1:", Cl.stat(1 / y - 1), "within 5%:", (abs(e) < 0.05).sum(), "of", len(e))
    [
        print(*r[:6], "C %.3f dr %+.3f" % (r[6], r[8]), "D %.3f f %.3f %+.1f%%" % (a, b, 100 * c))
        for r, a, b, c in zip(X, y, p, e)
    ]

# ruff: noqa: E501, I001
"""First massive level of the 1/6 sector of M30: E = 1/6 on both sides (task core-mode, R10709).  Run: python core_mode_heavy.py"""
from collections import Counter

import m30_engine as eng
import numpy as np
from core_mode_matter import load

s = load("M30")
PHI1 = np.array([1, 1, -2]) / 6
hs = {"alpha psi[3] (1/6 + 1/6)": np.array([1, 1, 4]) / 6, "psi[1] (1/3)": np.array([-5, 1, -2]) / 6, "psi[2] (1/3)": np.array([1, -5, -2]) / 6}
new = Counter()
for j in range(3):
    P = s.left(1, j, 7 / 3, exact=True)
    for name, h in hs.items():
        qq = 4 / 3 - h @ h                                  # q^2/2 + H^2/2 - 1/2 = 1/6
        q = eng.right(1, j, qq + 1e-7)
        q = q[np.abs((q * q).sum(1) - qq) < 1e-6]
        if not len(q) or not len(P):
            continue
        f = (P @ s.V)[:, None] - (q @ s.vr)[None] - h @ PHI1 - s.lev / 2
        ok = np.abs(f - f.round()) < 1e-6
        print("right class", j, name, "right states", len(q), "left states", len(P), "allowed pairs", int(ok.sum()))
        for a, _ in zip(*np.nonzero(ok), strict=True):
            p = P[a]
            col = np.abs(s.colour @ p).max() > .5
            weak = abs(s.weak[0] @ p) > .5
            new[name[:3], "colour" if col else "no colour", "doublet" if weak else "singlet",
                "hidden charge" if any(np.abs(f @ p).max() > .5 for f in [*s.hidden, *s.hid2]) else "no hidden charge", round(6 * float(p @ s.Y), 3)] += 1
for k, v in sorted(new.items()):
    print("  ", k, v)

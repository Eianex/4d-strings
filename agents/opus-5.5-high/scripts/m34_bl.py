# ruff: noqa: E501, E741
"""The U(1) of B + L in M34: what every even neutral field but two leaves unbroken, its anomalies, and the masses that need it broken (task m34-base).

The two fields are 85 (charge -2) and 198 (charge +2), with Q 1/3, u and d -1/3, L 1, e -1.  With both off, B + L is an exact gauge symmetry.
Run: python m34_bl.py [OUT.json]
"""

import json
import sys
from collections import Counter, defaultdict

import numpy as np
from m34_engine import load
from m34_orders import KEEP, fields, neutral

PAIR = (85, 198)


def charge(s, odd):
    """B + L of every field: the vector orthogonal to all even neutral singlets but PAIR, to colour, weak, the kept hidden groups; its Y part fixed by Q(H_u) = 0."""
    on = [i for i in neutral(s, odd) if i not in PAIR]
    full = np.vstack([s.P, s.gauge])
    B = np.linalg.svd(full, full_matrices=False)[2][:np.linalg.matrix_rank(full, tol=1e-6)]
    A = np.vstack([s.P[on], s.colour, s.weak, *[s.hidden[i] for i in KEEP]]) @ B.T
    u, w, v = np.linalg.svd(A)
    ker = v[int((w > 1e-6).sum()):] @ B
    assert len(ker) == 2
    q = s.P @ ker.T
    a = [fields(s, "Q")[0], fields(s, "Hu")[0]]
    c = np.linalg.solve(q[a], [1 / 3, 0])
    return q @ c, c @ ker


def rows(s):
    """One field of every (weak, colour) multiplet: representative component."""
    return [i for i in range(len(s.P)) if (not s.col[i] or tuple(s.cw[i]) in ((1, 0), (-1, 0))) and s.t3[i] >= 0]


if __name__ == "__main__":
    s, odd = load()
    b, vec = charge(s, odd)
    out = {}
    y = s.y6 / 6
    print("B + L of the neutral singlets with parity +:", {i: round(float(b[i]), 3) for i in neutral(s, odd) if abs(b[i]) > 1e-6})
    print("odd neutral singlets:", Counter(round(float(b[i]), 3) + 0. for i in neutral(s, odd, 1)), {i: round(float(b[i]), 3) for i in neutral(s, odd, 1) if abs(b[i]) > 1e-6})
    for n in ("Q", "u", "d", "~d", "e", "~e", "L", "Hd", "Hu"):
        print("  ", n, {i: (round(float(b[i]), 3) + 0., "odd" if odd[i] else "even") for i in fields(s, n)})
    an = {"grav": b.sum(), "cubic": (b**3).sum(), "b2 Y": (b * b * y).sum(), "b Y2": (b * y * y).sum()}
    an |= {f"group {k} ({len(f)} roots)": (b * ((s.P @ f.T)**2).sum(1)).sum() / len(f) for k, f in enumerate(s.factors)}
    print("anomalies of B + L:", {k: round(float(x), 9) + 0. for k, x in an.items()})
    print("other U(1)s, largest trace:", max(abs((s.P @ v).sum()) for v in np.eye(s.P.shape[1])))
    cen = defaultdict(Counter)
    for i in rows(s):
        c, w, yy = s.kind[i]
        h = tuple(k for k, f in enumerate(s.hidden) if np.abs(f @ s.P[i]).max() > .1)
        cen[c, w, round(float(s.y6[i]), 2)][round(float(b[i]), 3) + 0., h] += 1
    for k, v in sorted(cen.items()):
        print("  ", k, dict(v))
    out["anomalies"] = {k: float(x) for k, x in an.items()}
    if len(sys.argv) > 1:
        json.dump(out, open(sys.argv[1], "w"), indent=0)

# ruff: noqa: E501, E731, E741
r"""Strings with electric charges in units of 1/2: can every half-charged massless state be confined?  (task asym-planes, part 2b)

Necessary condition, exact: an element h of the centre of the hidden non-abelian factors with (w + h).p integer for every massless p.  Then every half-charged state carries
hidden centre charge, and every neutral vev keeps h (w.p = 0 gives h.p integer), so only bound states of whole charge are left IF the hidden factor used by h stays unbroken and confines (that is assumed, not computed).
For each hypercharge that passes: the half turn, D = 0 and masses by charges as in asym_planes_all.py (all neutral states on: the hidden factor may be broken there), and D = 0 with neutral states that are singlets of the factors used by h.
Run: python FILE SCAN.json OUT.json
"""
import itertools
import json
import sys
from collections import Counter

import numpy as np
from asym_planes_all import second, study
from asym_planes_flat import flat
from asym_planes_lattice import algebra, states
from asym_planes_scan import colour


def centres(r, c, w):
    """[(name, simple roots, minuscule coweights)] of every hidden non-abelian factor."""
    out = []
    for nm, s in algebra(r):
        if np.abs(s @ np.vstack([c, w]).T).max() > 1e-6 or any(np.abs(np.abs(s @ v) - 2).min() < 1e-6 for v in (*c, w)):
            continue
        W = np.linalg.pinv(s).T                                        # fundamental coweights
        own = r[np.linalg.norm(r - r @ np.linalg.pinv(s) @ s, axis=1) < 1e-6]
        out.append((nm, s, [v for v in W if np.abs(own @ v).max() < 1.001]))
    return out


def confining(st, c, w2, w):
    """All products h of centre elements with (w + h).p integer: lists of the factors used, fewest first."""
    r, k, T = st
    P = np.vstack([r, T])
    f = centres(r[k == 0], c, w2)
    a = P @ w
    good = []
    for ch in itertools.product(*[[None, *range(len(v))] for _, _, v in f]):
        b = a + sum((P @ f[i][2][j] for i, j in enumerate(ch) if j is not None), np.zeros(len(P)))
        if np.abs(b - np.round(b)).max() < 1e-3:
            good.append([i for i, j in enumerate(ch) if j is not None])
    return sorted(good, key=len), f


if __name__ == "__main__":
    d = json.loads(open(sys.argv[1]).read())
    res = []
    for case, kinds in d.items():
        name = case.split()[0]
        c, w2 = colour(name)
        tot = Counter()
        for j, s in enumerate(kinds):
            st = None
            for z in s["sol"]:
                if z["miss"]:
                    continue
                st = st or states(name, second(case), [np.array(v) for v in s["x"]])
                r, k, T = st
                w = np.array(z["w"])
                P = np.vstack([r, T])
                a = P @ w
                whole = bool(np.abs(a - np.round(a)).max() < 1e-3)
                good, f = ([[]], []) if whole else confining(st, c, w2, w)
                tot[z["kY"], "whole" if whole else "confinable" if good else "free halves"] += 1
                if whole or not good:
                    continue
                o = study(case, s, z)
                N = np.vstack([r[k == 1], T])
                N = -N[(np.abs(N @ w) < 1e-3) & (np.abs(N @ np.vstack([c, w2]).T).max(1) < 1e-3)]
                A = -3 * (r[k == 1].sum(0) + T.sum(0))
                keep = []
                for g in good:
                    S = np.vstack([f[i][1] for i in g])
                    n = N[np.abs(N @ S.T).max(1) < 1e-3]
                    keep.append(["+".join(f[i][0] for i in g), bool(np.abs(A).max() < 1e-6 or (len(n) and flat(n, A)[0]))])
                res.append({"case": case, "kind": j, "kY": z["kY"], "w": z["w"], "algebra": s["algebra"], "confining, D = 0 without breaking it": keep, **o})
        print(case, {str(k): v for k, v in sorted(tot.items())}, flush=True)
    for o in res:
        print(o["case"], o["kind"], o["kY"], "".join(o["algebra"]), {k: v for k, v in o.items() if k not in ("case", "kind", "kY", "w", "algebra")}, flush=True)
    with open(sys.argv[2], "w") as fh:
        json.dump(res, fh)

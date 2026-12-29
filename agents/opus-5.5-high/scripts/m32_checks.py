# ruff: noqa: E501, E741
"""Checks of M32: independent spectrum and cubic terms, B - L, every parity, redefinitions, neutrino masses (task m32-vacuum).

Run: python m32_checks.py [OUT.json]      (about ten minutes)
"""

import itertools
import json
import sys
from collections import Counter

import numpy as np
from m30_quartic import Quartic
from m32_engine import coordinates, entry
from m32_orders import Terms, fields, kept, load, neutral
from m32_physics import SETS, bl, redefinition
from scipy.optimize import linprog


def rank(x):
    return int(np.linalg.matrix_rank(x, tol=1e-6))


def cone(P):
    """Which rows D = 0 allows to be on."""
    q = P @ np.linalg.svd(P, full_matrices=False)[2].T
    return [i for i in range(len(P)) if -linprog(-np.eye(len(P))[i], A_eq=q.T, b_eq=np.zeros(q.shape[1]), bounds=(0, 1), method="highs").fun > 1e-6]


def parity_table(s, perm):
    """For every parity: U(1)s left by all the even fields that D = 0 allows, and extra pairs without mass (stored cone rule)."""
    from sixth_susy_parity import Even, pairs, parities

    r = entry()
    M, _ = coordinates(s, r)
    _, X, Z = parities(M)
    base = np.vstack([s.colour, s.weak, s.Y[None], *kept(s)])
    N = neutral(s, np.zeros(len(s.P)))
    SM = [i for k in ("Q", "u", "d", "e", "L", "Hu") for i in fields(s, k)]
    seen = {}
    for z in Z:
        old = (X @ z % 2).astype(bool)
        o = np.zeros(len(perm), bool)
        o[perm] = old
        seen.setdefault((tuple(o[N]), tuple(o[SM])), (o, old))
    out = Counter()
    for o, old in seen.values():
        on = [i for i in N if not o[i]]
        on = [on[i] for i in cone(s.P[on])]
        v = Even(M, old, r["confining"])
        v.prepare()
        top = sum(all(bool(o[i]) == w for i, w in zip(t, (1, 1, 0), strict=True)) for t in ((205, 221, 192), (205, 220, 193)))
        out[(rank(np.vstack([s.P, s.gauge])) - rank(np.vstack([base, s.P[on]])), sum(x[3] for x in pairs(v, old)), top)] += 1
    return len(Z), out


def redefinitions(s, Q, on):
    """Four-field terms of W: with a massless exchange, exactly zero, and which of the former come from a cubic term by phi -> phi + c phi phi."""
    W = {tuple(sorted(m)) for m in Terms(s, on, 4).coupled((), lo=4).get(4, [])}
    n = Counter()
    for f in W:
        v = [Q.lam(*x) for x in itertools.permutations(f)]
        kind = "exchange in some order of the vertices" if any(x[1] for x in v) else "zero" if max(abs(x[0]) for x in v) < 1e-9 else "finite, equal in all orders" if np.ptp([abs(x[0]) for x in v]) < 1e-8 else "finite, not equal"
        n[(kind, "from a cubic" if redefinition(s, f) else "not from a cubic")] += 1
    return dict(n)


def neutrinos(s, o, b, on, top=5):
    """Orders of the terms that break B - L by one field N, and of the Majorana terms N N N~ N~, for the light N."""
    T = Terms(s, on, top)
    N = neutral(s, o, 1)
    Np, Nm = [i for i in N if b[i] > .5], [i for i in N if b[i] < -.5]
    least = lambda *G: min((min(T.coupled(f), default=99) for f in itertools.product(*G)), default=99)      # noqa: E731
    col = lambda k, w: [i for i in s.comp(k, w, 0) if o[i]]              # noqa: E731
    u, d1, d2 = s.comp(("3b", 1, -4), (-1, 0), 0), col(("3b", 1, 2), (1, -1)), col(("3b", 1, 2), (0, 1))
    Q, d0, L = fields(s, "Q"), [i for i in fields(s, "d") if o[i]], [94, 96, 98]
    rows = {n: {"L H_u": least(L, [189, 190], [n]), "udd": least(u, d1, d2, [n]), "QLd": least(Q, L, d0, [n]), "N~": least([n], Nm)} for n in Np}
    t = T.table(Np, Nm)
    r = np.random.default_rng(0)
    m = np.where(t >= 0, .2 ** np.maximum(t, 0) * r.normal(size=t.shape), 0)
    w, v = np.linalg.svd(m)[:2]
    k = int((v > 1e-12).sum())
    light = [Np[i] for i in range(len(Np)) if np.linalg.norm(w[i, k:]) > .3]
    maj = Counter()
    for x, y in itertools.combinations_with_replacement(light, 2):
        for z in itertools.combinations_with_replacement(Nm, 2):
            j = least([x], [y], [z[0]], [z[1]])
            if j < 99:
                maj[f"{x} {y} | {z[0]} {z[1]} | {j}"] += 1
    return {"net N": len(Np) - len(Nm), "light N": light, "rank of N N~": k, "one N": rows, "Majorana terms": list(maj)}


if __name__ == "__main__":
    s, odd, perm = load()
    o, res = odd[1], {}
    from sixth_susy_engine import cubics

    M, _ = coordinates(s, entry())
    c = {tuple(sorted(int(perm[i]) for i in t)) for t in cubics(M.ch)}
    res["fields"], res["cubic terms equal to the stored engine"] = len(s.P), [len(c), c == set(s.triples)]
    res["signs (violation, identities)"] = s.gauge_check()
    b = bl(s)
    y = s.P @ s.Y
    res["B-L"] = {k: sorted({round(float(x), 3) + 0. for x in b[fields(s, k)]}) for k in ("Q", "u", "d", "e", "L", "Hu", "Hd", "N", "~Q", "~d", "~e")}
    res["B-L anomalies"] = [float(abs(x)) for x in (b.sum(), (b**3).sum(), (b**2 * y).sum(), (b * y**2).sum(), *((b * ((s.P @ f.T)**2).sum(1)).sum() for f in s.factors))]
    res["largest |B-L| of an even neutral field"] = float(np.abs(b[[i for i in fields(s, "N") if not o[i]]]).max())
    n, t = parity_table(s, perm)
    res["parities"] = n
    res["parities by (U(1)s left, extra pairs without mass, cubic top terms)"] = {str(k): v for k, v in t.items()}
    res["four neutral fields"] = {str(k): v for k, v in redefinitions(s, Quartic(s, 0), neutral(s, o)).items()}
    for k, on in SETS.items():
        res[k] = neutrinos(s, o, b, on)
    for k, v in res.items():
        print(k, v)
    if len(sys.argv) > 1:
        json.dump(res, open(sys.argv[1], "w"), indent=0, default=str)

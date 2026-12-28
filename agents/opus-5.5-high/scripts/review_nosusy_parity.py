# ruff: noqa: E501
r"""Is the parity of the two halves exact beyond perturbation theory?  (task review-nosusy, part C; own spectrum.)

P = e(p.3 xi), xi in L with xi.delta = 1/2 mod 1.  A rotation by P moves the axion by 3 xi.A, with A_H = sum over left-handed fermions of 2 T_H p, the same vector for
every simple factor H at level 1 (Green-Schwarz).  One instanton of H carries exp(-S + i a) and as many zero modes as the sum of 2T.  P survives instantons only if
3 xi.A is an integer, that is, if the number of zero modes in half 1 is even.
Run: python FILE INPUT.pkl OUT.json [V ...]
"""
import json
import pickle
import sys
from collections import Counter

import numpy as np
from review_nosusy_slope import String, frac


def is_(x, v):
    return np.abs(frac(x - v + 1e-7) - 1e-7) < 1e-5


def components(g):
    lab = np.arange(len(g))
    adj = np.abs(np.round(g @ g.T)) > 0
    while True:
        new = np.array([lab[r].min() for r in adj])
        if (new == lab).all():
            return [g[lab == k] for k in np.unique(lab)]
        lab = new


def fermions(S):
    """Left-handed massless fermions: (weights, copies, half)."""
    L0, all_ = [w for w, j in S.star if j == 0], [w for w, _ in S.star]
    out = []
    u = S.short(L0, 0)
    u = u[is_(u @ S.d, .5)]
    out += [(u[is_(u @ S.v, 1 / 3)], 3, 0), (u[is_(u @ S.v, 0)], 1, 0)]
    t = S.short(all_, 16)
    out.append((t[is_(t @ S.d, .5)], 3, 0))
    u = -S.short(L0, 9)
    out += [(u[is_(u @ S.v, -1 / 3)], 3, 1), (u[is_(u @ S.v, 0)], 1, 1)]
    out.append((-S.short(all_, 25), 3, 1))
    p = np.vstack([x for x, _, _ in out])
    n = np.concatenate([np.full(len(x), c) for x, c, _ in out])
    h = np.concatenate([np.full(len(x), a) for x, _, a in out])
    return p, n, h


def gauge(S):
    g = S.short([w for w, j in S.star if j == 0], 0)
    return g[is_(g @ S.v, 0) & is_(g @ S.d, 0)]


def odd_vector(S):
    """xi in L with xi.delta = 1/2 mod 1: a root of L if there is one."""
    x = S.short([w for w, j in S.star if j == 0], 0)
    return x[is_(x @ S.d, .5)][0]


def study(S):
    p, n, h = fermions(S)
    g = gauge(S)
    xi = odd_vector(S)
    assert (is_(p @ (3 * xi), .5) == (h == 1)).all()
    fac = components(g)
    A, idx = [], []
    for f in fac:
        t = (p @ f[0]) ** 2 / 2                                      # sum over a multiplet: 2 T
        A.append((n * t) @ p)
        idx.append((round(float((n * t)[h == 0].sum()), 6), round(float((n * t)[h == 1].sum()), 6)))
    A = np.array(A)
    grav = n @ p
    a = A[0]
    return {"fermions": int(n.sum()), "factors": len(fac), "GS universal": float(np.abs(A - a).max()), "gravity 12": float(np.abs(grav - 12 * a).max()), "A": a, "A^2": float(a @ a),
            "3 xi.A mod 1": round(float(frac(3 * xi @ a + 1e-7)), 4), "index halves": idx, "p": p, "n": n, "h": h, "fac": fac}


if __name__ == "__main__":
    inp = pickle.load(open(sys.argv[1], "rb"))
    vs = [tuple(map(int, x.split(","))) for x in sys.argv[3:]] or sorted(inp["lattices"]["E6E6E6A2A2"][2])
    c, rows = Counter(), []
    for V in vs:
        r = study(String(inp, "E6E6E6A2A2", V))
        par = {int(b) % 2 for _, b in r["index halves"]}
        rows.append({"V": V, "fermions": r["fermions"], "anomalous U(1)": r["A^2"] > 1e-6, "zero modes in half 1, by factor": [int(b) for _, b in r["index halves"]], "3 xi.A mod 1": r["3 xi.A mod 1"],
                     "checks": [round(r["GS universal"], 9), round(r["gravity 12"], 9)]})
        assert len(par) == 1 and (par == {1}) == (abs(r["3 xi.A mod 1"] - .5) < 1e-3)
        c["anomalous U(1)" if r["A^2"] > 1e-6 else "no anomalous U(1)", "odd" if par == {1} else "even"] += 1
        if len(vs) < 10:
            print(rows[-1])
    print(c, "largest failure of the universal relations", np.array([r["checks"] for r in rows]).max(0))
    json.dump(rows, open(sys.argv[2], "w"))

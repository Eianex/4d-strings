# ruff: noqa: E501, E741
r"""All one-loop masses of a string of turn_theorem_sixh (right turn (1/6, 1/6, 1/3), separate h) and its D-flat directions  (task nosusy-sixth, step 2).

Multiplets: left weights of the same sector joined by roots of the gauge group.  One mass matrix for each multiplet with a <= 3 (the others are antiparticles).
Slopes: V = sum m_i^2 t_i + D^2 / 2, t_i = |phi_i|^2; a direction with sum t_i w_i = 0 is flat for the gauge forces;  least slope = min m.t over them (linear programme), searched together with the absence of quartic F terms (branches).
Run: python FILE SIX.json OUT.json I J M [TORSION]
"""
import json
import sys
import time

import numpy as np
from nosusy_sixth_torus import Current, Torus, scalars
from origin22_half import factors
from scipy.optimize import linprog
from turn_theorem_sixh import Six, spectrum


def multiplets(S, R):
    """[(a, b, [indices of weights])] of the list S of ((a, b), w)."""
    left, out = set(range(len(S))), []
    at = {}
    for i, (s, w) in enumerate(S):
        at[(*s, *np.round(w, 3) + 0.)] = i
    while left:
        i = left.pop()
        todo, m = [i], [i]
        while todo:
            j = todo.pop()
            for y in S[j][1] + R:
                k = at.get((*S[j][0], *np.round(y, 3) + 0.))
                if k in left:
                    left.discard(k)
                    todo.append(k)
                    m.append(k)
        out.append((S[i][0], sorted(m)))
    return sorted(out, key=lambda x: (x[0], len(x[1]), x[1]))


def least(w, m):
    """(least slope, support) over t >= 0, sum t = 1, sum t w = 0."""
    A = np.vstack([w.T, np.ones(len(w))])
    r = linprog(m, A_eq=A, b_eq=np.r_[np.zeros(w.shape[1]), 1], bounds=(0, None), method="highs")
    return (float(r.fun), r.x) if r.status == 0 else (None, None)


def chiral(M, rows, S, r):
    """Every complex field with its orientation r_1 + r_2 + r_3 = 1: weights, K0, power of the turn, one-loop m^2 (least eigenvalue of its multiplet), F = lam - w.w' / 2.
    Without odd scalars the tree energy is that of an N = 1 string:  F >= 0, and F_12 = 0 when the two fields have no common F term at quartic order."""
    from nosusy_sixth_quartic import fields, quartic
    w, K, lab = fields("six", r)
    lam, _, _ = quartic(w, K, Current(M.x, M.S0[1:], M.order))
    g = np.sign(np.round(K[:, 9:].sum(1), 4))
    assert (g != 0).all() and not any(b for _, b in lab)
    w, K, a = w * g[:, None], K * g[:, None], (np.array([x for x, _ in lab]) * g).astype(int) % M.order
    m = {}
    for z in rows:
        for q in z["index"]:
            for s in (1, -1):
                m[(s * z["sector"][0] % M.order, *np.round(s * S[q][1], 3) + 0.)] = z["m2"][0]
    F = lam - w @ w.T / 2
    assert F.min() > -1e-3, F.min()
    return w, K, a, np.array([m[(k, *np.round(x, 3) + 0.)] for k, x in zip(a.tolist(), w, strict=True)]), F


def flat(w, m, F, keep, cap=4000):
    """Least slope over t >= 0, sum t = 1 with D = 0 and no F term among the fields that are on: branch on the pairs that couple.  Returns (slope, fields, t, nodes, complete)."""
    bad, best, n = F > 1e-3, [None, None, None], [0]

    def rec(k):
        n[0] += 1
        i = np.flatnonzero(k)
        if n[0] > cap or not len(i):
            return
        f, t = least(w[i], m[i])
        if f is None or best[0] is not None and f >= best[0] - 1e-6:
            return
        s, t = i[t > 1e-8], t[t > 1e-8]
        B = bad[np.ix_(s, s)] * t[:, None] * t
        if not B.any():
            best[:] = f, s, t
            return
        x = s[np.unravel_index(B.argmax(), B.shape)[0]]
        a, b = k & ~bad[x], k.copy()
        b[x] = False
        rec(a)
        rec(b)
    rec(keep.copy())
    return *best, n[0], n[0] <= cap


def study(M, node=None):
    fer, vec, sca, neu = spectrum(M)
    R = np.unique(np.round(np.array(vec), 6), axis=0)
    fac = factors(R)
    s = scalars(M)
    S = [((a, b), w) for (a, b, *_), (w, _) in s.items()]
    K = [k for _, k in s.values()]
    T, cur, rows = Torus(M, node), Current(M.x, M.S0[1:], M.order), []
    for (a, b), m in multiplets(S, R):
        if a > M.order // 2:
            continue
        t0 = time.time()
        i = m[0]
        X, mis, lg, _ = T.mass(S[i][1], a, K[i], cur)
        rows.append({"sector": [a, b], "weights": len(m), "index": m, "copies": len(K[i]), "m2": np.linalg.eigvalsh(X).tolist(), "misfit": float(mis), "log": float(lg), "w": S[i][1].tolist(), "r": [np.round(k[8:], 4).tolist() for k in K[i]],
                     "dynkin": [np.round(c @ S[i][1]).astype(int).tolist() for _, c in fac]})
        print(rows[-1]["sector"], len(m), "copies", len(K[i]), "m2", np.round(rows[-1]["m2"], 3), "misfit", round(float(mis), 4), "log", f"{lg:.0e}", "sec", round(time.time() - t0), flush=True)
    return rows, S, fac, neu


if __name__ == "__main__":
    i = [int(x) for x in sys.argv[3:]]
    r = next(x for x in json.load(open(sys.argv[1]))["rows"] if x["i"] == i)
    M = Six([np.array(x) for x in r["v"]], [np.array(x) for x in r["u"]])
    print(r["group"], r["scalars"], r["weyl"], flush=True)
    rows, S, fac, neu = study(M)
    w, K, a, m2, F = chiral(M, rows, S, r)
    plane = np.where(a == 0, np.abs(K[:, 9:]).argmax(1) + 1, 0)
    res = {}
    for name, keep in (("planes of 1/6", (plane == 1) | (plane == 2)), ("plane of 1/3", plane == 3), ("power 1", a % 4 == 1), ("power 2", a % 6 % 4 == 2), ("power 4", a == 4), ("power 3", a == 3), ("all", a >= 0)):
        f, s, x, n, done = flat(w, m2, F, keep)
        res[name] = {"fields": int(keep.sum()), "least slope": f, "nodes": n, "complete": done, "support": [] if s is None else [[int(a[q]), round(float(m2[q]), 3), round(float(y), 4)] for q, y in zip(s, x, strict=True)]}
        print(name, res[name], flush=True)
    for z in rows:
        z.pop("index")
    json.dump({"i": i, "group": r["group"], "v": r["v"], "u": r["u"], "rows": rows, "flat": res}, open(sys.argv[2], "w"))

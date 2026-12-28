# ruff: noqa: E501, E741
r"""All one-loop masses of a string of turn_theorem_sixh (right turn (1/6, 1/6, 1/3), separate h) and its D-flat directions  (task nosusy-sixth, step 2).

Multiplets: left weights of the same sector joined by roots of the gauge group.  One mass matrix for each multiplet with a <= 3 (the others are antiparticles).
Slopes: V = sum m_i^2 t_i + D^2 / 2, t_i = |phi_i|^2; a direction with sum t_i w_i = 0 is flat for the gauge forces;  least slope = min m.t over them (linear programme), with a vector xi as certificate when it is >= 0 (R9580).
Run: python FILE SIX.json OUT.json I J M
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


def fields(M, rows, S):
    """One entry per complex field: weight, least m^2, (sector, multiplet).  Chiral fields have r_1 + r_2 + r_3 = 1; those of a > 3 are read from their antiparticles; degenerate right states count once, with the least eigenvalue."""
    w, m, lab = [], [], []
    s = scalars(M)
    for q, z in enumerate(rows):
        a, b = z["sector"]
        for j in z["index"]:
            x = S[j][1]
            sg = {int(np.sign(round(k[9:].sum(), 3))) for k in s[(a, b, *np.round(x, 4))][1]}
            for g in sg if a in (0, 3) else sorted(sg):
                if a in (0, 3) and g < 0:                                 # its antiparticle is in the same sector
                    continue
                w.append(g * x)
                m.append(z["m2"][0])
                lab.append(((a if g > 0 else -a % M.order, b), q))
    return np.array(w), np.array(m), lab


def study(M, node=None, every=False):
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
    i = [int(x) for x in sys.argv[3:6]]
    r = next(x for x in json.load(open(sys.argv[1]))["rows"] if x["i"] == i)
    M = Six([np.array(x) for x in r["v"]], [np.array(x) for x in r["u"]])
    print(r["group"], r["scalars"], r["weyl"], flush=True)
    rows, S, fac, neu = study(M)
    w, m2, lab = fields(M, rows, S)
    f, t = least(w, m2)
    print("complex fields", len(w), "| least slope of a D = 0 direction", f)
    sup = [] if t is None else [(round(float(t[k]), 4), lab[k], round(float(m2[k]), 2), np.round(w[k], 3).tolist()) for k in np.flatnonzero(t > 1e-8)]
    for x in sup:
        print(x[:3])
    for z in rows:
        z.pop("index")
    json.dump({"i": i, "group": r["group"], "v": r["v"], "u": r["u"], "rows": rows, "least slope": f, "support": sup}, open(sys.argv[2], "w"))

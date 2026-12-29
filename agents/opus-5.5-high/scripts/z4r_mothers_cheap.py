# ruff: noqa: E501, E741
r"""Tests of a few seconds, before the class test, of the strings that pass z4r_mothers_filter.py  (task z4r-mothers, step 2)

Massless fields from the 18-element engine (z4r_shift_classes.load).  For each hidden SU(3) / SU(5) H that is balanced:
 - neutral fields that are singlets of H are switched on (no class asked: necessary only) with D = 0 for all Cartan charges, Fayet-Iliopoulos term included;
 - U(1)s left when everything they can break is broken;   - which kinds of extra matter can be massive by gauge charge alone (perfect matching), the matter of H included;
 - range of x = 1/alpha where the forces meet, all superpartners at m_S, pair masses free, and whether it holds the x that the condensate of H asks for a gravitino of that mass (table of dilaton-target.md).
Run: python FILE FILTER.json OUT.json turn|pure [parents ...]
"""
import json
import sys
import time
from collections import Counter, defaultdict

import a2cubed_lattices as al
import numpy as np
import z4r_mothers_filter as zf
import z4r_shift_classes as zs
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching
from z4r_shift_vacuum import flat, meet


def x_of(C, m):
    """x = 1/alpha for which a pure SU(C) of level 1 gives a gravitino of mass m: dilaton-target.md, 1e9 GeV at 9.3 (SU(3)) and 6e9 at 13.3 (SU(5)); slope C ln 10 / 2 pi per power of ten."""
    x0, m0 = {3: (9.3, 1e9), 5: (13.3, 6e9)}[C]
    return x0 + C / 2 / np.pi * np.log(m0 / m)


def light(fl):
    """{(rep, |6 Y|): number of extra pairs}"""
    E = Counter()
    cnt = Counter(f.lab for f in fl.f)
    for (l1, l2, t, y), k in cnt.items():
        c = cnt[-l1, -l2, -t, -y]
        if l1 == 0 and l2 == 1 and t == 1:
            E["(3,2)", y] = min(k, c)
        elif (l1, l2, t) == (0, 1, 0):
            E["(3,1)", y] = min(k, c)
        elif (l1, l2) == (0, 0) and t == 1 and y >= 0:
            E["(1,2)", y] = min(k, c) - (y == 3) if y else k / 2
        elif (l1, l2, t) == (0, 0, 0) and y > 0:
            E["(1,1)", y] = min(k, c)
    return {k: v for k, v in E.items() if v > 0}


def matching(q0, I, J, inside):
    if not I or not J:
        return 0
    m = np.array([[inside(q0[i] + q0[j]) for j in J] for i in I], int)
    return int((maximum_bipartite_matching(csr_matrix(m)) >= 0).sum()) if m.any() else 0


def study(r, lats):
    lat, h, s, x = lats[r["case"]], np.array(r["h"]) / 144, np.array(r["s432"]) / 432, r["sm"][0]
    y = x["sol"][0]
    fl = zs.load(lat, h, s, r["kappa"], x["c"], x["w"], y["Y"])
    q0 = np.array([f.charge for f in fl.f], dtype=np.int64)
    q, lab, alg = lat.euclid(q0 / 432), [f.lab for f in fl.f], fl.alg
    _, d, vt = np.linalg.svd(lat.euclid(lat.I), full_matrices=False)
    B = vt[d > 1e-9]
    tr = q.sum(0) @ B.T
    ex, E = zs.forces(fl, y["kY"], x["levels"][0])[0], light(fl)
    F = meet({k: v for k, v in E.items()}, {}, y["kY"] / x["levels"][1], 1.)
    neutral = [i for i, l in enumerate(lab) if l == (0, 0, 0, 0)]
    kinds = defaultdict(list)
    for i, l in enumerate(lab):
        kinds[l].append(i)
    out = {"fields": len(lab), "extra pairs [Q, u, d, H, e], others": ex, "forces": F, "groups": []}
    for u in r["hidden"]:
        if u["unbalanced weights"]:
            continue
        k, n = u["factor"], u["SU"]
        R = zf.positive(np.array(alg[k][2]))
        c = np.array(zf.chain(np.vstack([R, -R]), n - 1))
        sg = [i for i in neutral if np.abs(q[i] @ c.T).max() < 1e-6]
        g = {"in": u["in"], "SU": n, "neutral singlets": len(sg)}
        out["groups"].append(g)
        m = flat(q[sg] @ B.T, tr) if sg else None
        g["D = 0"] = m is not None
        if m is None:
            continue
        S = [i for i, z in zip(sg, m, strict=True) if z]
        rk, left, whole = int(np.linalg.matrix_rank(q[S], 1e-6)), 0, []
        for j in range(len(alg)):
            if j not in (x["c"], x["w"]):
                W = zf.positive(np.array(alg[j][2]))
                W = W[np.abs(W @ q[S].T).max(1) < 1e-6]
                if len(W):
                    a = int(np.linalg.matrix_rank(W, 1e-6))
                    left += a
                    whole.append([f"{alg[j][0]}_{alg[j][1]}", a, 2 * len(W)])
        g["on"], g["hidden left [group, rank, roots]"], g["U(1) left"] = len(S), whole, len(B) - 4 - rk - left
        b = al.lattice_basis(q0[S]).astype(float)
        pin = np.linalg.pinv(b)
        inside = lambda v, pin=pin, b=b: np.abs(np.round(v @ pin) @ b - v).max() < 1e-3   # noqa: E731
        stuck = {}
        for l, I in kinds.items():
            if l < tuple(-z for z in l) or l[0]:
                continue
            J = kinds.get(tuple(-z for z in l), [])
            fam = {(0, 1, 1, 1): 3, (0, 1, 0, 4): -3, (0, 1, 0, -2): -3, (0, 0, 1, -3): 3, (0, 0, 1, 3): -3, (0, 0, 0, 6): 3}.get(l, 0)
            if l == (0, 0, 0, 0) or (l[1], l[2]) not in ((1, 1), (1, 0), (0, 1), (0, 0)):
                continue
            want = min(len(I), len(J)) - (abs(l[3]) == 3 and l[2] == 1)
            z = matching(q0, I, J, inside)
            if z < want or (len(I) - len(J) != fam):
                stuck[str(l)] = [len(I), len(J), z]
        w = np.round(2 * q @ c.T / (c[0] @ c[0])).astype(int)
        mine = [i for i in neutral if w[i].any()]
        z = matching(q0, mine, mine, inside)
        if z < len(mine):
            stuck["neutral matter of H"] = [len(mine), z]
        g["2T of H"] = float((w[:, 0] ** 2).sum() / 2)
        g["kinds that keep massless states by charge"] = stuck
        g["x of H at gravitino 3e3, 1e9, 1e10, 1e11"] = [round(x_of(n, z), 1) for z in (3e3, 1e9, 1e10, 1e11)]
        g["forces and condensate at"] = [z for z in ("3e+03", "1e+09", "1e+10", "1e+11") if F[z] and F[z][0] - 1 <= x_of(n, float(z)) <= F[z][1] + 1]
        g["pass"] = bool(g["U(1) left"] == 0 and not stuck and g["forces and condensate at"])
    out["pass"] = any(g.get("pass") for g in out["groups"])
    return out


def main(src, path, kind, *which):
    zs.turn(kind)
    zs.co.vectors = zs.vectors
    zs.fast()
    lats, rows, cnt, t0 = zs.zp.lats(), [], Counter(), time.time()
    for n, r in enumerate(json.load(open(src))["rows"]):
        if not r["pass"] or (which and str(r["parent"]) not in which):
            continue
        o = study(r, lats)
        cnt["looked at"] += 1
        cnt["D = 0"] += any(g["D = 0"] for g in o["groups"])
        cnt["and no U(1)"] += any(g.get("U(1) left") == 0 for g in o["groups"])
        cnt["and all masses allowed by charge"] += any(g.get("U(1) left") == 0 and not g["kinds that keep massless states by charge"] for g in o["groups"])
        cnt["and forces with the condensate"] += o["pass"]
        rows.append({"row": n} | r | o)
        print(n, r["parent"], r["algebra"], o["extra pairs [Q, u, d, H, e], others"], "PASS" if o["pass"] else "", [{k: g.get(k) for k in ("in", "SU", "D = 0", "U(1) left", "kinds that keep massless states by charge", "forces and condensate at")} for g in o["groups"]], dict(cnt), round(time.time() - t0), "s", flush=True)
        json.dump({"count": dict(cnt), "rows": rows}, open(path, "w"), default=str)


if __name__ == "__main__":
    main(*sys.argv[1:])

# ruff: noqa: E501, E741
r"""M30 or M31 divided by one shift that keeps their colour and weak group: families, content, exact first-order masses  (task sixth-shifts, steps 1 and 2)

Order 2: all classes.  Order 3: all classes where at least one first-order up mass of the parent survives (Q, u and H_u all kept); for M31 also one lepton mass.
Counted as failing, in this order: colour or weak enlarged | net Q not three | no hypercharge with three complete net families | (kept) content.
Run: python FILE S1_OR_S3 2_OR_3 OUT.json [CAP]
"""
import json
import sys
import time
from collections import Counter

import numpy as np
from nosusy_e6_scan import basis, fractional, solve, species
from nosusy_z3_class import algebra
from sixth_shifts_engine import Shifted, shifts
from sixth_shifts_scan import BASE, L, SModel, anomaly
from sixth_shifts_three import classes, heavy
from sixth_susy_scan import numbers
from sixth_susy_yukawa import masses
from turn_theorem_all import rotated

FAM = {("Q", 1.): 3, ("3b", -4.): 3, ("3b", 2.): 3, ("2", 3.): -3, ("1", 6.): 3}


def net(N):
    """Net numbers by species."""
    out = Counter()
    for (nm, y), v in N.items():
        y = y + 0.
        if nm in ("Q", "3b"):
            out[nm, y] += v
        elif nm in ("~Q", "3"):
            out[{"~Q": "Q", "3": "3b"}[nm], -y + 0.] -= v
        elif y > 0:
            out[nm, y] += v
        elif y < 0:
            out[nm, -y] -= v
    return {k: v for k, v in out.items() if v}


def content(p, c, w, Y):
    N = numbers(p, c, w, Y)
    ex = {f"{k} {q:g}": v for (k, q), v in N.items()}
    return {"kY": round(float(2 * Y @ Y), 4), "mirror Q": int(N["~Q", -1.]), "Higgs": int(N["2", 3.]), "extra e": int(N["1", -6.]), "extra d": int(N["3", -2.]), "extra u": int(N["3", 4.]), "fractional": int(fractional(p, c, w, Y).sum()), "numbers": ex}


def same(al, s):
    """Index of the simple factor with exactly the simple roots s (up to its Weyl group), or None."""
    for i, (_n, t) in enumerate(al):
        if len(t) == len(s) and np.linalg.norm(s - s @ np.linalg.pinv(t) @ t) < 1e-6:
            return i
    return None


def one(d, M, q, n, k, cap):
    S = Shifted(L, d["V"], q, n, k)
    g = S.gauge()
    al = algebra(g)
    ic, iw = same(al, M.c), same(al, M.w)
    if ic is None or iw is None or al[ic][0] != "A2" or al[iw][0] != "A1":
        return "colour or weak enlarged", None
    ch = S.chirals()
    p = np.array([x[1] for x in ch])
    a, b = np.round(p @ M.c.T).astype(int), np.round(p @ M.w[0]).astype(int)
    nq = int(((a == (1, 0)).all(1) & (b == 1)).sum() - ((a == (0, 1)).all(1) & (b == 1)).sum())
    if abs(nq) != 3:
        return "net Q not three", None
    assert anomaly(g, al, p) < 1e-5
    c = M.c if nq > 0 else M.c[::-1]
    sols = []
    if net(numbers(p, c, M.w, M.Y)) == FAM:
        sols.append(("parent", M.Y, 0))
    B = rotated(basis(al, L))
    sol, cut = solve(species(p, c, M.w, B), len(B), p.sum(0) @ B.T, cap=cap)
    for y, F in sol:
        Y = y @ B
        if not any(np.abs(Y - z).max() < 1e-6 for _, z, _ in sols):
            sols.append(("new", Y, len(F)))
    o = {"algebra": "+".join(x for x, _ in al), "chirals": len(p), "sign": 1 if nq > 0 else -1, "anomalous": bool(np.abs(p.sum(0)).max() > 1e-6), "cut": bool(cut), "Y": []}
    if not sols:
        return "no complete families", o
    for tag, Y, f in sols:
        r = {"from": tag, "Y": Y.tolist(), "free": f, **content(p, c, M.w, Y)}
        if not f:
            m = SModel(S, ic, iw, Y)
            z = masses(m)
            r["ranks"] = {x: z[x][:2] for x in ("up", "down", "lepton")}
        o["Y"].append(r)
    return "three families", o


if __name__ == "__main__":
    lab, n, path = sys.argv[1], int(sys.argv[2]), sys.argv[3]
    cap = int(sys.argv[4]) if len(sys.argv) > 4 else 1000
    d, t0, c, rows = BASE[lab], time.time(), Counter(), []
    M = SModel(Shifted(L, d["V"]), d["c"], d["w"], d["Y"])
    K = np.vstack([M.c, M.w])
    v = Shifted(L, d["V"]).v
    if n == 2:
        X = np.array([l for l, _ in shifts(L, d["V"], 2, K)])
        todo = [(i, k) for i in range(len(X)) for k in range(2)]
    else:
        X, _ = classes(d["V"], K)
        hv = heavy(M)
        todo = []
        for k in range(3):
            q = (M.P - M.K[:, None] * v) @ X.T / 3 - M.K[:, None] * k / 3
            ok = np.abs(q - np.round(q)) < 1e-5
            r = np.ones(len(X), bool)
            for kind in ("up",) if lab == "S1" else ("up", "lepton"):
                s = np.zeros(len(X), bool)
                for t in hv[kind]:
                    s |= ok[t[0]] & ok[t[1]] & ok[t[2]]
                r &= s
            todo += [(int(i), k) for i in np.flatnonzero(r)]
        todo.sort()
    print(lab, "order", n, "classes", len(X), "strings to do", len(todo), flush=True)
    for m, (i, k) in enumerate(todo):
        try:
            why, o = one(d, M, X[i] / n, n, k, cap)
        except ValueError:                                              # shift in L: the parent itself
            continue
        c["strings"] += 1
        c[why] += 1
        if o:
            c["cut searches"] += o["cut"]
        if why == "three families":
            for y in o["Y"]:
                if not y["free"]:
                    c["with first-order up"] += y["ranks"]["up"][0] > 0
                    c["with up rank one"] += y["ranks"]["up"][0] == 1
            rows.append({"l": np.round(X[i], 6).tolist(), "n": n, "k": k, **o})
        if m % 200 == 199 or m == len(todo) - 1:
            print(m + 1, len(todo), dict(c), round(time.time() - t0), "s", flush=True)
            json.dump({"count": dict(c), "rows": rows}, open(path, "w"))

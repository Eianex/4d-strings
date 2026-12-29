# ruff: noqa: E501, E741
r"""The best string with k_Y < 5/3: V = (29, 1, 289, 338, 17) on N(A5^4 D4) minus A2, k_Y = 7/5, hidden SU(5) x SU(4) kept whole  (task low-ky, step 4)

For every matter parity: fields that D = 0 lets on, U(1)s left, pairs without a mass, orders of all masses, forces with those masses, orders of uude and QQQL, index of the hidden matter; and one integer programme per parity:
a set of fields with D = 0, no lonely term in the cubic F = 0, the Yukawa terms of the top, charm, bottom and one lepton on, and the three heavy Higgs pairs massive (NEED).
Run: python low_ky_m39.py PAR.json OUT.json
"""
import itertools
import json
import sys
from collections import Counter

import numpy as np
from low_ky_orders import SCALES, Light, miss
from low_ky_pass import left
from m33_orders import Terms
from scipy.optimize import Bounds, LinearConstraint, linear_sum_assignment, milp
from scipy.sparse import coo_matrix
from sixth_lattices_final import confining
from sixth_lattices_tests import model
from sixth_susy_flat import mirrors
from sixth_susy_parity import Even, parities

V, KEEP = [29, 1, 289, 338, 17], ["A4:3", "D3:4"]
KYS = [round(1 + .05 * i, 2) for i in range(15)]                        # 1.0 to 1.7


def table(T, A, B):
    return np.array([[T.least((a, b)) or 4 for b in B] for a in A]).reshape(len(A), len(B))


def orders(M, odd, on, v):
    T, out = Terms(Light(M), on, 3), {}
    for nm, y, I, J in mirrors(M):
        n = []
        for q in (True, False):
            A, B = I[odd[I] == q], J[odd[J] == q]
            if len(A) and len(B):
                L = np.where([[v.ok(M.P[a] + M.P[b]) for b in B] for a in A], table(T, A, B), 99)
                m = sorted(L[linear_sum_assignment(L)].tolist())
                n += m[:-1] if nm == "(1,2)" and y == 3 and not q else m
        out[f"{nm} {y:g}"] = (nm, y, sorted(n)[::2] if nm == "(1,2)" and y == 0 else sorted(n))
    return out


def programme(M, E, need, sign=1, floor=.05, xmax=6., deg=3, limit=60):
    """Fewest (sign 1) or most (-1) fields with D = 0 (Cartan part), no lonely cubic F term, and at least one monomial of every list in need on.  deg > 3: the terms of W up to that degree count (a term may be cancelled by one of higher degree)."""
    n, P, A = len(E), M.P, M.P.sum(0)
    at = {f: i for i, f in enumerate(E)}
    w = np.linalg.svd(np.vstack([P[E], A]), full_matrices=False)
    B = w[2][w[1] > 1e-6]
    q, b = P[E] @ B.T, -B @ A / 12
    rows, lo, hi, nv, y = [], [], [], 2 * n, {}

    def add(d, a, c):
        rows.append(d)
        lo.append(a)
        hi.append(c)

    def mono(m):
        nonlocal nv
        m = tuple(sorted(m))
        if m not in y:
            y[m] = nv
            nv += 1
            for f in set(m):
                add({y[m]: 1, at[f]: -1}, -np.inf, 0)
            add({y[m]: -1, **{at[f]: 1 for f in set(m)}}, -np.inf, len(set(m)) - 1)
        return y[m]
    for j in range(len(b)):
        add({n + i: q[i, j] for i in range(n)}, b[j], b[j])
    for i in range(n):
        add({n + i: 1, i: -xmax}, -np.inf, 0)
        add({n + i: 1, i: -floor}, 0, np.inf)
    N = [int(i) for i in M.at["N"]]
    F = {}
    for m in [m for ms in Terms(Light(M), N, deg).coupled((), lo=3).values() for m in ms if sum(i not in at for i in m) < 2]:
        for k in set(m):
            r = list(m)
            r.remove(k)
            if set(r) <= set(E):
                F.setdefault(k, set()).add(tuple(sorted(r)))
    for ms in F.values():
        for m in ms:
            d = {mono(x): 1 for x in ms if x != m}
            d[mono(m)] = -1
            add(d, 0, np.inf)
    for ms in need.values():
        ms = [m for m in ms if set(m) <= set(E)]
        if not ms:
            return "no term", None
        add({mono(m): 1 for m in ms}, 1, np.inf)
    r = [(a, k, v) for a, d in enumerate(rows) for k, v in d.items()]
    K = coo_matrix(([t[2] for t in r], ([t[0] for t in r], [t[1] for t in r])), shape=(len(rows), nv)).tocsr()
    ub, integ = np.ones(nv), np.ones(nv)
    ub[n:2 * n], integ[n:2 * n] = xmax, 0
    z = milp(np.r_[np.full(n, float(sign)), np.full(n, 1e-3), np.zeros(nv - 2 * n)], constraints=LinearConstraint(K, lo, hi), integrality=integ, bounds=Bounds(np.zeros(nv), ub), options={"time_limit": limit})
    return z.status, None if z.x is None else {E[i]: round(float(z.x[n + i]), 2) for i in range(n) if z.x[i] > .5}


def sized(M, odd, x, v):
    """Masses of the pairs, as powers of .56, with the size .56 sqrt(X/6) of every value (coefficients 1; no term up to 3 values: 4 mean values)."""
    T, out = Terms(Light(M), sorted(x), 3), {}
    lg = {f: 1 + np.log(max(a, 1e-3) / 6) / 2 / np.log(.56) for f, a in x.items()}
    none = 4 * np.mean(list(lg.values()))

    def n1(a, b):
        t = [sum(lg[f] for f in q) for z in T.coupled((a, b), top=3).values() for q in z]
        return min(t) if t else none
    for nm, y, I, J in mirrors(M):
        n = []
        for q in (True, False):
            A, B = I[odd[I] == q], J[odd[J] == q]
            if len(A) and len(B):
                L = np.array([[n1(a, b) if v.ok(M.P[a] + M.P[b]) else 99 for b in B] for a in A])
                m = sorted(L[linear_sum_assignment(L)].tolist())
                n += m[:-1] if nm == "(1,2)" and y == 3 and not q else m
        out[f"{nm} {y:g}"] = (nm, y, sorted(n)[::2] if nm == "(1,2)" and y == 0 else sorted(n))
    return out


def study(M, X, m):
    odd = (X @ np.array(m["z"]) % 2).astype(bool)
    a, v = M.at, Even(M, odd, KEEP)
    if not len(v.p) or not v.solvable():
        return None
    v.prepare()
    on = [int(f) for k in v.i for f in v.kinds[k]]
    p = lambda k, q=True: a[k][odd[a[k]] == q]                         # noqa: E731
    T = Terms(Light(M), on, 3)
    O = orders(M, odd, on, v)
    r = {"z": m["z"], "even neutral fields on": len(on), "U(1) left, on known matter": left(v), "never massive": [x[:3] for x in v.pairs() if x[3]], "orders": {k: {str(j): n.count(j) for j in sorted(set(n))} for k, (_, _, n) in O.items() if n}}
    r["miss"] = {f"s = {s}, factor {f:g}": {f"{ms:.0e}": miss(7 / 5, O, s, ms, f) for ms in SCALES} for s in (.56, .32) for f in (10., 3., 1.)}
    r["hidden"] = confining(v, KEEP)
    Hu, Hd = p("Hu-", False), p("L+", False)
    r["mu orders"] = [[T.least((x, y)) for y in Hd] for x in Hu]
    for n, (A, B, H) in {"up": ("Q+", "u", Hu), "down": ("Q-", "d", Hd), "lepton": ("L-", "e", Hd)}.items():
        r[n] = {int(h): [[T.least((x, y, h), lo=0) for y in p(B)] for x in p(A)] for h in H}
    for nm, K in {"uude": ("u", "u", "d", "e"), "QQQL": ("Q+", "Q+", "Q+", "L-"), "LLHuHu": ("L-", "L-", "Hu-", "Hu-")}.items():
        r[nm] = {str(k): c for k, c in Counter(T.least(f, singlet=True) for f in itertools.product(*[p(k) if k != "Hu-" else Hu for k in K])).items()}
    # the heavy Higgs pairs are those with a mass term of order 1 or 2; the light H_u is the field with the weakest one
    weak = [min([x or 9 for x in z]) for z in r["mu orders"]]
    h0 = int(np.argmax(weak))
    r["light H_u"] = int(Hu[h0])
    mon = lambda A, B, H, t: [q for x in A for y in B for h in H for z in T.coupled((x, y, h), lo=0, top=t).values() for q in z]   # noqa: E731
    Q, u = p("Q+"), p("u")
    s = {q: [m2 for m2 in mon([q], u, [Hu[h0]], 1)] for q in Q}
    one = [m2 for q in Q[:2] for m2 in s[q]]
    need = {"up A": s[Q[2]], "up B": one}
    for i, h in enumerate(Hu):
        if i != h0:
            need[f"mu {h}"] = [q for y in Hd for z in T.coupled((h, y), top=2).values() for q in z]
    light = [h for h in Hd if min([T.least((x, h)) or 9 for x in Hu]) > 1]
    need["down"] = mon([p("Q-")[2]], p("d"), light, 1)
    need["lepton"] = [q for q in mon(p("L-"), p("e"), light, 1) if q]
    r["needed terms"] = {k: x for k, x in need.items()}
    for nm, sign, floor in (("fewest", 1, .05), ("most", -1, .05), ("most, X > 0.5,", -1, .5), ("most, X > 1,", -1, 1.), ("most, X > 1.5,", -1, 1.5), ("most, X > 2,", -1, 2.)):
        st, x = programme(M, on, need, sign, floor)
        r[f"set, {nm} fields"] = z = {"status": st, "X": x}
        if x:
            G, vv = sorted(x), Even(M, odd, KEEP)
            vv.p, vv.i = M.P[G], slice(None)
            O2 = orders(M, odd, G, v)
            z["U(1) left, on known matter"] = left(vv)
            z["orders"] = {k: {str(j): n.count(j) for j in sorted(set(n))} for k, (_, _, n) in O2.items() if n}
            z["miss"] = {f"factor {f:g}": {f"{ms:.0e}": miss(7 / 5, O2, .56, ms, f) for ms in SCALES} for f in (10., 3.)}
            O3 = sized(M, odd, x, v)
            z["exponents with real sizes"] = {k: [round(t, 1) for t in n] for k, (_, _, n) in O3.items() if n}
            z["miss with real sizes"] = {f"factor {f:g}": {f"{ms:.0e}": miss(7 / 5, O3, .56, ms, f) for ms in SCALES} for f in (10., 3., 1.)}
            if floor == 1.:
                z["[least miss, k_Y] with real sizes, factor 1, 3, 10"] = {f"{ms:.0e}": [min((miss(k, O3, .56, ms, f)[0], k) for k in KYS) for f in (1., 3., 10.)] for ms in (3e3, 1e7, 1e10)}
    return r


if __name__ == "__main__":
    o = next(o for o in json.load(open(sys.argv[1])) if o["V"] == V and abs(o["kY"] - 1.4) < 1e-4)
    M = model("a5", o | {"y": np.array(o["y"]), "V": tuple(V)})
    _, X, _ = parities(M)
    out = {"V": V, "c": o["c"], "w": o["w"], "k_Y": "7/5", "y": o["y"], "hidden": o["hidden"], "kept": KEEP, "parities": []}
    for m in o["models"]:
        r = study(M, X, m) if m["D = 0"] else None
        if r:
            out["parities"].append(r)
            if len(out["parities"]) == 2:
                break                                                  # the 16 parities give these results only (run without this line)
            print({k: x for k, x in r.items() if k not in ("z", "needed terms")}, flush=True)
            json.dump(out, open(sys.argv[2], "w"), separators=(",", ":"))

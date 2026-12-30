# ruff: noqa: E501, E741
r"""CORE-81: can twisted fields open an inner direction of M56, or of M60, with colour, weak force and hypercharge whole?  (report core-close.md, R12360 to R12379)

A massless field is (left current of charge p) x (right part of charge x).  All fields with one x make a class; the turn moves no class of the right lattice E6 (index 1, R8500), so
R(x) is a free fermion and the test of R8501 is exact for every class, twisted ones included: the class opens a direction <=> the left commuting directions and the right plane have a rational null vector.
right   : right plane of every class of M56: roots reached by one picture change, their diagram, Gram matrix of the plane; the supercurrent can be written with signs only
classes : M56, the 17 classes: fields, c = commuting directions (exact rank), with our forces whole or not; closed sets
parity  : the same with the even fields of the 192 good parities; D = 0 and F to four fields with each opposite pair of sector 3 on
vacuum  : least set of values with the pair 289, 297 on and uncoupled, D = 0 with the Fayet-Iliopoulos term, F to four and to six fields, only our forces on matter; the pair at the stored points
brake   : terms of W with the whole pair to eight fields, and of F to seven or six, with the 17 values of `vacuum` or the 27 stored ones: which coefficients are exactly zero (pieces of core_ratio56)
m60     : M60: the same classes; which closed sets are already on at its stored points A and B, and whether their size is free to four fields
Run: PYTHONPATH=../../../src:. CORE_DATA=<folder with the stored data> CORE_TMP=<scratch> python core_close.py right | classes | parity | vacuum | brake | m60
"""
import collections
import itertools
import json
import os
import random
import sys
from pathlib import Path

import numpy as np

PAIRS = ((289, 297), (293, 306), (294, 301), (295, 302))


def data(name):
    p = Path(__file__).resolve().parents[1] / "data" / name
    return json.loads((p if p.exists() else Path(os.environ["CORE_DATA"]) / name).read_text())


def closed(s):
    """is there a combination of these charges with positive weights and sum zero?"""
    from scipy.optimize import linprog
    return len(s) > 0 and linprog(np.zeros(len(s)), A_eq=np.vstack([s.T, np.ones(len(s))]), b_eq=np.r_[np.zeros(s.shape[1]), 1], bounds=(0, None), method="highs").status == 0


def classes_of(M):
    c = collections.defaultdict(list)
    for i in range(len(M.P)):
        c[tuple(np.round(72 * np.r_[M.k[i], M.h[i]]).astype(int))].append(i)
    return sorted(c.values(), key=lambda v: (M.K[v[0]], v[0]))


def diagram(M, v):
    """kind of the right plane of a class: (name, level n); the plane is A2 with lengths squared multiplied by n"""
    import networkx as nx
    from sixth_shifts_right import PLANE, R
    x = np.r_[M.k[v[0]], M.h[v[0]]]
    D = np.array([x + u for u in (np.r_[R[i], -np.eye(3)[a]] for a, p in enumerate(PLANE) for i in p) if abs(x @ u + 1) < 1e-5])
    g = nx.from_numpy_array((np.round(D @ D.T) == -1).astype(int))
    deg = sorted(sorted(d for _, d in g.subgraph(s).degree) for s in nx.connected_components(g))
    return {"[[2, 2, 2], [2, 2, 2]]": ("two triangles", 2), "[[2, 2, 2, 2, 2, 2]]": ("hexagon", 2), "[[1, 1, 1, 1, 4]]": ("star", 1)}[str(deg)]


def right():
    import sympy as sp
    from asym_planes_scan import basis
    from sixth_shifts_right import PLANE, R
    e = np.eye(6)
    for name, B in (("triangle, A2", e[:2, :3] - e[1:3, :3]), ("star, D4", np.array([(1, -1, 0, 0), (0, 1, -1, 0), (0, 0, 1, -1), (0, 0, 1, 1)], float)), ("hexagon, A5", e[:5] - e[1:])):
        W = np.eye(B.shape[1])
        for s in B:
            W = W @ (np.eye(len(W)) - np.outer(s, s))
        A = sp.Matrix(np.round(np.linalg.pinv(B.T) @ W @ B.T).astype(int).tolist())
        n = (A * A - A + sp.eye(A.rows)).nullspace() if len(B) > 2 else (A * A + A + sp.eye(A.rows)).nullspace()
        K = sp.Matrix.hstack(*n).T
        G = K * sp.Matrix(np.round(B @ B.T).astype(int).tolist()) * K.T
        print(name, ": plane of the cyclic element, Gram", G.tolist(), "determinant", G.det(), "= 3 n^2 up to squares, n =", next(q for q in (1, 2) if solves(G, q)))
    b = basis(R)
    G = np.round(b @ b.T).astype(int)
    low, z = np.tril(G, -1) + np.diag(np.diag(G) // 2), [[np.round(R[i] @ np.linalg.pinv(b)).astype(int) for i in p] for p in PLANE]
    at, rows = {(a, i): k for k, (a, i) in enumerate((a, i) for a in range(3) for i in range(len(z[a])))}, []
    for a, c in itertools.combinations(range(3), 2):
        for sg in (1, -1):
            t = collections.defaultdict(list)
            for (i, x), (j, y) in itertools.product(enumerate(z[a]), enumerate(z[c])):
                if x @ G @ (sg * y) == -1:
                    t[tuple(x + sg * y)].append((i, j, int(x @ low @ y % 2)))
            for m in t.values():
                assert len(m) == 2
                r = np.zeros(len(at) + 1, int)
                for i, j, s in m:
                    r[[at[a, i], at[c, j]]] += 1
                    r[-1] += s
                r[-1] += 1
                rows.append(r % 2)
    rk = [rank2(np.array(rows)[:, :k]) for k in (len(at), len(at) + 1)]
    print("the three supercurrent pieces commute with signs only as coefficients:", rk[0] == rk[1], f"({len(rows)} conditions, rank {rk[0]})")


def solves(G, n):
    """is the form G equivalent over the rationals to n A2?  both have determinant 3 up to squares: enough that G takes the value 2 n"""
    return any(int(G[0, 0]) * x * x + 2 * int(G[0, 1]) * x * y + int(G[1, 1]) * y * y == 2 * n * d * d for x in range(-9, 10) for y in range(-9, 10) for d in range(1, 6) if (x, y) != (0, 0))


def rank2(A):
    A, r = A.copy() % 2, 0
    for c in range(A.shape[1]):
        k = np.flatnonzero(A[r:, c])
        if len(k):
            A[[r, r + k[0]]] = A[[r + k[0], r]]
            A[np.flatnonzero(A[:, c] * (np.arange(len(A)) != r))] ^= A[r]
            r += 1
            if r == len(A):
                break
    return r


def show(P, g0, ours, v, extra=""):
    from core_sizes import flat
    from core_two import affine, triples
    n = [i for i in v if np.abs(ours @ P[i]).max() < 1e-5]
    g1 = g0[np.abs(g0 @ ours.T).max(1) < 1e-5]
    s, t = P[v], P[n]
    z = closed(t)
    print(f"  {extra} {len(v)} fields, closed sets {'yes' if closed(s) else 'no'}, c = {flat(g0, s)} | our forces whole: {len(n)} fields, closed sets {'yes' if z else 'no'}, c = {flat(g1, t)}", f"commuting triples {triples(t)}, marks {affine(t, 2000, random.Random(1))}" if z else "", flush=True)
    return n


def classes():
    from core_hidden56 import m56
    M = m56()
    ours = np.vstack([M.c, M.w, M.Y])
    for v in classes_of(M):
        n = show(M.P, M.g, ours, v, f"sector {M.K[v[0]]}, h {np.round(M.h[v[0]], 2).tolist()}, right plane {diagram(M, v)}:")
        q = [t for k in (2, 3) for t in itertools.combinations(n, k) if np.abs(M.P[list(t)].sum(0)).max() < 1e-5]
        if q:
            print("       sets with sum zero:", q)
    P = M.P[list(PAIRS[0])]
    print("pair", PAIRS[0], "charge squared", round(float(P[0] @ P[0]), 4), "; rank of the forces left", 22 - np.linalg.matrix_rank(P, 1e-6), "= 26 - 5: full in D = 5, too many for D = 6")


def parity():
    """about a minute"""
    from core_charm56 import Case
    C = Case()
    M, par = C.M, C.good()[1]
    ours = np.vstack([M.c, M.w, M.Y])
    E = C.classes(par)
    print("good parities", len(par), "in", len(E), "sets of even fields")
    for v in classes_of(M):
        n = [i for i in v if np.abs(ours @ M.P[i]).max() < 1e-5]
        if closed(M.P[n]):
            print("  sector", M.K[v[0]], len(n), "fields with our forces whole; closed set of even fields in", sum(closed(M.P[[i for i in n if not o[i]]]) for o, _ in par), "of", len(par), "| odd in all of them:", [i for i in n if all(o[i] for o, _ in par)])
    for t in PAIRS:
        r = collections.Counter()
        for q in E.values():
            o = q[0][0]
            r["odd" if o[list(t)].any() else {0: "possible", 2: "impossible, proved"}.get(C.few(o, on=t).solve(limit=10)[0], "?")] += len(q)
        print("  pair", t, "D = 0 and no lone F term to four fields:", dict(r), flush=True)


def vacuum():
    from core_charm56 import Case
    from few_values import conflicts
    C, q, t = Case(), data("core_m56.json"), PAIRS[0]
    M, par = C.M, {tuple(z): o for o, z in C.parities()}
    o = par[tuple(q["sizes chosen at 1e9 GeV, F to 4 fields"]["z"])]
    free = [int(i) for i in C.free if not o[i]]
    W = C.few(o, on=t, clash=True)
    for ms in W.F.values():
        for m in ms:
            if set(m) & set(t):
                W.add({W.mono(m): 1}, -np.inf, 0)
    best, cuts = None, 0
    while cuts < 25:                                                       # cuts: a lone term, or a term with the pair, among F to six fields is asked to be off
        r = W.least(limit=5, steps=20)
        if not r["X"]:
            break
        on = sorted(r["X"])
        T = C.terms(o, on, 5)
        F = {f: m for f in free if (m := [m for l in T.coupled((f,)).values() for m in l])}
        bad = {W.mono(m) for ms in F.values() for m in ms if len(ms) == 1 or set(m) & set(t)}
        if best is None or not bad:
            P, X = M.P[on], np.array([r["X"][i] for i in on])
            print("least set, F to four fields:" if best is None else f"after {cuts} cuts, F to six fields:", on, len(on), "values | proved least of its programme", r["proved"])
            print("   sizes X", dict(zip(on, X.round(2).tolist(), strict=True)), "| D residue", f"{np.abs(P.T @ X + M.P.sum(0) / 12).max():.0e}", "| two components joined by a root:", conflicts(M, on), "| U(1) left on matter:", len(W.directions(on)))
            print("   F equations with terms, to six fields:", F, "| with the pair:", {f: x for f, ms in F.items() if (x := [m for m in ms if set(m) & set(t)])})
            best = on
        if not bad:
            break
        for v in bad:
            W.add({v: 1}, -np.inf, 0)
        cuts += 1
    print("rounds of cuts", cuts, "| found to six fields:", bool(r["X"]) and not bad)
    from sixth_susy_parity import pairs
    print("   extra pairs that these values leave without mass were NOT asked for; the parity allows all masses:", not sum(x[3] for x in pairs(W_all(M, o), o)))
    for n, e in q.items():
        if isinstance(e, dict) and "X" in e and tuple(e["z"]) in par and "110" not in n:
            o2, s = par[tuple(e["z"])], sorted(map(int, e["X"]))
            T = C.terms(o2, sorted({*s, *t}), 4)
            print("   stored point:", n, len(s), "values; on already", [i for i in t if i in s], "; even", not o2[list(t)].any(), "; F terms to four fields with the pair:", {int(f): m for f in C.free if not o2[f] and (m := [m for l in T.coupled((int(f),)).values() for m in l if set(m) & set(t)])})


def brake():
    import time

    from core_ratio56 import setup
    C, tree, *_ = setup()
    q, t, r, memo = data("core_m56.json")["sizes chosen at 1e9 GeV, F to 4 fields"], list(PAIRS[0]), np.random.default_rng(0), {}
    o = {tuple(z): o for o, z in C.parities()}[tuple(q["z"])]

    def zero(f):
        """exact zero if in some order of the fields every piece cancels; False means only: not found zero in the orders tried"""
        if f not in memo:
            memo[f] = len(f) > 3 and any(not tree.pieces([f[i] for i in r.permutation(len(f))]) for _ in range(4 if len(f) < 8 else 2))
        return memo[f]
    for on in ([27, 46, 74, 103, 106, 112, 121, 129, 164, 194, 257, 263, 266, 267, 289, 297, 309], sorted({*map(int, q["X"]), *t})):
        T, start = C.terms(o, on, 6), time.time()
        W = {n + 2: m for n, m in T.coupled(t, top=6).items()}
        print(len(on), "values: terms of W with both fields of the pair, by number of fields:", {n: len(m) for n, m in W.items()}, flush=True)
        for n, m in W.items():
            for x in m:
                if time.time() - start < 25:
                    print("     ", n, tuple(sorted((*t, *x))), "exactly zero" if zero(tuple(sorted((*t, *x)))) else "not found zero", flush=True)
        c = collections.Counter()
        first = {}
        for f in [int(i) for i in C.free if not o[i] and i not in on]:
            for n, m in T.coupled((f,), top=6 if len(on) < 20 else 5).items():
                for x in m:
                    if set(x) & set(t):
                        y = zero(tuple(sorted((f, *x))))
                        c[n + 1, "exactly zero" if y else "not found zero"] += 1
                        if not y:
                            first.setdefault(n + 1, []).append((f, x))
        print("   F of the fields that are off, terms with 289 or 297 to", "seven" if len(on) < 20 else "six", "fields:", dict(sorted(c.items())), "; not found zero:", first, flush=True)


def W_all(M, o):
    from sixth_susy_parity import Even
    v = Even(M, o, [])
    assert v.solvable()
    return v.prepare()


def m60():
    import pickle

    import core_third as T
    d = T.stored()["A7^2 D5^2-A7"]
    d = {"A7^2 D5^2-A7": {**d, "list": [r for r in d["list"] if r["v"] == [8, 6, 9, 24]]}}
    T.stored = lambda: d
    T.build()
    s = pickle.load(open(T.TMP / "strings.pkl", "rb"))[0]
    P, cl, r = s["P"], s["cl"], s["reads"][0]
    ours = np.vstack([r["c"], r["w"], r["Y"]])
    for k in (-1, 0, 1, 2):
        show(P, s["roots"], ours, np.flatnonzero(cl == k).tolist(), "each of the three planes, right plane (triangle, 1):" if k < 0 else f"each point of class {k}, right plane (triangle, 1):")
    N = T.Neutral(0, 0)
    tri = [t for t in itertools.combinations(range(len(N.w)), 3) if len({N.cl[i] for i in t}) == 1 and np.abs(N.P[list(t)].sum(0)).max() < 1e-5]
    print("closed trios with our forces whole:", collections.Counter(("plane" if N.cl[t[0]] < 0 else f"points {N.cl[t[0]]}", tuple(sorted(T.NAMES[N.w[i][0]] for i in t))) for t in tri))
    inv, D = {v: k for k, v in T.NAMES.items()}, data("core_third.json")
    for name in ("flatq_6", "flatp_0"):
        val = {(N.find(inv[a] if a in inv else int(a), int(b)), int(c)): complex(v) if not isinstance(v, list) else complex(*v) for a, b, c, v in D[name]["values [multiplet, component, copy, value]"]}
        free, on = [], []
        for t, c in itertools.product(tri, range(3)):
            Z = {(i, c) for i in t}
            S = Z | set(val)
            F = [(m[:a] + m[a + 1:], m[a]) for m in N.mono for a in range(len(m)) if set(m[:a] + m[a + 1:]) <= S and set(m[:a] + m[a + 1:]) & Z]
            O = [(i, j) for i in t for j, q in val if q == c and j != i and N.w[i][0] == N.w[j][0] and abs(((N.P[i] - N.P[j])**2).sum() - 2) < 1e-6]
            if Z <= set(val):
                on.append((sorted(map(N.label, Z)), len(F), len(O)))
            if not F and not O:
                free.append((sorted(map(N.label, Z)), "values", [round(abs(val[f]), 3) if f in val else 0 for f in sorted(Z)], "class", int(N.cl[t[0]])))
        print(name, len(val), "values; closed trios wholly on [trio, F terms with it to four fields, off-diagonal D terms]:", on, "\n     trios whose size is free (no such term), on or off:", free, flush=True)


if __name__ == "__main__":
    globals()[sys.argv[1]]()

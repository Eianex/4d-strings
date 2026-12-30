# ruff: noqa: E501, E741
r"""core-open: independent review of R8501.  When does a zero-charge set of twisted fields open a direction?  (report core-open.md, R12600 to R12619)

small : the two examples where both descriptions are known: half turn on SU(2) = reflection of a circle; third of a turn on SU(3) = rotation of a plane; the towers
right : right plane of the pair of M56 (five roots, D4): its lattice, and the null vectors with one left direction; the same with level 2 (no solution)
m56   : M56 with the pair 289, 297: every field on one lattice, the order two that the pair leaves, what is in the bulk and what at the ends, couplings, towers, the stored 28 values
Run: PYTHONPATH=../../../src:. CORE_DATA=<folder with the stored data> python core_open.py small | right | m56
"""
import itertools
import json
import os
import sys
from collections import Counter
from pathlib import Path

import numpy as np

PAIR, TOP = (289, 297), 24


def mul(a, b):
    return np.convolve(a, b)[:TOP + 1]


def inv(a):
    """1 / a for a power series with a[0] = 1"""
    r = np.zeros(TOP + 1, a.dtype)
    r[0] = 1
    for n in range(1, TOP + 1):
        r[n] = -(a[1:n + 1] * r[:n][::-1]).sum()
    return r


def prod(f):
    r = np.zeros(TOP + 1, complex)
    r[0] = 1
    for n in range(1, TOP + 1):
        r = mul(r, f(n))
    return r


def series(*t):
    r = np.zeros(TOP + 1, complex)
    for n, c in t:
        if n <= TOP:
            r[int(n)] += c
    return r


def small():
    w, osc = np.exp(2j * np.pi / 3), inv(prod(lambda n: series((0, 1), (n, -1))))
    R = range(-8, 9)
    a = mul(series(*[(n * n, (-1)**n) for n in R]), osc)
    b = inv(prod(lambda n: series((0, 1), (n, 1))))
    print("SU(2): half turn around the third axis = reflection of the coordinate, all levels to", TOP, ":", np.allclose(a, b))
    a = mul(series(*[(x * x - x * y + y * y, w**(x + y)) for x in R for y in R]), mul(osc, osc))
    b = inv(prod(lambda n: series((0, 1), (n, 1), (2 * n, 1))))
    print("SU(3): third of a turn = rotation of a plane, all levels to", TOP, ":", np.allclose(a, b))
    half = inv(prod(lambda n: series((0, 1), (n, -1))))                       # powers of q^(1/2) below: a direction reflected has modes 1/2, 3/2, ...
    a = mul(series(*[(((4 * n + 1)**2 - 1) // 8, 1) for n in range(-12, 13)]), series(*[(2 * n, half[n]) for n in range(TOP // 2 + 1)]))
    b = inv(prod(lambda n: series((0, 1), (n, -(n % 2)))))
    print("SU(2): states of charge 1/4 + n (first energies 1/16, 9/16) = states at the ends of the segment:", np.allclose(a, b))
    print("circle, first steps of the tower m_k = k m_1; m_1 at growth 1, 2, 4, 8 (first is 1):", [1 / s for s in (1, 2, 4, 8)], "; with the reflection one state k + (-k) for each k")
    c = Counter(x * x - x * y + y * y for x in R for y in R if x or y)
    print("plane, m^2 / m_1^2: number of states, and after the third of a turn:", {k: (c[k], c[k] // 3) for k in sorted(c)[:7]})


def right():
    import sympy as sp
    B = np.array([(1, -1, 0, 0), (0, 1, -1, 0), (0, 0, 1, -1), (0, 0, 1, 1)])
    G, W = sp.Matrix(B @ B.T), sp.eye(4)
    for i in range(4):
        s = sp.eye(4)
        s[:, i] -= G[:, i]                                                 # rows are roots: alpha_j -> alpha_j - G_ji alpha_i
        W = W * s
    x = sp.symbols("x")
    print("turn that the five roots make on D4, characteristic polynomial", sp.factor(W.charpoly(x).as_expr()))
    K = sp.Matrix.hstack(*(W.T**2 - W.T + sp.eye(4)).nullspace()).T
    K = K * sp.ilcm(*[e.q for e in K])
    pts = [(c, sum(c[i] * c[j] * int(G[i, j]) for i in range(4) for j in range(4))) for c in itertools.product(range(-3, 4), repeat=4) if sp.Matrix([c]).T.T.rank() and np.linalg.matrix_rank(np.vstack([np.array(K, float), c])) == 2]
    print("lengths squared of the points of its plane that are in the lattice:", dict(sorted(Counter(n for _, n in pts).items())[:6]))
    N = sorted({a * a - a * b + b * b for a in range(-40, 41) for b in range(-40, 41)} - {0})
    for n in (1, 2):
        print("one left direction, right level", n, ": 2 a^2 = 2 n (b^2 - b c + c^2) solved by a =", [a for a in range(1, 30) if a * a % n == 0 and a * a // n in N][:8])
    print("two left directions of a trio, right level 2: solved:", [n for n in N if 2 * n in N][:5])


def stored(name):
    p = Path(__file__).resolve().parents[1] / "data" / name
    return json.loads((p if p.exists() else Path(os.environ["CORE_DATA"]) / name).read_text())


def m56():
    from core_hidden56 import m56 as build
    from scipy.optimize import linprog
    from sixth_shifts_right import FINE, ints
    M = build()
    P, X, g = M.P, np.c_[M.k, M.h], M.g
    whole = lambda a: float(np.abs(a - np.round(a)).max())                    # noqa: E731
    p, x, q = P[PAIR[0]], X[PAIR[0]], np.round(P @ P[PAIR[0]], 6)
    print("1. one lattice: p.p' - x.x' whole for all pairs of the", len(P), "fields, error", f"{whole(P @ P.T - X @ X.T):.0e}", "; with the 42 charged carriers", f"{whole(g @ P.T):.0e}")
    print("   (p; 0) is a carrier already:", bool((np.abs(g - p).max(1) < 1e-6).any()), "| twice the charge along p is whole:", whole(2 * q) < 1e-6, "| charges along p:", dict(sorted(Counter(q.tolist()).items())))
    cl = [i for i in range(len(P)) if np.allclose(X[i], x)]
    print("   fields with the same right half:", len(cl), "| each with its opposite:", all(any(np.allclose(P[i], -P[j]) for j in cl) for i in cl))
    r = np.round(g @ p, 6)
    odd = np.abs(q % 1) > .1
    print("2. carriers by charge along p:", dict(Counter(r.tolist())), "| fields in the bulk (whole)", int((~odd).sum()), ", at the ends (half)", int(odd.sum()))
    gone = np.flatnonzero(np.abs(np.abs(q) - 1) < 1e-6)
    ok = lambda *t: FINE.ok(ints(M.k[list(t)].sum(0)), ints(M.h[list(t)].sum(0)))   # noqa: E731
    n = 0
    for f in PAIR:
        c = [(i, j) for i, j in itertools.combinations(range(len(P)), 2) if f not in (i, j) and np.abs(P[i] + P[j] + P[f]).max() < 1e-5 and ok(i, j, f)]
        n += len(c)
        print("3. field", f, "gives mass to", len(c), "pairs; fields in them", len({i for t in c for i in t}), "all different; their charges along p", sorted({(float(q[i]), float(q[j])) for i, j in c}))
    e = np.array([v - (v @ p) / 2 * p for v in P])
    print("   fields with charge 1 along p:", len(gone), "= 2 x", n, "+", len(gone) - 2 * n, "eaten by the", int((np.abs(r) == 1).sum()), "lost carriers; sum of their other charges", f"{np.abs(e[gone].sum(0)).max():.0e}")
    root5 = int((r == 0).sum()) + sum(1 for i in cl if q[i] == 0)
    hyp = int((q == 0).sum()) - sum(1 for i in cl if q[i] == 0)
    print("4. five dimensions: rank 21, charged carriers", root5, ", matter multiplets of two hands", hyp, "; every step of the tower:", f"8 x (3 + 21 + {root5} + {hyp}) =", 8 * (24 + root5 + hyp), "states")
    # our matter: highest component under colour and weak force, hypercharge
    dc, dw, y = np.round(P @ M.c.T).astype(int), np.round(P @ M.w.T).astype(int), np.round(P @ M.Y, 4)
    top = [i for i in range(len(P)) if (dw[i] >= 0).all() and tuple(dc[i]) in {(0, 0), (1, 0), (0, 1)}]
    names = {((1, 0), 1, 1): "Q", ((0, 1), 0, -4): "u", ((0, 1), 0, 2): "d", ((0, 0), 1, -3): "L", ((0, 0), 0, 6): "e"}
    assert (M.c @ M.c.T)[0, 1] < 0                                             # simple roots: one component for each multiplet
    for where, m in (("bulk, charge 0", q == 0), ("bulk, charge 1 (heavy)", np.abs(np.abs(q) - 1) < 1e-6), ("ends, +1/2", q == .5), ("ends, -1/2", q == -.5)):
        c = Counter()
        for i in top:
            if m[i]:
                for sg, t in ((1, (tuple(dc[i].tolist()), int(dw[i][0]), int(round(6 * y[i])) if abs(6 * y[i] - round(6 * y[i])) < 1e-3 else None)), (-1, (tuple(dc[i].tolist())[::-1], int(dw[i][0]), int(round(-6 * y[i])) if abs(6 * y[i] - round(6 * y[i])) < 1e-3 else None))):
                    if t in names:
                        c[names[t], "is" if sg > 0 else "mirror"] += 1
        print("5.", where, ": copies - mirrors", {k: f"{c[k, 'is']} - {c[k, 'mirror']}" for k in "QudLe"})
    pick = lambda t: [i for i in range(len(P)) if (tuple(dc[i].tolist()), int(dw[i][0]), round(6 * y[i], 3)) == t]   # noqa: E731
    Q, U = pick(((1, 0), 1, 1)) + pick(((1, 0), -1, 1)), [i for i in range(len(P)) if dw[i][0] == 0 and abs(6 * y[i] + 4) < 1e-3 and tuple(dc[i]) == (-1, 0)]
    c = Counter((float(q[i]), float(q[j]), float(q[k])) for i in Q for j in U for k in range(len(P)) if np.abs(P[i] + P[j] + P[k]).max() < 1e-5 and ok(i, j, k))
    print("   three-field up masses, charges along p of (Q, u, Higgs): number of component terms", dict(c), "| rungs of the turn: Q", sorted({(float(q[i]), int(M.K[i])) for i in Q}), "u", sorted({(float(q[i]), int(M.K[i])) for i in U}))
    o = stored("core_point56.json")["solution of D = F = 0, sizes0"]
    on = sorted(map(int, o["X"]))
    z = np.array([abs(complex(*o["v"][str(i)]))**2 for i in on])
    A = P.sum(0) / 12
    print("6. stored point:", len(on), "values, D residue of the charges", f"{np.abs(P[on].T @ z + A).max():.0e}", "; charge 0, half, 1, 2 along p:", [int(sum(abs(q[i]) == t for i in on)) for t in (0, .5, 1, 2)])
    keep = [i for i in on if abs(q[i]) < 1]
    s = linprog(np.ones(len(keep)), A_eq=e[keep].T, b_eq=-(A - (A @ p) / 2 * p), bounds=(0, None), method="highs")
    print("   D = 0 for the other 21 charges with the", len(keep), "values that stay massless at any size:", s.message.split("(")[0], "| anomalous charge along p", round(float(A @ p), 4))


if __name__ == "__main__":
    globals()[sys.argv[1]]()

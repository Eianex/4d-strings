# ruff: noqa: E501, E731, E741
r"""One stored string of order6 (407.707, three copies at the three points of plane 1, Higgs protected by the half turn of plane 2): which mass terms the copies get, and at which degree  (task copies-masses)

Same exact vacuum choice as order6hyper_pairs.py: every neutral state of class 0 that D = 0 allows is switched on, at its three points.  New here: the point label a in {0, 1, 2} of plane 1.
Rules of a term: gauge weights 0, class 2, twist sector 0, R1 = R2 = 3 mod 9, and sum k1 a = 0 mod 3 over the fields twisted in plane 1.
Run: python copies_masses_string.py [i j a b e] OUT.json
"""

import json
import sys
from collections import Counter
from fractions import Fraction as Fr

import numpy as np
import order6_close as K
import order6_residual as R
import order6_z3z3 as z
import order6hyper_class as solver
from order6_z33_top import spec
from order6_z36_end import prep
from scipy.optimize import Bounds, LinearConstraint, milp

SK = np.array([(0, 0), *z.SEC])
MOD = (4, 3, 3, 9, 9, 3)
KIND = {"Q": (1, 0, 1, 1), "u": (0, 1, 0, -4), "d": (0, 1, 0, 2), "L": (0, 0, 1, -3), "e": (0, 0, 0, 6),
        "Qb": (0, 1, 1, -1), "ub": (1, 0, 0, 4), "db": (1, 0, 0, -2), "Lb": (0, 0, 1, 3), "eb": (0, 0, 0, -6)}


def load(e, tries=8):
    P, _ = spec(*e["id"])
    a, b = e["id"][2:4]
    if e["id"][4]:
        a, b = -a, -b
    w, J, c, S, _, _ = R.model(P, a, b, ["0"] * 16)
    Y = np.array([float(Fr(q)) for q in e["Y"]])
    v = w @ Y
    den = next(q for q in range(1, 2000) if np.abs(v * q - np.rint(v * q)).max() < 1e-7)
    rows, sing, base = prep(w, J, c, S, Y * den, den)
    so, _ = solver.solve(rows, sing, base)
    G, Ks = so["G"], so["Ks"]
    while G.shape[1] < Ks.shape[1]:
        G = np.c_[np.repeat(G, 4, 0), np.tile(np.arange(4), len(G))]
    sv, sk, si = (np.array([s[i] for s in sing]) for i in range(3))
    V = (sk + G @ Ks.T) % 4
    m = J[si, 6]
    t = (w * J[:, 6][:, None]).sum(0) / 6
    full = np.c_[np.rint(2 * w), c, SK[J[:, 0]], J[:, 3:5]].astype(int)      # 12 p, class, k1, k2, R1, R2
    d, y = np.rint(w @ K.T.T / 6).astype(int), np.rint(v).astype(int)
    for g in np.argsort(-((V == 0) * m).sum(1) + ((V == 2) * m).sum(1), kind="stable"):
        on = np.nonzero(V[g] == 0)[0]
        s, fi = K.support(sv[on] / 12, t)
        if fi and np.linalg.matrix_rank(sv[on[s]]) == 12:
            break
    on = on[s]
    return {"w": w, "J": J, "full": full, "d": d, "y": y, "on": si[on], "S": S, "g": g}


def points(x):
    """The point labels of plane 1 of a row (0 stands for the only copy of an unturned one)."""
    return (0, 1, 2) if x[17] else (0,)


def flavons(M):
    """Columns: distinct switched on states with label k1 a."""
    return np.array(sorted({(*f, f[17] * a % 3) for f in map(tuple, M.tolist()) for a in points(f)}), float).T


def least(M, b, cap=20, turned=False):
    """Least number of vevs, and which; `turned` asks for at least one vev that sits at a point of plane 1."""
    k, n = M.shape[1], len(MOD)
    A = np.c_[M, np.r_[12 * K.T.T, np.zeros((n, 3))], np.r_[np.zeros((16, n)), -np.diag(MOD)]]
    cons = [LinearConstraint(A, b, b)]
    if turned:
        cons.append(LinearConstraint(np.r_[(M[17] % 3 != 0) * 1.0, np.zeros(3 + n)][None], 1, np.inf))
    r = milp(np.r_[np.ones(k), np.zeros(3 + n)], constraints=cons, integrality=np.ones(k + 3 + n),
             bounds=Bounds(np.r_[np.zeros(k), np.full(3 + n, -400)], np.r_[np.full(k, 60), np.full(3 + n, 400)]), options={"time_limit": cap})
    return None if r.x is None else (int(round(r.x[:k].sum())), np.nonzero(r.x[:k] > 0.5)[0].tolist())


def expand(m, k):
    """All copies of a kind: (row index, label a of plane 1, copy in the other planes)."""
    out = []
    q = KIND[k]
    for i in np.nonzero((m["d"] == q[:3]).all(1) & (m["y"] == q[3]))[0]:
        pt = points(m["full"][i])
        out += [(int(i), a, c) for a in pt for c in range(int(m["J"][i, 6]) // len(pt))]
    return out


def degree(m, M, memo, *fs, turned=False):
    """Least number of vevs in a term of W with these fields (999: forbidden at every order)."""
    F = m["full"]
    l = tuple(int(x) for x in sum(np.r_[F[i], F[i, 17] * a] for i, a, *_ in fs))
    l = (*l[:16], *(x % q for x, q in zip(l[16:], MOD, strict=True)))
    if (l, turned) not in memo:
        r = least(M, np.r_[np.zeros(16), 2, 0, 0, 3, 3, 0] - np.array(l), turned=turned)
        memo[l, turned] = (999, []) if r is None else r
    return memo[l, turned][0]


def matching(D):
    """Least total degree of k entries in different rows and columns, k = 1, 2, ... (shortest augmenting paths by brute assignment)."""
    from scipy.optimize import linear_sum_assignment
    n, c = D.shape
    out = []
    for k in range(1, min(n, c) + 1):
        A = np.full((n + c - k, n + c - k), 1e5)                      # n - k rows and c - k columns are left free
        A[:n, :c] = np.where(D < 900, D, 1e5)
        A[:n, c:] = 0
        A[n:, :c] = 0
        i, j = linear_sum_assignment(A)
        v = A[i, j].sum()
        if v >= 1e5:
            break
        out.append(int(round(v)))
    return out


def light(D):
    """Least degree of the component of the massless combination of the columns along each column (one more column than rows)."""
    w = [matching(np.delete(D, j, 1)) for j in range(D.shape[1])]
    w = [x[-1] if len(x) == len(D) else 999 for x in w]
    return [x - min(w) if x < 999 else 999 for x in w]


def main(ident, out):
    with open("../data/order6hyper_live.json") as fh:
        L = [e for e in json.load(fh) if e["id"] == ident]
    e = L[0]
    m = load(e)
    F = m["full"]
    M, memo = flavons(F[m["on"]]), {}
    deg = lambda *fs, turned=False: degree(m, M, memo, *fs, turned=turned)
    print(e["id"], e["group"], "switched on", len(m["on"]), "with points", M.shape[1], dict(Counter(map(tuple, SK[m["J"][m["on"], 0]].tolist()))))
    f = {k: expand(m, k) for k in KIND}
    print({k: len(v) for k, v in f.items()})
    mat = {k: np.array([[deg(x, y) for x in f[k]] for y in f[k + "b"]]) for k in "QudL"}
    for k, D in mat.items():
        print(k, D.shape, "pairs with a mass", len(matching(D)), "cumulated degrees", matching(D))
        print(D if k in "Qud" else "")
    # doublets: the class 0 part splits off
    D = mat["L"]
    from scipy.sparse.csgraph import connected_components
    A = np.block([[np.zeros((len(D), len(D))), D < 900], [(D < 900).T, np.zeros((D.shape[1],) * 2)]])
    n, lab = connected_components(A, directed=False)
    res = {}
    for q in range(n):
        r, c = np.nonzero(lab[:len(D)] == q)[0], np.nonzero(lab[len(D):] == q)[0]
        B = D[np.ix_(r, c)]
        print("doublet block", q, B.shape, matching(B)[-1:] if B.size else "")
        if len(c) == len(r) + 1:
            res["Hd"] = [(f["L"][j], x) for j, x in zip(c, light(B) if len(r) else [0], strict=True)]
        if len(r) == len(c) + 1:
            res["Hu"] = [(f["Lb"][j], x) for j, x in zip(r, light(B.T) if len(c) else [0], strict=True)]
    for h, l in res.items():
        print(h, [(tuple(F[i, 17:19].tolist()), a, c, x) for (i, a, c), x in l])
    for u, h in (("u", "Hu"), ("d", "Hd")):
        Y = np.array([[min(deg(q, x, y) + s if s < 900 else 999 for y, s in res[h]) for x in f[u]] for q in f["Q"]])
        print("Q", [(tuple(F[i, 17:19].tolist()), a) for i, a, _ in f["Q"]], u, [(tuple(F[i, 17:19].tolist()), a, c) for i, a, c in f[u]])
        print(Y)
        W = 1000                                                    # the Higgs vev counts as a very large degree
        T = np.block([[np.where(Y < 900, Y + W, 9999), mat["Q"].T], [mat[u], np.full((len(mat[u]), len(mat["Q"])), 9999)]])
        T = np.where(T == 999, 9999, T)
        A = np.array(T, float)
        w = matching_big(A)
        print("light masses", u, "degrees (one size for all vevs)", w)
        res[u] = w
        # first term that knows at which point the copy sits, for the entries of least degree
        i, j = np.unravel_index(np.argmin(np.where(Y[1:] > 0, Y[1:], 999)), Y[1:].shape)
        q, x = f["Q"][i + 1], f[u][j]
        g = min(deg(q, x, y, turned=True) + s for y, s in res[h] if s < 900)
        res[u + " first term that tells the points apart"] = int(g)
        print("entry", q, x, "degree", int(Y[i + 1, j]), "first term with a vev at a point", g, "light Higgs unturned in plane 1:", [y for y, s in res[h] if s == 0 and F[y[0], 17]] == [])
    with open(out, "w") as fh:
        json.dump({"id": ident, "group": e["group"], **{k: v for k, v in res.items() if k[0] in "ud"}}, fh)


def matching_big(T):
    from scipy.optimize import linear_sum_assignment
    n, c = T.shape
    tot = [0]
    for k in range(1, min(n, c) + 1):
        A = np.full((n + c - k, n + c - k), 1e7)
        A[:n, :c] = np.where(T < 9000, T, 1e7)
        A[:n, c:] = 0
        A[n:, :c] = 0
        i, j = linear_sum_assignment(A)
        if A[i, j].sum() >= 1e7:
            break
        tot.append(A[i, j].sum())
    d = np.diff(tot)
    return [int(x - 1000) for x in d if x > 500]


if __name__ == "__main__":
    ident = [int(q) for q in sys.argv[1:6]] if len(sys.argv) > 6 else [407, 707, 0, 0, 0]
    main(ident, sys.argv[-1])

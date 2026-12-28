# ruff: noqa: E501, E731, E741
r"""All strings of asym_planes_lattice: group, net Q of the fixed points, hypercharges, families  (task asym-planes, part 2)

Colour = numbers 1 to 3 of the first A_n, weak SU(2) = numbers 4 and 5.  Plane Q: roots e_c - e_w, net three.
Hypercharge: w = Q_em + colour part, orthogonal to the hidden non-abelian roots, w.p integer for every massless p.  k_Y = 2 w^2 - 7/3.
M = lattice of all massless charge vectors; w runs over the dual of M, w^2 <= CAP (complete below the bound).
Run: python FILE OUT.json [k_Y maximum] [D: electric charges in units 1/D; D = 1 whole charges]
"""
import json
import sys
import time
from collections import Counter

import numpy as np
from asym_planes_lattice import CASES, NIEMEIER, algebra, choices, states

try:
    import cypari2
    pari = cypari2.Pari()
    pari.allocatemem(400 * 10**6)
except ImportError:                                                    # pragma: no cover
    pari = None


def colour(name):
    d = int(NIEMEIER[name][0][0][1:]) + 1
    n = sum(9 if t == "E6" else int(t[1:]) + (t[0] == "A") for t in NIEMEIER[name][0])
    e = np.eye(n)[:d]
    return np.array([e[0] - e[1], e[1] - e[2]]), e[3] - e[4]


def basis(P):
    """Reduced basis of the lattice spanned by the rows of P (rational vectors)."""
    G = P[np.linalg.norm(P, axis=1) > 1e-9]
    # choose independent rows, write all rows in them, reduce with an integer normal form
    idx, Q = [], np.zeros((0, P.shape[1]))
    for i, v in enumerate(G):
        r = v - (v @ Q.T) @ Q
        if np.linalg.norm(r) > 1e-6:
            idx.append(i)
            Q = np.vstack([Q, r / np.linalg.norm(r)])
    B = G[idx]
    C = np.unique(np.round(G @ np.linalg.pinv(B), 6), axis=0)
    den = 1
    while np.abs(den * C - np.round(den * C)).max() > 1e-3:
        den += 1
        assert den < 5000
    A = np.unique(np.round(den * C).astype(int), axis=0)
    H = pari.matrix(len(A), len(B), [int(x) for x in A.ravel()]).mattranspose().mathnf()
    H = np.array([[int(H[j, i]) for i in range(len(B))] for j in range(len(B))], float).T
    return H @ B / den


def close_vectors(B, t, cap):
    """All x = t + n B with x^2 <= cap (B rows independent, t arbitrary)."""
    if not len(B):
        return t[None] if t @ t <= cap + 1e-7 else t[None][:0]
    G = B @ B.T
    s = 1e6
    T = pari.matrix(len(B), len(B), [int(round(s * x)) for x in G.ravel()]).qflllgram()
    T = np.array([[int(T[i, j]) for j in range(len(B))] for i in range(len(B))])
    B = T.T @ B
    Q, R = np.linalg.qr(B.T)                                           # B^T = Q R
    c = Q.T @ t
    perp = max(t @ t - c @ c, 0.)
    X, left = np.zeros((1, 0)), np.array([cap - perp])
    if left[0] < -1e-7:
        return t[None][:0]
    n = len(B)
    for i in range(n - 1, -1, -1):
        o = c[i] + (X @ R[i, i + 1:] if i < n - 1 else 0) * np.ones(len(X))
        r = np.sqrt(np.maximum(left, 0) + 1e-9)
        a, b = (-r - o) / R[i, i], (r - o) / R[i, i]
        lo, hi = np.ceil(np.minimum(a, b) - 1e-9).astype(int), np.floor(np.maximum(a, b) + 1e-9).astype(int)
        k = np.maximum(hi - lo + 1, 0)
        j = np.repeat(np.arange(len(X)), k)
        y = lo[j] + np.arange(len(j)) - np.repeat(np.cumsum(k) - k, k)
        left = left[j] - (o[j] + y * R[i, i])**2
        X = np.c_[y, X[j]]
        ok = left > -1e-7
        X, left = X[ok], left[ok]
        if len(X) > 3_000_000:
            raise MemoryError
    return t + X @ B


def hypercharges(P, c, w, hidden, cap, frac=1):
    """All w-vectors: w.c = (0, 1) or its conjugate form (1, 0) -> here e_c - e_w = Q, so w.c1 = 0, w.c2 = 1, w.weak = 1.  frac = D: charges in units 1/D."""
    B = basis(P)
    D = np.linalg.pinv(B).T                                            # dual basis (rows), in the span of P
    S = np.vstack([c, w[None], *hidden])
    want = np.r_[0, 1, 1, np.zeros(len(S) - 3)]
    A = np.round(D @ S.T).astype(int)                                  # n A = want
    want, D = frac * want, D / frac                                    # n (D / frac) = w
    m = pari.matrix(A.shape[1], A.shape[0], [int(x) for x in A.T.ravel()])
    sol = m.matsolvemod(0, pari([int(x) for x in want]).Col(), 1)
    if sol.type() != "t_VEC":
        return np.zeros((0, P.shape[1]))
    n0 = np.array([int(x) for x in sol[0]], float)
    K = m.matkerint()
    k = K.ncols()
    N = np.array([[int(K[i, j]) for i in range(A.shape[0])] for j in range(k)], float).reshape(k, A.shape[0])
    return close_vectors(N @ D, n0 @ D, cap)


FAM = {("Q", 1): 3, ("u", -4): 3, ("d", 2): 3, ("L", -3): 3, ("e", 6): 3}


def content(r, k, T, c, w, x):
    """Net and total numbers {species, 6 Y}: planes and fixed points (three copies each)."""
    out = {}
    Yv = x - (c[0] + 2 * c[1]) / 3 - w / 2
    for lab, P in (("planes", r[k == 1]), ("points", T)):
        a, b = np.round(P @ c.T).astype(int), np.round(P @ w).astype(int)
        y = 6 * P @ Yv
        n = Counter()
        for nm, z, want in (("(3,2)", (1, 0), 1), ("(3b,2)", (0, 1), 1), ("(3,1)", (1, 0), 0), ("(3b,1)", (0, 1), 0), ("(1,2)", (0, 0), 1), ("(1,1)", (0, 0), 0)):
            for h in y[(a == z).all(1) & (b == want)]:
                n[nm, round(float(h), 3) + 0.] += 1
        out[lab] = n
    return out


def net(cont):
    """Net numbers of multiplets by representation and 6 Y, times three."""
    n = Counter()
    for p in cont.values():
        for (r, h), m in p.items():
            q = {"(3,2)": ("(3,2)", h, 1), "(3b,2)": ("(3,2)", -h, -1), "(3b,1)": ("(3b,1)", h, 1), "(3,1)": ("(3b,1)", -h, -1), "(1,2)": ("(1,2)", -abs(h), 1 if h < 0 else -1), "(1,1)": ("(1,1)", abs(h), 1 if h > 0 else -1)}[r]
            if abs(h) > 1e-6 or r not in ("(1,2)", "(1,1)"):
                n[q[0], q[1] + 0.] -= 3 * q[2] * m                      # the plane e_c - e_w has phase 2 of the twist, so the left-handed states are the conjugates
    return {k: v for k, v in n.items() if v}


SM = {("(3,2)", 1.): 3, ("(3b,1)", -4.): 3, ("(3b,1)", 2.): 3, ("(1,2)", -3.): 3, ("(1,1)", 6.): 3}


def print_of(name, st):
    """Invariant of a string: the numbers of equal rows of the table of products (states against states), with colour and weak marked."""
    r, k, T = st
    c, w = colour(name)
    P = np.vstack([r, T, 1.37 * c, 2.11 * w[None]])
    lab = np.r_[k, np.full(len(T), 5), 7, 7, 8]
    G = np.round(P @ P.T, 4)
    h = (np.cos(3.1 * G + 1) * (1 + .37 * lab)[None]).sum(1)
    h = (np.cos(2.3 * G + .4) * np.round(h, 5)[None]).sum(1)
    return tuple(sorted(Counter(zip(lab.tolist(), np.round(h, 3).tolist(), strict=True)).items()))


def study(name, x, kmax, st, frac=1):
    r, k, T = st
    c, w = colour(name)
    al = algebra(r[k == 0])
    hid = [s for _, s in al if np.abs(s @ np.vstack([c, w]).T).max() < 1e-6 and not any(np.abs(np.abs(s @ v) - 2).min() < 1e-6 for v in (*c, w))]
    assert sum(len(s) for s in hid) + 3 == sum(len(s) for _, s in al)
    P = np.vstack([r, T])
    rank = np.linalg.matrix_rank(P, tol=1e-6)
    a, b = np.round(T @ c.T).astype(int), np.round(T @ w).astype(int)
    q = lambda z, d: int(((a == z).all(1) & (b == d)).sum())
    out = {"x": [np.round(v, 9).tolist() for v in x], "algebra": [n for n, _ in al], "rank of the massless charges": int(rank), "points Q, Qb, 3, 3b": [q((1, 0), 1), q((0, 1), 1), q((1, 0), 0), q((0, 1), 0)], "U": int((k == 1).sum()), "T": len(T)}
    W = hypercharges(P, c, w, hid, (kmax + 7 / 3) / 2, frac)
    out["sol"] = []
    for y in W:
        cont = content(r, k, T, c, w, y)
        n = net(cont)
        miss = {str(z): n.get(z, 0) - SM.get(z, 0) for z in {*n, *SM} if n.get(z, 0) != SM.get(z, 0)}
        out["sol"].append({"kY": round(float(2 * y @ y - 7 / 3), 4), "miss": sum(abs(v) for v in miss.values()), "what": miss, "w": y.round(5).tolist()})
    out["sol"].sort(key=lambda z: (z["miss"], z["kY"]))
    return out


if __name__ == "__main__":
    kmax = float(sys.argv[2]) if len(sys.argv) > 2 else 29 / 3
    frac = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    out, t0 = {}, time.time()
    for case in CASES:
        name, i2, xs = choices(case)
        seen, out[case] = {}, []
        for x in xs:
            st = states(name, i2, x)
            key = print_of(name, st)
            if key in seen:
                continue
            seen[key] = 1
            out[case].append(study(name, x, kmax, st, frac))
        z = out[case]
        print(case, "vectors", len(xs), "kinds", len(z), "net Q at the points", dict(Counter(3 * (s["points Q, Qb, 3, 3b"][1] - s["points Q, Qb, 3, 3b"][0]) for s in z)),
              "with a hypercharge", sum(bool(s["sol"]) for s in z), "exact", sum(any(q["miss"] == 0 for q in s["sol"]) for s in z), "k_Y", dict(Counter(q["kY"] for s in z for q in s["sol"])), "exact k_Y", dict(Counter(q["kY"] for s in z for q in s["sol"] if q["miss"] == 0)), round(time.time() - t0), "s", flush=True)
    with open(sys.argv[1], "w") as f:
        json.dump(out, f)

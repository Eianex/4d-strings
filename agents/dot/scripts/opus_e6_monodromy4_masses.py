"""All-order gauge/H/point-group mass and Yukawa ceilings on #819's support."""

import argparse
import pickle
from collections import Counter, defaultdict

import numpy as np
import sympy as sp
from opus_e6_repetition_embeddings import decomp, one
from scipy.optimize import linear_sum_assignment

p = argparse.ArgumentParser()
p.add_argument("input", help="trusted toral output")
args = p.parse_args()
with open(args.input, "rb") as f:
    data = pickle.load(f)
j = next(j for j in data if j[0] == (0, 0, 1, 0, 1, 1))
a, groups, *_ = one(j, expected_roots=30)
Y = sp.Matrix(
    [
        0,
        -sp.Rational(5, 3),
        -sp.S.Half,
        -sp.Rational(1, 3),
        -sp.Rational(2, 3),
        sp.Rational(3, 2),
        -1,
        -1,
        1,
        0,
        0,
        0,
        0,
        0,
    ]
)
G = sp.Matrix(j[2].tolist())
C = groups[3][2][::-1, :]
W = groups[2][2][0, :]
R = sp.Matrix.vstack(C, W)
N = sp.Matrix.hstack(*(R * G).nullspace())
y, _ = N.gauss_jordan_solve(Y)
P = sp.Matrix(
    [
        [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0],
        [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1],
        [0, 0, 1, 0, 0, 1, 1, 0, 0, 0, 0, 0, 0, 0],
        [0, -1, 0, 0, 1, 0, 1, 0, 0, 0, 0, 0, 0, 0],
        [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1, -1],
        [0, 1, -1, 0, -1, -1, -1, 0, 1, 0, 0, 0, 0, 0],
        [0, 0, 0, 0, 0, 0, -1, 0, -1, 0, 0, 0, 0, 0],
    ]
).T
A = N.T * P
k0 = sp.Matrix([1, 1, 0, 0, 1, 0, 0])
k1 = sp.Matrix([0, 0, 1, 1, 0, 1, 1])
assert P.rank() == A.rank() == 5 and not any(A * k0) and not any(A * k1)
# choose independent columns; omitted columns index 4,6
ix = [0, 1, 2, 3, 5]
B = A[:, ix]
assert B.rank() == 5
rows = list(B.T.rref()[1])
inv = B[rows, :].inv()
Rve = [(0, 0, -1)] * 5 + [(-sp.S.Half, 0, -sp.S.Half)] * 2
se = [0] * 5 + [3] * 2


def completion(q, secs, rr):
    q = -sp.Matrix(q)
    b = inv * q[rows, :]
    if B * b != q:
        return None
    n = sp.zeros(7, 1)
    for i, t in zip(ix, b):
        n[i] = t
    if any(t.q != 1 for t in n):
        return None
    for k in [k0, k1]:
        n += max(0, -min(n[i] for i, t in enumerate(k) if t)) * k
    assert A * n == q and min(n) >= 0
    if (secs + sum(t * s for t, s in zip(n, se))) % 6:
        return None
    H = [sum(r[l] for r in rr) + sum(n[i] * Rve[i][l] for i in range(7)) for l in range(3)]
    if any(t.q != 1 for t in H) or H[1] > -1:
        return None
    # quartet can lower R1 by one and R3 by three, triple lowers R3 by three
    n += max(0, H[0] + 1) * k1
    H3 = sum(r[2] for r in rr) + sum(n[i] * Rve[i][2] for i in range(7))
    n += max(0, sp.ceiling((H3 + 1) / 3)) * k0
    H = [sum(r[l] for r in rr) + sum(n[i] * Rve[i][l] for i in range(7)) for l in range(3)]
    assert all(t.q == 1 and t <= -1 for t in H)
    if len(rr) + sum(n) < 3:
        n += k0
    return tuple(n)


# true SM multiplets, not merely zero weights or arbitrary U(1) labels
M = defaultdict(list)
for sec, S in j[1].items():
    hist = defaultdict(Counter)
    for (q, r, p), n in S.items():
        if r[0] != -sp.S.Half or all(t == -sp.S.Half for t in r):
            continue
        q = sp.Matrix(q)
        cen = tuple(N.T * q)
        lab = tuple(map(int, R * q))
        hist[tuple(map(sp.Rational, r)), cen][lab] += n
    for (r, cen), dist in hist.items():
        for rep, n in decomp(dist).items():
            Y0 = (sp.Matrix([cen]) * y)[0]
            rr = tuple(t - sp.S.Half for t in r[1:])
            for _ in range(n):
                M[rep, Y0].append((sec, cen, rr))
pairs = [
    ("Q", ((1, 0, 1), sp.Rational(1, 6))),
    ("X", ((1, 0, 1), -sp.Rational(5, 6))),
    ("U", ((0, 1, 0), -sp.Rational(2, 3))),
    ("D", ((0, 1, 0), sp.Rational(1, 3))),
    ("L/Hd", ((0, 0, 1), -sp.S.Half)),
    ("E", ((0, 0, 0), sp.S.One)),
]
expected = {
    "Q": (7, 4, 12, 3),
    "X": (1, 1, 0, 0),
    "U": (4, 1, 0, 0),
    "D": (16, 13, 18, 3),
    "L/Hd": (14, 11, 0, 0),
    "E": (4, 1, 0, 0),
}
for name, (rep, Y0) in pairs:
    left = M[rep, Y0]
    right = M[(rep[1], rep[0], rep[2]), -Y0]
    mat = np.zeros((len(left), len(right)), dtype=int)
    degrees = Counter()
    for i, (s, q, r) in enumerate(left):
        for k, (ss, qq, rr) in enumerate(right):
            n = completion([u + v for u, v in zip(q, qq)], s + ss, [r, rr])
            if n is not None:
                mat[i, k] = 1
                degrees[2 + sum(n)] += 1
    x, z = linear_sum_assignment(-mat)
    rank = sum(mat[x, z])
    assert (len(left), len(right), int(mat.sum()), rank) == expected[name]
    print(
        name,
        len(left),
        len(right),
        "edges",
        int(mat.sum()),
        "rank cap",
        rank,
        "degrees",
        degrees,
        "zero rows",
        sum(not any(row) for row in mat),
        flush=True,
    )
    assert not any(mat[i, :].any() for i, (s, q, r) in enumerate(left) if s == 1)
    assert not any(mat[:, i].any() for i, (s, q, r) in enumerate(right) if s == 1)

Q = M[(1, 0, 1), sp.Rational(1, 6)]
U = M[(0, 1, 0), -sp.Rational(2, 3)]
D = M[(0, 1, 0), sp.Rational(1, 3)]
L = M[(0, 0, 1), -sp.S.Half]
H = M[(0, 0, 1), sp.S.Half]
E = M[(0, 0, 0), sp.S.One]


def triple(name, A0, B0, C0, symmetric=False):
    out = []
    deg = Counter()
    mat = np.zeros((len(A0), len(B0)), dtype=int)
    for i, (s, q, r) in enumerate(A0):
        for j, (t, u, v) in enumerate(B0):
            for k, (w, x, y) in enumerate(C0):
                if symmetric and j >= k:
                    continue
                n = completion([a + b + c for a, b, c in zip(q, u, x)], s + t + w, [r, v, y])
                if n is None:
                    continue
                out.append((i, j, k, n))
                deg[3 + sum(n)] += 1
                mat[i, j] = 1
    if not symmetric:
        x, z = linear_sum_assignment(-mat)
        rank = sum(mat[x, z])
    else:
        rank = None
    print(
        name,
        len(out),
        "deg",
        deg,
        "rank cap",
        rank,
        "sectors",
        Counter((A0[i][0], B0[j][0], C0[k][0]) for i, j, k, n in out),
        flush=True,
    )
    return out


up = triple("Q u Hu", Q, U, H)
down = triple("Q d Hd/L", Q, D, L)
lep = triple("e L Hd", E, L, L, True)
bary = triple("u d d", U, D, D, True)
# Q L d has same labels as down; splitting L into Higgs vs leptons is not yet fixed.

assert (len(up), len(down), len(lep), len(bary)) == (0, 57, 0, 18)
# In fact R2 alone forbids both up and lepton Yukawas for *any*
# set of SM-preserving VEVs with R2=0 in this canonical reading.
for L0, L1, L2 in ((Q, U, H), (E, L, L)):
    assert all(
        (r[1] + t[1] + u[1]).q != 1 or r[1] + t[1] + u[1] > -1
        for _, _, r in L0
        for _, _, t in L1
        for _, _, u in L2
    )

"""Exact D-only SM breaking and finite selection certificates for the 22-VEV support.

No coefficient or physical mass is asserted. Inputs are trusted outputs
of the toral and right-class scripts. All witnesses are repository data.
"""

import argparse
import pickle
from collections import Counter, defaultdict
from itertools import combinations_with_replacement

import numpy as np
import sympy as sp
from opus_e6_repetition_embeddings import decomp, one
from scipy.optimize import linear_sum_assignment

p = argparse.ArgumentParser()
p.add_argument("input", help="trusted toral output")
p.add_argument("classes", help="trusted right classes output")
args = p.parse_args()
with open(args.input, "rb") as f0:
    data = pickle.load(f0)
with open(args.classes, "rb") as f0:
    c, u, z, h, labels = pickle.load(f0)
dd = {q: k for q, k, _, _, n in labels}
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
R = sp.Matrix.vstack(groups[3][2][::-1, :], groups[2][2][0, :])
N = sp.Matrix.hstack(*(R * G).nullspace())
inv = sp.Matrix.vstack(R, N.T).inv()
y, _ = N.gauss_jordan_solve(Y)
M = defaultdict(list)
fields = []
allfs = []
for sec, S in j[1].items():
    hist = defaultdict(Counter)
    for (q, r, p), n in S.items():
        if r[0] != -sp.S.Half or all(t == -sp.S.Half for t in r):
            continue
        q = sp.Matrix(q)
        cen = tuple(N.T * q)
        lab = tuple(map(int, R * q))
        r = tuple(map(sp.Rational, r))
        raw = int((sec == 1 and dd[tuple(q)] == 0) or r[2] == -sp.S.Half)
        allfs.append((sec, r, tuple(q), raw, n))
        hist[r, cen][lab] += n
    for (r, cen), dist in hist.items():
        for rep, n in decomp(dist).items():
            Y0 = (sp.Matrix([cen]) * y)[0]
            rr = tuple(t - sp.S.Half for t in r[1:])
            for _ in range(n):
                M[rep, Y0].append((sec, cen, rr))
            if rep == (0, 0, 0) and Y0 == 0:
                q = inv * sp.Matrix([0, 0, 0, *cen])
                fields.append((sec, r, tuple(q), n))
rawdict = {(f[0], f[1], f[2]): f[3] for f in allfs}

FIXTURE = [
    (0, (-3, 3, -3, 3), (0, 0, 0, 0, 0, 0, 0, 0, 0, -3, 6, 0, 0, 0), 1),
    (0, (-3, 3, -3, 3), (0, 0, 0, 0, 0, 0, 0, 0, 0, 6, -3, 0, 0, 0), 1),
    (0, (-3, 3, -3, 3), (0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -3, 0, 0), 5),
    (0, (-3, 3, -3, 3), (-3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, -3), 2),
    (0, (-3, 3, -3, 3), (-3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 3), 3),
    (0, (-3, 3, -3, 3), (3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -3, -3), 5),
    (0, (-3, 3, 3, -3), (0, -3, 0, 0, 3, 0, 3, 0, 0, 0, 0, 0, 0, 0), 1),
    (0, (-3, 3, 3, -3), (0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -3, -3), 1),
    (0, (-3, 3, -3, 3), (0, 0, 0, 0, 0, 0, 0, 0, 0, -3, -3, 0, 0, 0), 1),
    (1, (-3, 2, 1, 0), (0, -2, 1, 0, 2, 1, 0, 1, -2, 1, -2, 0, 1, -1), 6),
    (1, (-3, 2, 1, 0), (0, 1, -2, 0, -1, -2, -3, 1, 1, 1, -2, 0, 1, -1), 1),
    (1, (-3, 2, 1, 0), (0, 1, -2, 0, -1, -2, -3, 1, 1, 1, 1, 0, 1, -1), 1),
    (1, (-3, 2, 1, 0), (0, -2, 1, 0, 2, 1, 0, 1, -2, -2, 1, 0, 1, 2), 1),
    (1, (-3, 2, 1, 0), (0, 1, -2, 0, -1, -2, -3, 1, 1, -2, 1, 0, 1, 2), 6),
    (1, (-3, 2, 1, 0), (0, -2, 1, 0, 2, 1, 0, 1, -2, 1, 1, 0, 1, 2), 6),
    (3, (-3, 0, 3, 0), (0, 3, -3, 0, -3, -3, -3, -3, 0, 0, 0, 0, 0, 0), 6),
    (3, (-3, 0, 3, 0), (0, 0, 0, 0, 0, 0, 0, -3, -3, 0, 0, 0, 0, 0), 1),
    (3, (-3, 0, 3, 0), (0, 3, 0, 0, -3, 0, 0, 0, 3, 0, 0, 0, 0, 0), 8),
    (3, (-3, 0, 3, 0), (0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -3, -3), 1),
    (3, (-3, 0, 3, 0), (0, -3, 0, 0, 3, 0, 3, 0, 0, 0, 0, 0, 0, 0), 6),
    (3, (-3, 0, 3, 0), (0, 0, 3, 0, 0, 3, 3, 0, 0, 0, 0, 0, 0, 0), 6),
    (3, (-3, 0, 3, 0), (0, -3, 3, 0, 3, 3, 3, 0, -3, 0, 0, 0, 0, 0), 1),
]
support = []
for sec, r6, q3, w in FIXTURE:
    r = tuple(sp.Rational(t, 6) for t in r6)
    q = tuple(sp.Rational(t, 3) for t in q3)
    assert (sec, r, q, 1) in fields
    support.append((sec, r, q, w))
Q = sp.Matrix([f[2] for f in support]).T
weights = sp.Matrix([f[3] for f in support])
assert Q.rank() == 10 and min(weights) > 0 and not any(Q * weights)
roots = {
    tuple(map(sp.Rational, q))
    for (q, r, p), n in j[1][0].items()
    if r[0] == 1 and not any(r[1:]) and any(q)
}
assert all(
    tuple(x - y for x, y in zip(f[2], g[2])) not in roots
    for i, f in enumerate(support)
    for g in support[:i]
    if f[:2] == g[:2]
)
# No diagonal locking: eliminate root pairs by an isolated target with negative coroot weight.
sets = defaultdict(set)
for sec, S in j[1].items():
    for q, r, p in S:
        sets[sec, tuple(map(sp.Rational, r))].add(tuple(map(sp.Rational, q)))
targets = defaultdict(list)
for i, (k, r, q, w) in enumerate(support):
    for alpha in roots:
        t = tuple(u + x for u, x in zip(q, alpha))
        if t in sets[k, r]:
            targets[k, r, t].append((i, alpha))


def canon(a):
    return min(a, tuple(-x for x in a))


dead = set()
rounds = []
for _ in range(15):
    kill = set()
    for t, ls in targets.items():
        ls = [(i, a) for i, a in ls if canon(a) not in dead]
        if len(ls) == 1:
            i, a = ls[0]
            if (sp.Matrix([a]) * G.inv() * sp.Matrix(support[i][2]))[0] < 0:
                kill.add(canon(a))
    if not kill:
        break
    rounds.append(len(kill))
    dead |= kill
present = {canon(a) for ls in targets.values() for _, a in ls}
assert rounds == [9, 2] and len(present) == len(dead) == 11 and len(roots) // 2 - len(present) == 4
print("D canonical, rank", Q.rank(), "root elimination", rounds, "residual SM", flush=True)

CERTIFICATE = [
    (
        "Q",
        [
            (0, 0, (0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0)),
            (1, 3, (0, 0, 0, 0, 0, 0, 1, 0, 0, 1, 0, 0, 0, 1, 1, 0, 2, 3, 1, 0, 0, 0)),
            (2, 2, (0, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 2, 1, 3, 3, 0, 5, 3, 2, 0, 0)),
            (4, 1, (0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0)),
        ],
    ),
    ("X", [(0, 0, (0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 1, 0, 1, 0, 1, 2, 1, 1, 0, 0))]),
    ("U", [(0, 0, (0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 1, 0, 1, 0, 1, 0, 2, 2, 0, 1, 0, 0))]),
    (
        "D",
        [
            (0, 10, (0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 0)),
            (1, 12, (0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 1, 0, 1, 0, 0)),
            (2, 9, (0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 1, 0, 0, 0, 1)),
            (3, 11, (0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 0, 1, 0, 0, 0, 0, 1, 0)),
            (4, 3, (0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 1, 0, 1, 0, 0)),
            (5, 6, (0, 0, 0, 0, 0, 0, 1, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 1, 0)),
            (6, 5, (0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0, 0, 0)),
            (7, 8, (0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 0, 0, 1, 1, 0, 0, 0)),
            (8, 1, (0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0, 2, 0, 0, 1, 0, 0, 0, 0)),
            (9, 7, (0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 1, 0, 1, 0, 0, 0, 0, 0, 1, 1, 0)),
            (10, 2, (0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0)),
            (11, 0, (0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0)),
            (12, 4, (0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 1, 0, 1, 0, 1, 0, 0, 0, 0, 0, 1, 0)),
        ],
    ),
    (
        "L",
        [
            (0, 1, (0, 0, 0, 0, 0, 0, 0, 1, 0, 1, 0, 0, 1, 0, 1, 0, 0, 1, 0, 1, 0, 0)),
            (1, 0, (0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0)),
            (2, 10, (0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 1, 1, 0, 1, 0, 1, 1, 0)),
            (3, 7, (0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 1, 0, 1, 0, 0, 0, 1, 2, 0)),
            (4, 4, (0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 1, 0, 0, 2, 1, 1, 0, 0)),
            (5, 5, (0, 1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 1, 0, 0, 0, 1, 0, 1, 0, 0)),
            (6, 3, (0, 0, 1, 0, 1, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0)),
            (7, 6, (0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 1, 1, 0, 0, 0)),
            (8, 8, (0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 0, 0, 0, 1, 1, 0, 1, 0, 0, 0, 0)),
            (9, 9, (0, 0, 0, 0, 0, 0, 0, 1, 0, 1, 0, 0, 0, 1, 0, 1, 0, 0, 0, 0, 1, 0)),
            (10, 2, (0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 1, 0, 1, 0, 1, 0, 0, 0, 0, 0, 1, 0)),
        ],
    ),
    ("E", [(0, 0, (0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 1, 0, 1, 0, 1, 0, 2, 2, 0, 1, 0, 0))]),
]

types = [
    ("Q", ((1, 0, 1), sp.Rational(1, 6))),
    ("X", ((1, 0, 1), -sp.Rational(5, 6))),
    ("U", ((0, 1, 0), -sp.Rational(2, 3))),
    ("D", ((0, 1, 0), sp.Rational(1, 3))),
    ("L", ((0, 0, 1), -sp.S.Half)),
    ("E", ((0, 0, 0), sp.S.One)),
]
expected = dict(Q=24, X=10, U=11, D=7, L=8, E=11)


def mult(rep, Y, conj=False):
    out = []
    for k, cen, r in M[rep, Y]:
        lab = tuple(-t for t in (rep[1], rep[0], rep[2])) if conj else rep
        q = inv * sp.Matrix([*lab, *cen])
        raw = rawdict[k, (-sp.S.Half, *[t + sp.S.Half for t in r]), tuple(q)]
        out.append((k, cen, r, raw))
    return out


rs = sp.Matrix([[sp.Rational(t) - sp.S.Half for t in f[1][1:]] for f in support]).T
sec = sp.Matrix([[f[0] for f in support]])
rv = sp.Matrix([[rawdict[f[:3]] for f in support]])


def total(cs):
    return inv * sp.Matrix([0, 0, 0, *[sum(ts) for ts in zip(*cs)]])


for (name, (rep, yy)), (n0, edges) in zip(types, CERTIFICATE, strict=True):
    assert name == n0
    A = mult(rep, yy)
    B = mult((rep[1], rep[0], rep[2]), -yy, True)
    assert (
        len({i for i, j, n in edges})
        == len({j for i, j, n in edges})
        == len(edges)
        == min(len(A), len(B))
    )
    deg = []
    for i, j, n in edges:
        k, q, r, raw = A[i]
        l, p, t, raw2 = B[j]
        n = sp.Matrix(n)
        assert min(n) >= 0 and not any(Q * n + total([q, p]))
        assert (k + l + (sec * n)[0]) % 6 == 0 and (raw + raw2 + (rv * n)[0]) % 3 == 1
        H = rs * n + sp.Matrix(r) + sp.Matrix(t)
        assert all(t.q == 1 and t <= -1 for t in H)
        deg.append(2 + sum(n))
    assert max(deg) <= expected[name]
    print("mass matching", name, len(edges), "degree ceiling", max(deg), flush=True)

# Exact finite F screening (gauge, H, point group, A2 height).
den = sp.ilcm(*(t.q for f in allfs for t in f[2]))
qv = np.array([tuple(int(t * den) for t in f[2]) for f in support])
hv = np.array(rs.T * 6, dtype=np.int64)
rc = np.array(list(rv), dtype=np.int64)
sc = np.array(list(sec), dtype=np.int64)
ext = defaultdict(list)
for idx, (k, r, q, raw, n) in enumerate(allfs):
    ext[tuple(int(t * den) for t in q)].append(
        (idx, k, np.array([int((t - sp.S.Half) * 6) for t in r[1:]]), raw, n)
    )
for d in range(3, 7):
    sources = set()
    terms = 0
    W = 0
    for ix in combinations_with_replacement(range(len(support)), d - 1):
        Q0 = qv[list(ix)].sum(axis=0)
        key = tuple(-Q0)
        if key not in ext:
            continue
        H = hv[list(ix)].sum(axis=0)
        R0 = rc[list(ix)].sum()
        S0 = sc[list(ix)].sum()
        for i, s, h, r, n in ext[key]:
            if (S0 + s) % 6 or (R0 + r) % 3 != 1 or ((H + h) % 6 != 0).any() or (H + h > -6).any():
                continue
            sources.add(i)
            terms += n
            if any(f[:3] == allfs[i][:3] for f in support):
                W += 1
    assert (len(sources), terms, W) == ((0, 0, 0) if d < 6 else (11, 38, 0))
    print(
        "F degree",
        d,
        "sources",
        len(sources),
        "monomials",
        terms,
        "support W derivatives",
        W,
        flush=True,
    )

# W7: meet in middle over all multisets of 3 and 4 VEVs.
left = defaultdict(list)
for ix in combinations_with_replacement(range(len(support)), 3):
    key = (tuple(qv[list(ix)].sum(axis=0)), sc[list(ix)].sum() % 6, rc[list(ix)].sum() % 3)
    left[key].append((ix, hv[list(ix)].sum(axis=0)))
count = set()
for ix in combinations_with_replacement(range(len(support)), 4):
    key = (
        tuple(-qv[list(ix)].sum(axis=0)),
        (-sc[list(ix)].sum()) % 6,
        (1 - rc[list(ix)].sum()) % 3,
    )
    if key not in left:
        continue
    H = hv[list(ix)].sum(axis=0)
    for iy, HH in left[key]:
        if ((H + HH) % 6).any() or (H + HH > -6).any():
            continue
        count.add(tuple(sorted(ix + iy)))
assert not count
# One exact W8 completion (not a coefficient calculation).
n0 = sp.zeros(len(support), 1)
for i, t in ((10, 1), (13, 1), (14, 1), (15, 1), (18, 1), (19, 1), (20, 2)):
    n0[i] = t
assert sum(n0) == 8 and not any(Q * n0) and (sec * n0)[0] % 6 == 0 and (rv * n0)[0] % 3 == 1
assert all(t.q == 1 and t <= -1 for t in rs * n0)
print("W first necessary allowed degree 8", flush=True)

# The 11 degree-six external F sources are actual SM singlets. Their
# lower-degree Hessian screening graph is complete through degree 5.
source_fields = []
for i in sources:
    k, r, q, raw, n = allfs[i]
    assert (k, r, q, n) in fields and n == 1
    source_fields.append(fields.index((k, r, q, n)))
assert len(source_fields) == 11
assert not any(
    f[:3] in [support0[:3] for support0 in support] for f in [fields[i] for i in source_fields]
)
tar = defaultdict(list)
for i in source_fields:
    k, r, q, n = fields[i]
    R0 = rawdict[k, r, q]
    for j1, (s, h, p, m) in enumerate(fields):
        R1 = rawdict[s, h, p]
        q0 = tuple(-int((x + y) * den) for x, y in zip(q, p))
        H0 = np.array([int((x + y - 1) * 6) for x, y in zip(r[1:], h[1:])])
        tar[q0, (-k - s) % 6, (1 - R0 - R1) % 3].append((i, j1, H0))
mat = np.zeros((len(fields), len(fields)), dtype=int)
for d in range(1, 4):
    for ix in combinations_with_replacement(range(len(support)), d):
        Q0 = tuple(qv[list(ix)].sum(axis=0))
        S0 = sc[list(ix)].sum() % 6
        R0 = rc[list(ix)].sum() % 3
        key = Q0, S0, R0
        if key not in tar:
            continue
        H = hv[list(ix)].sum(axis=0)
        for i, j1, H0 in tar[key]:
            if ((H + H0) % 6).any() or (H + H0 > -6).any():
                continue
            if not mat[i, j1]:
                mat[i, j1] = d + 2
    x, y0 = linear_sum_assignment(-(mat > 0).astype(int))
    rk = int((mat[x, y0] > 0).sum())
    assert rk == [0, 9, 11][d - 1]
    print("Hessian candidate source-row rank cap, degree", d + 2, rk, flush=True)

# Finite-degree Yukawa/baryon candidate screens. The graph estimates
# do not claim independent coefficients or rank after physical mass diagonalization.
Q0 = mult((1, 0, 1), sp.Rational(1, 6))
U = mult((0, 1, 0), -sp.Rational(2, 3))
D = mult((0, 1, 0), sp.Rational(1, 3))
L0 = mult((0, 0, 1), -sp.S.Half)
H0 = mult((0, 0, 1), sp.S.Half)
E = mult((0, 0, 0), sp.S.One)
tables = []
target = defaultdict(list)
for name, A, B, C in [("up", Q0, U, H0), ("down", Q0, D, L0), ("e", E, L0, L0), ("udd", U, D, D)]:
    tables.append((name, len(A), len(B)))
    for i, (k, q, r, raw) in enumerate(A):
        for j1, (l, p, t, raw2) in enumerate(B):
            for m, (w, z, u, raw3) in enumerate(C):
                if name in ("e", "udd") and j1 >= m:
                    continue
                q0 = tuple(int(x * den) for x in -total([q, p, z]))
                H0 = np.array([int((r[l] + t[l] + u[l]) * 6) for l in range(3)])
                key = (q0, (k + l + w) % 6, (raw + raw2 + raw3) % 3)
                target[key].append((name, i, j1, m, H0))
found = {}
for d in range(7):
    for ix in combinations_with_replacement(range(len(support)), d):
        Q0 = tuple(qv[list(ix)].sum(axis=0))
        S0 = sc[list(ix)].sum() % 6
        R0 = rc[list(ix)].sum() % 3
        key = (Q0, (-S0) % 6, (1 - R0) % 3)
        if key not in target:
            continue
        H = hv[list(ix)].sum(axis=0)
        for name, i, j1, m, H0 in target[key]:
            if ((H + H0) % 6).any() or (H + H0 > -6).any():
                continue
            found.setdefault((name, i, j1, m), (d + 3, ix))
    print(
        "Yukawa/baryon candidates through degree",
        d + 3,
        Counter(name for name, _, _, _ in found),
        flush=True,
    )
    for name, n, m in tables:
        mat = np.zeros((n, m), dtype=int)
        for (nn, i, j1, k), (deg, ix) in found.items():
            if name == nn:
                mat[i, j1] = 1
        x, y0 = linear_sum_assignment(-mat)
        print(name, "rank cap", mat[x, y0].sum(), flush=True)
assert Counter(name for name, _, _, _ in found) == {"down": 942, "e": 278, "udd": 251, "up": 25}

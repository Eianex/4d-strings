"""Exact D-only SM breaking and finite selection certificates for the 19-VEV support.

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
    (0, (-3, 3, -3, 3), (0, 0, 0, 0, 0, 0, 0, 0, 0, -3, 6, 0, 0, 0), 2),
    (0, (-3, 3, -3, 3), (0, 0, 0, 0, 0, 0, 0, 0, 0, 6, -3, 0, 0, 0), 2),
    (0, (-3, 3, 3, -3), (0, 3, -3, 0, -3, -3, -6, 0, 0, 0, 0, 0, 0, 0), 2),
    (0, (-3, 3, -3, 3), (-3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 3, 6, 3), 18),
    (0, (-3, -3, 3, 3), (3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -3, 0, 0), 2),
    (0, (-3, 3, -3, 3), (3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -3), 14),
    (0, (-3, 3, -3, 3), (0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -3, -3, -3), 6),
    (0, (-3, 3, -3, 3), (0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -3, -3, 3), 8),
    (0, (-3, 3, -3, 3), (0, 0, 0, 0, 0, 0, 0, 0, 0, -3, -3, 0, 0, 0), 9),
    (1, (-3, 2, 1, 0), (0, -2, 1, 0, 2, 1, 3, 1, 1, 1, -2, 0, -2, -1), 9),
    (1, (-3, 2, 1, 0), (0, -2, 1, 0, 2, 1, 3, 1, 1, -2, 1, 0, -2, -1), 9),
    (1, (-3, 2, 1, 0), (0, -2, 1, 0, 2, 1, 0, 1, -2, 1, 1, 0, -2, -1), 18),
    (1, (-3, 2, 1, 0), (0, -2, 1, 0, 2, 1, 3, 1, 1, 1, 1, 0, -2, -1), 2),
    (1, (-3, 2, 1, 0), (0, 1, -2, 0, -1, -2, -3, 1, 1, 1, 1, 0, 1, 2), 10),
    (3, (-3, 0, 3, 0), (0, 3, -3, 0, -3, -3, -3, -3, 0, 0, 0, 0, 0, 0), 16),
    (3, (-3, 0, 3, 0), (0, 3, -3, 0, -3, -3, -3, 0, 3, 0, 0, 0, 0, 0), 2),
    (3, (-3, 0, 3, 0), (0, 3, -3, 0, -3, -3, -6, 0, 0, 0, 0, 0, 0, 0), 2),
    (3, (-3, 0, 3, 0), (3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -3, 0, 0), 2),
    (3, (-3, 0, 3, 0), (0, 0, 3, 0, 0, 3, 3, 0, 0, 0, 0, 0, 0, 0), 16),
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
assert rounds == [11] and len(present) == len(dead) == 11 and len(roots) // 2 - len(present) == 4
print("D canonical, rank", Q.rank(), "root elimination", rounds, "residual SM", flush=True)

CERTIFICATE = [
    (
        "Q",
        [
            (0, 1, (0, 0, 2, 3, 1, 0, 0, 0, 0, 3, 3, 3, 0, 0, 3, 0, 0, 2, 2)),
            (1, 2, (0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 1)),
            (2, 3, (0, 0, 2, 2, 0, 0, 0, 0, 0, 2, 2, 2, 0, 0, 3, 0, 0, 2, 2)),
            (5, 0, (0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1)),
        ],
    ),
    ("X", [(0, 0, (0, 0, 0, 2, 2, 0, 0, 0, 0, 2, 2, 2, 0, 0, 2, 0, 2, 0, 2))]),
    ("U", [(1, 0, (0, 0, 1, 2, 1, 0, 0, 0, 0, 2, 2, 2, 0, 0, 3, 0, 0, 1, 2))]),
    (
        "D",
        [
            (0, 4, (0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1)),
            (1, 8, (0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0)),
            (2, 1, (0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 1)),
            (3, 12, (0, 0, 1, 2, 2, 0, 0, 0, 0, 1, 2, 1, 1, 0, 2, 0, 1, 0, 2)),
            (4, 2, (0, 0, 2, 2, 0, 0, 0, 0, 0, 2, 1, 2, 0, 0, 1, 0, 0, 2, 1)),
            (5, 3, (0, 0, 0, 2, 2, 0, 0, 0, 1, 1, 1, 3, 0, 0, 1, 1, 0, 0, 1)),
            (6, 5, (0, 0, 1, 1, 0, 1, 0, 1, 0, 0, 1, 1, 0, 0, 0, 0, 0, 0, 0)),
            (7, 6, (0, 0, 0, 1, 0, 1, 0, 1, 0, 1, 0, 0, 1, 0, 0, 0, 1, 0, 1)),
            (8, 11, (0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 1, 0, 1, 1, 0, 0, 0, 1)),
            (12, 10, (0, 0, 0, 2, 2, 0, 0, 0, 1, 1, 1, 4, 0, 0, 2, 1, 0, 0, 1)),
            (13, 9, (0, 0, 1, 2, 0, 0, 0, 0, 0, 2, 2, 2, 0, 0, 2, 0, 0, 2, 2)),
            (14, 0, (0, 0, 2, 2, 0, 0, 0, 0, 0, 2, 2, 2, 0, 0, 1, 0, 0, 2, 2)),
            (15, 7, (0, 0, 3, 2, 2, 0, 0, 0, 0, 2, 2, 1, 1, 0, 1, 0, 0, 0, 1)),
        ],
    ),
    (
        "L",
        [
            (0, 4, (0, 0, 2, 2, 2, 0, 0, 0, 0, 2, 2, 2, 0, 0, 1, 0, 0, 0, 2)),
            (1, 0, (0, 0, 2, 2, 2, 0, 0, 0, 0, 1, 2, 1, 1, 0, 2, 0, 0, 0, 2)),
            (2, 2, (0, 0, 2, 2, 0, 0, 0, 0, 0, 2, 1, 2, 0, 0, 1, 0, 0, 2, 2)),
            (3, 3, (0, 0, 1, 2, 2, 0, 0, 0, 1, 1, 1, 2, 1, 0, 1, 0, 1, 0, 1)),
            (4, 10, (0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 0, 1)),
            (5, 9, (0, 0, 1, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 0, 1, 0, 0, 0, 1)),
            (6, 6, (0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 1, 0, 1, 0, 1, 0, 0, 1)),
            (10, 8, (0, 0, 0, 2, 2, 0, 0, 0, 1, 1, 1, 4, 0, 0, 2, 1, 0, 0, 1)),
            (11, 7, (0, 0, 1, 2, 0, 0, 0, 0, 0, 2, 2, 2, 0, 0, 2, 0, 0, 2, 2)),
            (12, 1, (0, 0, 1, 2, 2, 0, 0, 0, 0, 2, 2, 2, 0, 0, 1, 0, 1, 0, 2)),
            (13, 5, (0, 0, 3, 2, 2, 0, 0, 0, 0, 2, 2, 1, 1, 0, 1, 0, 0, 0, 1)),
        ],
    ),
    ("E", [(1, 0, (0, 0, 1, 2, 1, 0, 0, 0, 0, 2, 2, 2, 0, 0, 3, 0, 0, 1, 2))]),
]
types = [
    ("Q", ((1, 0, 1), sp.Rational(1, 6))),
    ("X", ((1, 0, 1), -sp.Rational(5, 6))),
    ("U", ((0, 1, 0), -sp.Rational(2, 3))),
    ("D", ((0, 1, 0), sp.Rational(1, 3))),
    ("L", ((0, 0, 1), -sp.S.Half)),
    ("E", ((0, 0, 0), sp.S.One)),
]
expected = dict(Q=24, X=18, U=18, D=17, L=17, E=18)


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
for d in range(3, 8):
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
    assert (len(sources), terms, W) == ((0, 0, 0) if d < 7 else (3, 3, 0))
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


n0 = sp.zeros(len(support), 1)
for i in [3, 9, 10, 11, 14, 16, 17, 18]:
    n0[i] = 2
assert sum(n0) == 16 and not any(Q * n0) and (sec * n0)[0] % 6 == 0 and (rv * n0)[0] % 3 == 1
assert all(t.q == 1 and t <= -1 for t in rs * n0)
print("W16 candidate (no minimum claimed)", flush=True)

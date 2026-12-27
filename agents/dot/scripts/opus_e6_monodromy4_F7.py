"""Degree-seven sources and isolated lower-degree repair channels.

Use the High R6023 checkout on PYTHONPATH for the right momentum
sieve, and the trusted mono4 toral and right-class outputs.
No physical coefficient or generic string vacuum is asserted.
"""

import argparse
import ast
import pickle
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement, permutations, product
from pathlib import Path

import numpy as np
import sympy as sp
from opus_e6_repetition_embeddings import char, one
from opus_e6_repetition_embeddings import decomp as sm_decomp
from scipy.optimize import linear_sum_assignment
from strings4d.e6_three_three_one import right_momentum_ok

p = argparse.ArgumentParser()
p.add_argument("input", help="trusted toral output")
p.add_argument("classes", help="trusted right classes output")
args = p.parse_args()
with open(args.input, "rb") as f0:
    data = pickle.load(f0)
with open(args.classes, "rb") as f0:
    c, u, z, h, labels = pickle.load(f0)
dd = {q: (a, 2 * b + c) for q, a, b, c, n in labels}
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
T8 = groups[2][2][0, :] + 2 * groups[2][2][1, :]
fields = []
for sec, S in j[1].items():
    hist = defaultdict(Counter)
    for (q, r, p), n in S.items():
        if r[0] != -sp.S.Half or all(t == -sp.S.Half for t in r):
            continue
        q = sp.Matrix(q)
        if (Y.T * q)[0]:
            continue
        cen = tuple(N.T * q)
        lab = tuple(map(int, R * q))
        hist[tuple(map(sp.Rational, r)), cen][lab] += n
    for (r, cen), dist in hist.items():
        n = sm_decomp(dist)[0, 0, 0]
        if n:
            q = inv * sp.Matrix([0, 0, 0, *cen])
            fields.append((sec, r, tuple(q), (T8 * q)[0], n))
FIXTURE = next(
    ast.literal_eval(stmt.value)
    for stmt in ast.parse(Path(__file__).with_name("opus_e6_monodromy4_SM_D7.py").read_text()).body
    if isinstance(stmt, ast.Assign)
    and any(isinstance(t, ast.Name) and t.id == "FIXTURE" for t in stmt.targets)
)
I = []
v = []
for sec, r6, q3, w in FIXTURE:
    r = tuple(sp.Rational(t, 6) for t in r6)
    q = tuple(sp.Rational(t, 3) for t in q3)
    idx = next(i for i, f in enumerate(fields) if f[:3] == (sec, r, q))
    assert fields[idx][4] == 1
    I.append(idx)
    v.append(w)
roots = {
    tuple(map(sp.Rational, q))
    for (q, r, p), n in j[1][0].items()
    if r[0] == 1 and not any(r[1:]) and any(q)
}
# Leading F6 terms and actual external SM-neutral fields.
den = sp.ilcm(*(t.q for f in fields for t in f[2]))
qv = np.array([tuple(int(t * den) for t in fields[i][2]) for i in I])
hv = np.array([tuple(int((t - sp.S.Half) * 6) for t in fields[i][1][1:]) for i in I])
rv = np.array(
    [
        int((fields[i][0] == 1 and dd[fields[i][2]][0] == 0) or fields[i][1][2] == -sp.S.Half)
        for i in I
    ]
)
sc = np.array([fields[i][0] for i in I])
ext = defaultdict(list)
for idx, (k, r, q, t8, n) in enumerate(fields):
    raw = int((k == 1 and dd[q][0] == 0) or r[2] == -sp.S.Half)
    ext[tuple(int(t * den) for t in q)].append(
        (idx, k, np.array([int((t - sp.S.Half) * 6) for t in r[1:]]), raw, n)
    )
srcs = set()
terms = []
for ix in combinations_with_replacement(range(len(I)), 6):
    Q = qv[list(ix)].sum(axis=0)
    key = tuple(-Q)
    if key not in ext:
        continue
    H = hv[list(ix)].sum(axis=0)
    R = rv[list(ix)].sum()
    S = sc[list(ix)].sum()
    for i, s, h, r, n in ext[key]:
        if (S + s) % 6 or (R + r) % 3 != 1 or ((H + h) % 6 != 0).any() or (H + h > -6).any():
            continue
        srcs.add(i)
        terms.append((i, ix))
assert len(srcs) == 3 and len(terms) == 3 and not srcs & set(I)
H = sp.Matrix.vstack(*(h for _, _, h in groups))
N = sp.Matrix.hstack(*(H * G).nullspace())
inv = sp.Matrix.vstack(H, N.T).inv()


@lru_cache(None)
def character(rep):
    co = Counter({(): 1})
    for i in range(0, len(rep), 2):
        dd = char(rep[i], rep[i + 1], 0)
        co = Counter({x + y[:2]: n * m for x, n in co.items() for y, m in dd.items()})
    return co


def full_decomp(dist):
    s = dist.copy()
    out = Counter()
    while s:
        q = max(s, key=lambda q: (sum(q), q))
        n = s[q]
        assert min(q) >= 0
        for x, m in character(q).items():
            assert s[x] >= n * m
            s[x] -= n * m
            if not s[x]:
                del s[x]
        out[q] += n
    return out


M = {}
hist = defaultdict(Counter)
for sec, S in j[1].items():
    for (q, r, p), n in S.items():
        if r[0] != -sp.S.Half or all(t == -sp.S.Half for t in r):
            continue
        q = sp.Matrix(q)
        cen = tuple(N.T * q)
        lab = tuple(map(int, H * q))
        hist[sec, tuple(map(sp.Rational, r)), cen][lab] += n
for (sec, r, cen), dist in hist.items():
    reps = full_decomp(dist)
    for rep, n in reps.items():
        for lab, m in character(rep).items():
            q = tuple(inv * sp.Matrix([*lab, *cen]))
            M.setdefault((sec, r, q), []).append((rep, lab, n * m))


def e(i, j):
    m = sp.zeros(3)
    m[i, j] = 1
    return m


@lru_cache(None)
def repdata(rep):
    if rep == (0, 0):
        return [(0, 0)], [sp.zeros(1), sp.zeros(1)]
    ww = [(1, 0), (-1, 1), (0, -1)]
    Es = [e(0, 1), e(1, 2)]
    if rep == (1, 0):
        return ww, Es
    if rep == (0, 1):
        return [tuple(-t for t in w) for w in ww], [-m.T for m in Es]
    if rep in ((2, 0), (0, 2)):
        wb, eb = repdata((1, 0) if rep == (2, 0) else (0, 1))
        pairs = list(combinations_with_replacement(range(3), 2))
        weights = [tuple(wb[i][k] + wb[j][k] for k in range(2)) for i, j in pairs]
        ee = []
        for E in eb:
            T = sp.zeros(6)
            for col, (i, j) in enumerate(pairs):
                for k in range(3):
                    T[pairs.index(tuple(sorted((k, j)))), col] += E[k, i]
                    T[pairs.index(tuple(sorted((i, k)))), col] += E[k, j]
            ee.append(T)
        return weights, ee
    assert rep == (1, 1)
    B = [e(i, j) for i in range(3) for j in range(3) if i != j] + [
        sp.diag(1, -1, 0),
        sp.diag(0, 1, -1),
    ]
    W = [
        tuple(ww[i][k] - ww[j][k] for k in range(2)) for i in range(3) for j in range(3) if i != j
    ] + [(0, 0)] * 2
    b = sp.Matrix.hstack(*(sp.Matrix(list(t)) for t in B))
    P = list(b.T.rref()[1])
    bi = b[P, :].inv()
    out = []
    for E in Es:
        mat = []
        for t in B:
            q = sp.Matrix(list(E * t - t * E))
            v = bi * q[P, :]
            assert b * v == q
            mat.append(v)
        out.append(sp.Matrix.hstack(*mat))
    return W, out


@lru_cache(None)
def allowed(rs, ws):
    sel = [i for i, r in enumerate(rs) if r != (0, 0)]
    rs = tuple(rs[i] for i in sel)
    ws = tuple(ws[i] for i in sel)
    if not rs:
        return True
    W, E = zip(*(repdata(r) for r in rs))
    idx = [next(i for i, w in enumerate(W0) if w == w0) for W0, w0 in zip(W, ws)]
    assert all(W0.count(w0) == 1 for W0, w0 in zip(W, ws))
    zero = [
        x
        for x in product(*(range(len(w)) for w in W))
        if all(sum(W[i][t][k] for i, t in enumerate(x)) == 0 for k in range(2))
    ]
    assert tuple(idx) in zero
    d = len(zero)
    rows = defaultdict(lambda: sp.zeros(1, d))
    for n, x in enumerate(zero):
        for i, t in enumerate(x):
            for j in (0, 1):
                for k in range(len(W[i])):
                    c = E[i][j][k, t]
                    if c:
                        y = x[:i] + (k,) + x[i + 1 :]
                        rows[j, y][n] += c
    mat = sp.Matrix.vstack(*rows.values()) if rows else sp.zeros(0, d)
    # zero-weight highest weight0 => invariant; chosen tensor coefficient nonzero?
    return any(z[zero.index(tuple(idx))] for z in mat.nullspace())


co = Counter()
surv = set()
for k, ix in terms:
    entries = [fields[k]] + [fields[I[i]] for i in ix]
    desc = []
    for sec, r, q, *_ in entries:
        rs = M[sec, tuple(map(sp.Rational, r)), q]
        assert len(rs) == 1 and rs[0][2] == 1
        desc.append(rs[0])
    passf = [
        allowed(
            tuple(tuple(rep[l : l + 2]) for rep, lab, n in desc),
            tuple(tuple(lab[l : l + 2]) for rep, lab, n in desc),
        )
        for l in range(0, 10, 2)
    ]
    co[tuple(passf)] += 1
    if all(passf):
        surv.add(k)

print("result", co, "sources survive", len(surv), "cache", allowed.cache_info(), flush=True)

assert co == {(True, True, True, True, True): 3} and len(surv) == 3

maps = [(aa, bb) for aa in [(0, 1, 2), (0, 2, 1)] for bb in permutations("0vsc")]
right_counts = Counter()
rsrcs = defaultdict(set)
allmaps = Counter()
anysrc = set()
for k, ix in terms:
    RR = [fields[k][:3]] + [fields[I[i]][:3] for i in ix]
    classes = [dd[q] for k0, r, q in RR if k0 == 1]
    n3 = sum(k0 == 3 for k0, r, q in RR)
    net = tuple(int(-1 - sum(F(r[l]) - F(1, 2) for k0, r, q in RR)) for l in (1, 2, 3))
    hits = []
    for mi, (aa, bb) in enumerate(maps):
        if right_momentum_ok(
            tuple(aa[a] for a, b in classes), tuple(bb[b] for a, b in classes), net, 4, n3
        ):
            hits.append(mi)
            rsrcs[mi].add(k)
            allmaps[mi] += 1
    if hits:
        anysrc.add(k)
    right_counts[len(hits)] += 1

print(
    "through right screen",
    right_counts,
    "sources any",
    len(anysrc),
    "sources per map",
    Counter(len(v) for v in rsrcs.values()),
    "terms per map",
    Counter(allmaps.values()),
    flush=True,
)

assert right_counts == {48: 3} and len(anysrc) == 3

tar = defaultdict(list)
for i in range(len(fields)):
    k, r, q, t8, n = fields[i]
    R0 = int((k == 1 and dd[q][0] == 0) or r[2] == -sp.S.Half)
    for j0, (s, h, p, t8, m) in enumerate(fields):
        R1 = int((s == 1 and dd[p][0] == 0) or h[2] == -sp.S.Half)
        q0 = tuple(-int((x + y) * den) for x, y in zip(q, p))
        H0 = np.array(
            [int((sp.Rational(x) + sp.Rational(y) - 1) * 6) for x, y in zip(r[1:], h[1:])]
        )
        tar[q0, (-k - s) % 6, (1 - R0 - R1) % 3].append((i, j0, H0))
maps = [(aa, bb) for aa in [(0, 1, 2), (0, 2, 1)] for bb in permutations("0vsc")]
snap = []
matrices = [np.zeros((len(fields), len(fields)), dtype=int) for _ in maps]
robust = np.zeros((len(fields), len(fields)), dtype=int)
stats = Counter()
for d in range(1, 3):
    for ix in combinations_with_replacement(range(len(I)), d):
        Q = tuple(qv[list(ix)].sum(axis=0))
        S = sc[list(ix)].sum() % 6
        R = rv[list(ix)].sum() % 3
        key = Q, S, R
        if key not in tar:
            continue
        H = hv[list(ix)].sum(axis=0)
        for i, j0, H0 in tar[key]:
            if ((H + H0) % 6).any() or (H + H0 > -6).any():
                continue
            stats[d + 2, "screen"] += 1
            entries = [fields[i], fields[j0]] + [fields[I[t]] for t in ix]
            desc = []
            ambiguous = False
            for sec, r, q, *_ in entries:
                r = tuple(map(sp.Rational, r))
                rr = M[sec, r, q]
                if len(rr) != 1 or rr[0][2] != 1:
                    ambiguous = True
                    break
                desc.append(rr[0])
            if not ambiguous:
                if not all(
                    allowed(
                        tuple(tuple(rep[l : l + 2]) for rep, lab, n in desc),
                        tuple(tuple(lab[l : l + 2]) for rep, lab, n in desc),
                    )
                    for l in range(0, 10, 2)
                ):
                    stats[d + 2, "gauge veto"] += 1
                    continue
            else:
                stats[d + 2, "gauge ambiguous"] += 1
            classes = [dd[q] for k, r, q, *_ in entries if k == 1]
            n3 = sum(k == 3 for k, r, q, *_ in entries)
            net = tuple(
                int(-1 - sum(F(r[l]) - F(1, 2) for k, r, q, *_ in entries)) for l in (1, 2, 3)
            )
            passes = 0
            for m, (aa, bb) in enumerate(maps):
                if right_momentum_ok(
                    tuple(aa[a] for a, b in classes),
                    tuple(bb[b] for a, b in classes),
                    net,
                    d - 1,
                    n3,
                ):
                    passes += 1
                    matrices[m][i, j0] = 1
            if not passes:
                stats[d + 2, "right veto"] += 1
            if passes == len(maps) and not ambiguous:
                robust[i, j0] = 1

    def rank(mat):
        x, y = linear_sum_assignment(-mat)
        return int(mat[x, y].sum())

    snap.append([m.copy() for m in matrices])
    print(
        "degree",
        d + 2,
        "ranks each map",
        Counter(rank(m) for m in matrices),
        "robust",
        rank(robust),
        "stats",
        stats,
        flush=True,
    )


# Use union of all relabel maps for exclusions and intersection of unique
# gauge tensor tests for existence. Even ambiguous components enlarge
# the union, making each isolated-column certificate conservative.
A3 = np.maximum.reduce(snap[0])
A4 = np.maximum.reduce(snap[1])
assert srcs == {57, 61, 100}
assert not A3[:, 74].any() and not A3[:, 70].any()
assert set(np.where(A4[:, 74])[0]) == {57}
assert set(np.where(A4[:, 70])[0]) == {61}
assert set(np.where(A3[:, 91])[0]) == {100}
assert robust[57, 74] and robust[61, 70] and robust[100, 91]
print("isolated quartics 57--74, 61--70; isolated cubic 100--91", flush=True)

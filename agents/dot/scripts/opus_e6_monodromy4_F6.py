"""Degree-six source-span and gauge/right-momentum Hessian refinement.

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
    for stmt in ast.parse(Path(__file__).with_name("opus_e6_monodromy4_SM_D.py").read_text()).body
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
for ix in combinations_with_replacement(range(len(I)), 5):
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
assert len(srcs) == 11 and len(terms) == 38 and not srcs & set(I)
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

assert co == {(True, True, True, True, True): 38} and len(surv) == 11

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
            tuple(aa[a] for a, b in classes), tuple(bb[b] for a, b in classes), net, 3, n3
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

assert right_counts == {48: 38} and len(anysrc) == 11

tar = defaultdict(list)
for i in srcs:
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
matrices = [np.zeros((len(fields), len(fields)), dtype=int) for _ in maps]
robust = np.zeros((len(fields), len(fields)), dtype=int)
stats = Counter()
for d in range(1, 4):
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

assert all(np.array_equal(m, robust) for m in matrices)
assert rank(robust) == 9
assert robust[sorted(srcs), :].shape[0] == 11

assert set(np.where(robust[[58, 70, 74, 78, 82], :].any(axis=0))[0]) == {45, 49, 53}

srcs = sorted(srcs)
H = sp.Matrix.vstack(*(h for _, _, h in groups))
ww = [(1, 0), (-1, 1), (0, -1)]




def action(rep, w0, w1, i, j):
    E = e(i, j)
    if rep == (0, 0):
        return 0
    if rep == (1, 0):
        return E[ww.index(w1), ww.index(w0)]
    if rep == (0, 1):
        neg = [tuple(-t for t in w) for w in ww]
        return (-E.T)[neg.index(w1), neg.index(w0)]
    if rep == (1, 1):
        bs = [e(i, j) for i in range(3) for j in range(3) if i != j]
        ws = [
            tuple(ww[i][k] - ww[j][k] for k in range(2))
            for i in range(3)
            for j in range(3)
            if i != j
        ]
        # source and target weights unique, so not zero-weight Cartans.
        X = E * bs[ws.index(w0)] - bs[ws.index(w0)] * E
        match = bs[ws.index(w1)]
        return sum(X[k, l] * match[k, l] for k in range(3) for l in range(3))
    # source/target in other rep if rare requires explicit normalized representation
    raise ValueError(rep)


desc = lambda k, r, q: M[k, tuple(map(sp.Rational, r)), q][0]
rows = []
alphas = []
for alpha in roots:
    ha = tuple(H * sp.Matrix(alpha))
    gr = next(k for k in range(5) if any(ha[2 * k : 2 * k + 2]))
    assert all(not x for x in ha[: 2 * gr] + ha[2 * gr + 2 :])
    rlab = ha[2 * gr : 2 * gr + 2]
    aa, bb = next(
        (i, j)
        for i in range(3)
        for j in range(3)
        if i != j and tuple(ww[i][k] - ww[j][k] for k in range(2)) == rlab
    )
    coeff = sp.zeros(1, len(srcs))
    for kk, jj in enumerate(srcs):
        sec, r, q, *_ = fields[jj]
        for k, w in zip(I, v):
            ss, t, qq, *_ = fields[k]
            if ss != sec or t != r or tuple(x + y for x, y in zip(qq, alpha)) != q:
                continue
            rep, lab, n = desc(ss, t, qq)
            rep1, lab1, n1 = desc(sec, r, q)
            if rep != rep1:
                continue
            assert n == n1 == 1
            rep0 = tuple(rep[2 * gr : 2 * gr + 2])
            w0 = tuple(lab[2 * gr : 2 * gr + 2])
            w1 = tuple(lab1[2 * gr : 2 * gr + 2])
            coef = action(rep0, w0, w1, aa, bb)
            coeff[kk] += coef * sp.sqrt(w)
    if any(coeff):
        rows.append(coeff)
        alphas.append(alpha)
T = sp.Matrix.vstack(*rows) if rows else sp.zeros(0, len(srcs))
print("sources", srcs, "Ward rank", T.rank(), "matrix", T, flush=True)
for a, row in zip(alphas, rows):
    print("root", a, "Ward", [(i, x) for i, x in zip(srcs, row) if x], flush=True)

assert T.rank() == 1

H = sp.Matrix.vstack(*(h for _, _, h in groups))
G = sp.Matrix(j[2].tolist())
N = sp.Matrix.hstack(*(H * G).nullspace())
srcs = sorted(srcs)
V = {i: sp.sqrt(t) for i, t in zip(I, v)}


def species(f):
    k, r, q, *_ = fields[f]
    rep, lab, n = M[k, tuple(map(sp.Rational, r)), q][0]
    assert n == 1
    return k, tuple(map(sp.Rational, r)), tuple(N.T * sp.Matrix(q)), rep


def desc(f):
    k, r, q, *_ = fields[f]
    return M[k, tuple(map(sp.Rational, r)), q][0]


@lru_cache(None)
def invspace(rs):
    sel = [i for i, r in enumerate(rs) if r != (0, 0)]
    rr = tuple(rs[i] for i in sel)
    if not rr:
        return (), (), {(): sp.ones(1, 1)}
    W, E = zip(*(repdata(r) for r in rr))
    zero = [
        x
        for x in product(*(range(len(w)) for w in W))
        if all(sum(W[i][t][k] for i, t in enumerate(x)) == 0 for k in range(2))
    ]
    d = len(zero)
    rows = defaultdict(lambda: sp.zeros(1, d))
    for n, x in enumerate(zero):
        for i, t in enumerate(x):
            for j0 in (0, 1):
                for k in range(len(W[i])):
                    c = E[i][j0][k, t]
                    if c:
                        y = x[:i] + (k,) + x[i + 1 :]
                        rows[j0, y][n] += c
    mat = sp.Matrix.vstack(*rows.values()) if rows else sp.zeros(0, d)
    K = mat.nullspace()
    # zero weight basis -> coefficient vector in singlet tensor basis
    return sel, W, {x: sp.Matrix([[k[n] for k in K]]) for n, x in enumerate(zero)}


def invvec(rs, ws):
    sel, W, d = invspace(rs)
    xx = tuple(next(i for i, w in enumerate(W0) if w == ws[j]) for j, W0 in zip(sel, W))
    assert all(W0.count(ws[j]) == 1 for j, W0 in zip(sel, W))
    return d[xx]


def tensorvec(ordered):
    out = sp.ones(1, 1)
    dd = [desc(i) for i in ordered]
    for k in range(0, 10, 2):
        rs = tuple(tuple(rep[k : k + 2]) for rep, lab, n in dd)
        ws = tuple(tuple(lab[k : k + 2]) for rep, lab, n in dd)
        v = invvec(rs, ws)
        out = sp.kronecker_product(out, v)
    return out


by = defaultdict(list)
for ext, ix in terms:
    comp = [ext] + [I[k] for k in ix]
    spec = tuple(sorted(species(f) for f in comp))
    by[spec].append((ext, comp))
vectors = []
ranks = Counter()
for spc, ts in by.items():
    rows = {}
    for ext, comp in ts:
        # assignments of actual component fields to fixed multiplet slots.
        bins = defaultdict(list)
        for i in comp:
            bins[species(i)].append(i)
        l = [sorted(set(permutations(bins[s]))) for s in sorted(bins)]
        vec = None
        for xs in product(*l):
            seq = tuple(i for x in xs for i in x)
            assert tuple(species(i) for i in seq) == spc
            b = tensorvec(seq)
            vec = b if vec is None else vec + b
        amp = sp.prod(V[i] for i in comp[1:])
        val = vec * amp
        rows[ext] = rows[ext] + val if ext in rows else val
    dim = next(iter(rows.values())).cols
    mat = sp.Matrix.vstack(*(rows.get(i, sp.zeros(1, dim)) for i in srcs))
    ranks[mat.rank()] += 1
    vectors.append(mat)
S = sp.Matrix.hstack(*vectors)

print(
    "species multisets",
    len(by),
    "rank hist",
    ranks,
    "source span rank",
    S.rank(),
    "shape",
    S.shape,
    "Ward",
    (T * S).applyfunc(sp.simplify).is_zero_matrix,
    flush=True,
)

assert S.rank() == 10 and (T * S).applyfunc(sp.simplify).is_zero_matrix
hall = [srcs.index(i) for i in [58, 70, 74, 78, 82]]
assert S[hall, :].rank() == 4
print("Hall subset: source tensor span 4, lower-degree Hessian rank at most 3", flush=True)

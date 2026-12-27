"""Necessary charge/H/right-class twins, all canonical equal-level readings."""

import argparse
import pickle
from collections import Counter, defaultdict
from itertools import combinations

import sympy as sp
from opus_e6_repetition_embeddings import decomp

p = argparse.ArgumentParser()
p.add_argument("input")
p.add_argument("scan")
p.add_argument("norm")
p.add_argument("classes")
args = p.parse_args()
with open(args.input, "rb") as f:
    data = {j[0]: j for j in pickle.load(f)}
with open(args.scan, "rb") as f:
    ds = {j[0]: j[1] for j in pickle.load(f)}
with open(args.classes, "rb") as f:
    c, u, v, h, ls = pickle.load(f)
with open(args.norm, "rb") as f:
    rows = pickle.load(f)
summary = Counter()
tot = Counter()
for a, C, W, k3, k2, lo, ms, n in rows:
    if (k3, k2) != (2, 2):
        continue
    for b, (y, bad, cl) in ms.items():
        if bad:
            continue
        j = data[a]
        groups = ds[a]
        G = sp.Matrix(j[2].tolist())
        assert j[3] == data[next(iter(data))][3]
        cr = sp.zeros(2, 14)
        wr = sp.zeros(1, 14)
        for i, e in C.items():
            cr += groups[i][2] if e == 1 else groups[i][2][::-1, :]
        for i, e in W.items():
            wr += groups[i][2][:1, :]
        R = sp.Matrix.vstack(cr, wr)
        N = sp.Matrix.hstack(*(R * G).nullspace())
        inv = sp.Matrix.vstack(R, N.T).inv()
        Y = sp.Matrix([y])
        M = defaultdict(list)
        for sec, S in j[1].items():
            hist = defaultdict(Counter)
            for (q, r, p), n in S.items():
                if r[0] != -sp.S.Half or all(t == -sp.S.Half for t in r):
                    continue
                q = sp.Matrix(q)
                cen = tuple(N.T * q)
                lab = tuple(map(int, R * q))
                yy = (Y * q)[0]
                hist[tuple(map(sp.Rational, r)), cen, yy][lab] += n
            for (r, cen, yy), dist in hist.items():
                for rep, n in decomp(dist).items():
                    q = inv * sp.Matrix([*rep, *cen])
                    cls = (
                        tuple((row * q)[0] % mod for row, mod in ((c, 3), (u, 2), (v, 2)))
                        if sec == 1
                        else ()
                    )
                    rr = tuple(t - sp.S.Half for t in r[1:])
                    for _ in range(n):
                        M[rep, yy].append((sec, cen, rr, cls))
        U = M[(0, 1, 0), -sp.Rational(2, 3)]
        D = M[(0, 1, 0), sp.Rational(1, 3)]
        L = M[(0, 0, 1), -sp.S.Half]
        E = M[(0, 0, 0), sp.S.One]

        def tab(A, B):
            out = defaultdict(list)
            for i, (k, q, r, a0) in enumerate(A):
                for j, l in combinations(range(len(B)), 2):
                    s, p, t, b0 = B[j]
                    u, v, w, c0 = B[l]
                    classes = tuple(sorted(x for x in (a0, b0, c0) if x))
                    key = (
                        tuple(a + b + c for a, b, c in zip(q, p, v)),
                        tuple(a + b + c for a, b, c in zip(r, t, w)),
                        tuple(sorted((k, s, u))),
                        classes,
                    )
                    out[key].append((i, j, l))
            return out

        bar = tab(U, D)
        lep = tab(E, L)
        both = set(lep) & set(bar)
        lc = Counter()
        bc = Counter()
        for k in both:
            lc[k[2]] += len(lep[k])
            bc[k[2]] += len(bar[k])
        summary[tuple(sorted(lc.items())), tuple(sorted(bc.items()))] += 1
        tot["lep"] += sum(map(len, lep.values()))
        tot["bar"] += sum(map(len, bar.values()))
        tot["lep twin"] += sum(lc.values())
        tot["bar twin"] += sum(bc.values())
print("summary", summary, "totals", tot, flush=True)

assert summary == {((((3, 3, 3), 24),), (((3, 3, 3), 24),)): 48}
assert tot == {"bar": 23040, "lep": 17472, "lep twin": 1152, "bar twin": 1152}

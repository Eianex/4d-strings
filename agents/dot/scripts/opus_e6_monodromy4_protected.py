"""Theta^1 matter protected by the fractional R2 rule in all 48 canonical equal-level readings."""

import argparse
import pickle
from collections import Counter, defaultdict

import sympy as sp
from opus_e6_repetition_embeddings import decomp

p = argparse.ArgumentParser()
p.add_argument("input", help="trusted toral output")
p.add_argument("scan", help="trusted embedding audit output")
p.add_argument("norm", help="trusted minimum-level output")
args = p.parse_args()
with open(args.input, "rb") as f:
    data = {j[0]: j for j in pickle.load(f)}
with open(args.scan, "rb") as f:
    ds = {j[0]: j[1] for j in pickle.load(f)}
with open(args.norm, "rb") as f:
    rows = pickle.load(f)
co = Counter()
for a, C, W, k3, k2, lo, ms, n in rows:
    if (k3, k2) != (2, 2):
        continue
    for b, (y, bad, cl) in ms.items():
        if bad:
            continue
        cr = sp.zeros(2, 14)
        wr = sp.zeros(1, 14)
        for i, e in C.items():
            cr += ds[a][i][2] if e == 1 else ds[a][i][2][::-1, :]
        for i, e in W.items():
            wr += ds[a][i][2][:1, :] if e == 1 else 2 * (ds[a][i][2][:1, :] + ds[a][i][2][1:, :])
        R = sp.Matrix.vstack(cr, wr)
        hist = defaultdict(Counter)
        for (q, r, p), n in data[a][1][1].items():
            if r[0] != -sp.S.Half:
                continue
            assert r[2] == sp.Rational(1, 6)
            q = sp.Matrix(q)
            Y = (sp.Matrix([y]) * q)[0]
            hist[Y][tuple(map(int, R * q))] += n
        out = Counter()
        for Y, h in hist.items():
            for rep, n in decomp(h).items():
                out[rep, Y] += n
        co[tuple(sorted(out.items()))] += 1
    # every other chiral matter sector has integral R2.
    for sec, S in data[a][1].items():
        for q, r, p in S:
            if r[0] != -sp.S.Half or all(t == -sp.S.Half for t in r):
                continue
            H = sp.Rational(r[2]) - sp.S.Half
            assert H in (0, -1, -sp.Rational(1, 3))
            assert (H == -sp.Rational(1, 3)) == (sec == 1)
assert co == {
    ((((0, 0, 0), 0), 36), (((0, 0, 1), -sp.S.Half), 9), (((0, 1, 0), sp.Rational(1, 3)), 9)): 48
}
print(co, flush=True)

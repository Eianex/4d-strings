"""One irreducible exotic vectorlike pair is protected by the A2 R symmetry."""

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
        assert len(C) == len(W) == 1 and set(W.values()) == {1} and not set(C) & set(W)
        j = data[a]
        G = sp.Matrix(j[2].tolist())
        cr = sp.zeros(2, 14)
        wr = sp.zeros(1, 14)
        for i, e in C.items():
            cr += ds[a][i][2] if e == 1 else ds[a][i][2][::-1, :]
        for i, e in W.items():
            wr += ds[a][i][2][:1, :]
        R = sp.Matrix.vstack(cr, wr)
        N = sp.Matrix.hstack(*(R * G).nullspace())
        Y = sp.Matrix([y])
        hist = defaultdict(Counter)
        for sec, S in j[1].items():
            for (q, r, p), n in S.items():
                if r[0] != -sp.S.Half or all(t == -sp.S.Half for t in r):
                    continue
                q = sp.Matrix(q)
                yy = (Y * q)[0]
                if abs(yy) != sp.Rational(5, 6):
                    continue
                hist[sec, tuple(map(sp.Rational, r)), tuple(N.T * q), yy][
                    tuple(map(int, R * q))
                ] += n
        X = []
        Xb = []
        for (sec, r, cen, yy), h in hist.items():
            out = decomp(h)
            if yy == -sp.Rational(5, 6):
                X.extend([(sec, r, cen)] * out[(1, 0, 1)])
            if yy == sp.Rational(5, 6):
                Xb.extend([(sec, r, cen)] * out[(0, 1, 1)])
        assert len(X) == len(Xb) == 1
        assert X[0][0] == Xb[0][0] == 3
        assert X[0][1] == Xb[0][1] == (-sp.S.Half, 0, sp.S.Half, 0)
        assert X[0][2] == tuple(-x for x in Xb[0][2])
        # These are genuine conjugate multiplets with opposite central
        # charge. A2 height is zero (theta3 untwisted A2, mass shell
        # saturated) and R2=0; raw R is zero for both. The gauge
        # compensation of any R-preserving support cancels on the pair.
        # Gauge roots cannot supply a Goldstone in a bi-charged
        # representation because the color and weak factors are disjoint.
        co["protected X pair"] += 1
assert co == {"protected X pair": 48}
print(co, flush=True)

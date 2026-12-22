"""Exhaustive commuting SU(3) x SU(2) embeddings, ignoring hypercharge.

Use only the trusted local output of opus_e6_repetition_toral.py.
The required chiral index is necessary, not sufficient, for an SM model.
"""

import argparse
import itertools
import pickle
from collections import Counter
from functools import lru_cache

import sympy as sp


@lru_cache(None)
def char(a, b, c):
    V = Counter()
    # Gelfand-Tsetlin branching of SU3 to the diagonal torus.
    L = (a + b, b, 0)
    for u in range(b, a + b + 1):
        for v in range(b + 1):
            for t in range(v, u + 1):
                w = (t, u + v - t, sum(L) - u - v)
                for z in range(-c, c + 1, 2):
                    V[w[0] - w[1], w[1] - w[2], z] += 1
    assert sum(V.values()) == (a + 1) * (b + 1) * (a + b + 2) * (c + 1) // 2
    return V


def decomp(weights):
    s = weights.copy()
    out = Counter()
    while s:
        q = max(s, key=lambda q: (sum(q), q))
        n = s[q]
        assert min(q) >= 0, (q, s)
        for t, k in char(*q).items():
            assert s[t] >= k * n, (q, t, s[t], k * n)
            s[t] -= k * n
            if not s[t]:
                del s[t]
        out[q] += n
    return out


def one(job, expected_roots=24):
    a, spec, gram, F = job
    G = sp.Matrix(gram.tolist()).inv()
    zero = tuple([0] * G.rows)
    roots = Counter()
    for (q, r, p), n in spec[0].items():
        if r[0] == 1 and not any(r[1:]):
            roots[tuple(map(sp.Rational, q))] += n
    assert (
        roots.pop(zero) == 14
        and sum(roots.values()) == expected_roots
        and set(roots.values()) == {1}
    )
    # exact invariant charge space in the fully restored Cartan
    groups = []
    left = set(roots)
    while left:
        part = [min(left)]
        left.remove(part[0])
        for p in part:
            n = {q for q in left if (sp.Matrix([p]) * G * sp.Matrix(q))[0]}
            part += sorted(n)
            left -= n
        pos = [p for p in part if p > tuple(-x for x in p)]
        Q = [p for p in pos if not any(tuple(x - y for x, y in zip(p, r)) in pos for r in pos)]
        A = sp.Matrix(Q)
        N = A * G * A.T
        assert len(Q) in [1, 2] and len(part) == len(Q) * (len(Q) + 1)
        assert all((sp.Matrix([q]) * G * sp.Matrix(q))[0] == N[0, 0] for q in part)
        assert N == N[0, 0] * (
            sp.eye(1) if len(Q) == 1 else sp.Matrix([[1, -sp.S.Half], [-sp.S.Half, 1]])
        )
        H = sp.diag(*(2 / N[i, i] for i in range(len(Q)))) * A * G
        groups.append((len(Q), sp.Rational(2) / N[0, 0], H))
    print(a, "groups", [(r, k) for r, k, _ in groups], flush=True)
    W = Counter()
    H = sp.Matrix.vstack(*(h for _, _, h in groups))
    offsets = []
    p = 0
    for n, k, h in groups:
        offsets.append(tuple(range(p, p + n)))
        p += n
    for k in spec:
        for (q, r, _), n in spec[k].items():
            if r[0] == -sp.S.Half:
                lab = H * sp.Matrix(q)
                assert all(x.q == 1 for x in lab)
                W[tuple(map(int, lab))] += n
    A2 = [i for i, (r, _, _) in enumerate(groups) if r == 2]
    n = len(groups)
    tested = 0
    good = []
    best = 999
    hist = Counter()
    for c in itertools.product((0, 1, -1), repeat=len(A2)):
        if not any(c):
            continue
        C = {i: e for i, e in zip(A2, c) if e}
        # overall conjugation is allowed; count both orientations.
        unused = [i for i in range(n) if i not in C]
        for ch in itertools.product(*(range(3 if groups[i][0] == 2 else 2) for i in unused)):
            if not any(ch):
                continue
            w = {i: e for i, e in zip(unused, ch) if e}
            dist = Counter()
            for q, n0 in W.items():
                u, v = 0, 0
                for i, e in C.items():
                    x, y = (q[p] for p in offsets[i])
                    if e < 0:
                        x, y = y, x
                    u += x
                    v += y
                z = sum(
                    q[offsets[i][0]] if e == 1 else 2 * sum(q[j] for j in offsets[i])
                    for i, e in w.items()
                )
                dist[u, v, z] += n0
            rep = decomp(dist)
            ix = {
                p: rep[p] - rep[p[1], p[0], p[2]]
                for p in set(rep) | {(b, a, c) for a, b, c in rep}
                if p[0] > p[1]
            }
            # positive side of Dynkin conjugation: Q 3 (1,0) doublet +3,
            # antiquarks (0,1) singlet thus -6 in fundamental orientation.
            want = {(1, 0, 1): 3, (1, 0, 0): -6}
            err = sum(abs(ix.get(k, 0) - want.get(k, 0)) for k in set(ix) | set(want))
            ix = {k: v for k, v in ix.items() if v}
            best = min(err, best)
            tested += 1
            hist[ix.get((1, 0, 1), 0)] += 1
            if err == 0:
                good.append((C, w, ix))
    print(a, tested, "Qhist", dict(hist), "best", best, "good", good, flush=True)
    return a, groups, tested, hist, best, good


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("input", help="trusted local pickle produced by the toral script")
    args = parser.parse_args()
    with open(args.input, "rb") as f:
        results = [one(x) for x in pickle.load(f)]
    assert Counter((r[2], r[4], len(r[5])) for r in results) == {(464, 0, 15): 4, (758, 9, 0): 4}

"""Complete affine SM hypercharge and minimum-level enumeration for monodromy 2."""

import argparse
import pickle
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F

import sympy as sp
from opus_e6_mixed_hypercharge import VALUES, affine_forms, choose, reduce_case, substitute
from opus_e6_repetition_embeddings import one
from opus_e6_repetition_hypercharge import multiplets, signed_index


def branches(cs, n):
    """Retain the original coordinate map to distinguish metric minima."""
    seen, leaves = set(), set()
    ident = tuple((F(0),) + tuple(F(i == j) for j in range(n)) for i in range(n))

    def rec(state, trans):
        if not state:
            leaves.add(trans)
            return
        key = (tuple((k, tuple(sorted(rs.items()))) for k, rs in sorted(state.items())), trans)
        if key in seen:
            return
        seen.add(key)
        k = min(state, key=lambda k: (len(state[k]), k))
        for eq in choose(state[k]):
            j = next(i for i, t in enumerate(eq[1:], 1) if t)
            rec(reduce_case(state, eq, j), tuple(substitute(t, eq, j) for t in trans))

    rec(cs, ident)
    return leaves


def audit(job):
    a, groups, tested, _, best, good = one(job, expected_roots=18)
    assert [(r, k) for r, k, _ in groups] == [(2, 2)] * 3
    assert tested == 72 and best == 0 and len(good) == 6
    profiles = Counter()
    for color, weak, _ in good:
        assert len(color) == len(weak) == 1 and set(weak.values()) == {1}
        N, K, out = multiplets(job, groups, color, weak, 264, return_basis=True)
        index = signed_index(out)
        cs, v0, D = affine_forms(index, N.cols, return_map=True)
        sols = branches(cs, D.cols)
        assert sols
        candidates = {}
        for trans in sols:
            Z = sp.Matrix(trans)
            b = v0 + D * Z[:, 0]
            V = D * Z[:, 1:]
            if V.cols:
                b -= V * (V.T * K * V).inv() * V.T * K * b
            ky = (2 * b.T * K * b)[0]
            candidates[tuple(b)] = ky
        lo = min(candidates.values())
        assert lo == sp.Rational(10, 3)
        minima = [sp.Matrix(b) for b, ky in candidates.items() if ky == lo]
        assert len(minima) == 3
        c, w = next(iter(color)), next(iter(weak))
        cr, wr = groups[c][2], groups[w][2]
        if color[c] < 0:
            cr = cr[::-1, :]
        t8, p = N.gauss_jordan_solve((wr[0, :] + 2 * wr[1, :]).T)
        assert not len(p)
        for b in minima:
            for rep, rs in index.items():
                counts = Counter()
                for q, n in rs.items():
                    counts[(sp.Matrix([q]) * b)[0]] += n
                assert {x: n for x, n in counts.items() if n} == {
                    sp.Rational(x): n for x, n in VALUES.get(rep, {}).items()
                }
            y = N * b
            for sector in job[1].values():
                for (q, r, _), n in sector.items():
                    q = sp.Matrix(q)
                    cc, ww = cr * q, (wr * q)[0]
                    triality = (cc[0] + 2 * cc[1]) % 3
                    assert ((y.T * q)[0] + ww / 2 + triality / 3).q == 1
            neut = Counter()
            for q, n in out[0, 0, 0].items():
                u = sp.Matrix([q])
                if not (u * b)[0]:
                    neut[(u * t8)[0]] += n
            assert neut in ({-2: 6, 0: 80}, {2: 6, 0: 80})
            profiles[tuple(sorted(neut.items()))] += 1
        print(
            a, color, weak, "affine leaves", len(sols), "kY", lo, "minima", len(minima), flush=True
        )
    return profiles


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("input", help="trusted local pickle produced by opus_e6_monodromy2_toral")
    args = parser.parse_args()
    with open(args.input, "rb") as f:
        data = pickle.load(f)
    assert len(data) == 8
    with ProcessPoolExecutor(max_workers=8) as pool:
        result = sum(pool.map(audit, data), Counter())
    assert result == {((-2, 6), (0, 80)): 96, ((0, 80), (2, 6)): 48}
    print(result, flush=True)

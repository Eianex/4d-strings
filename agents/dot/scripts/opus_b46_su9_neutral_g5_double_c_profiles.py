"""Exact local right profile for all six C+C supports."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import product

import opus_b46_su9_neutral_g5_double_c as cc
import opus_b46_su9_neutral_g5_mixed_ca as mix
import sympy as sp
from opus_b46_su9_neutral_g5_double_c_census import PAIRS, A, B, X, Y, set_pair
from opus_b46_su9_neutral_g5_local_rank import cross_signature, dot_key, sub


def right_profiles(info, data, rb):
    """Determine the local right span for arbitrary regular exterior coordinates."""
    opts, C, K = rb
    _, legs, momenta, _, _ = data
    key = tuple(int(-1 - sum(H[j] for _, _, H in legs)) for j in range(3))
    target = tuple(-sum(m[j] for m in momenta) for j in range(6))
    assert all(x.denominator == 1 for x in target)
    key += tuple(map(int, target))
    assert all(x.denominator == 1 for bank in opts for _, mom in bank for x in mom)
    for pair in PAIRS:
        set_pair(*pair)
        inner = mix.S
        outer = tuple(sorted(set(range(18)) - set(inner), key=lambda j: (len(opts[j]), j)))
        outerkeys = tuple(tuple(dot_key((v,)) for v in opts[i]) for i in outer)

        @cache
        def count(k, remaining, options=outerkeys):
            if k == len(options):
                return int(not any(remaining))
            return sum(
                count(k + 1, sub(remaining, v))
                for v in options[k]
                if all(x >= y for x, y in zip(remaining[:3], v[:3], strict=True))
            )

        base = {q: F(info["right_base"][q[0]][q[1]]) for q in mix.PAIRS}
        norm = {q: base[q] + mix.WEIGHT[q] for q in mix.PAIRS}
        needed = F(-7, 2) - sum(base.values())
        assert needed.denominator == 1 and all(v.denominator == 1 for v in norm.values())
        pos = {0: 0, **mix.POS}
        groups = defaultdict(list)
        multiplicities = Counter()
        for ixs in product(*(range(len(opts[i])) for i in inner)):
            seq = dict(zip(inner, ixs, strict=True))
            factors = {(i, j): K[i, j, seq[i], seq[j]] for i, j in mix.PAIRS}
            if sum(e for _, e in factors.values()) != needed:
                continue
            charge = dot_key(opts[i][j] for i, j in seq.items())
            n = count(0, sub(key, charge))
            if not n:
                continue
            sig = cross_signature(K, opts, inner, outer, ixs)
            factor = sp.prod(C[i, j] for i, j in seq.items()) * sp.prod(
                sign * (pos[i] - pos[j]) ** int(e + norm[i, j])
                for (i, j), (sign, e) in factors.items()
            )
            groups[charge, sig].append(factor)
            multiplicities[charge, sig] += n
        count.cache_clear()
        assert [len(v) for v in groups.values()] == [3]
        assert list(multiplicities.values()) == [184437]
        for group in groups.values():
            p0 = sp.Poly(sp.simplify(sp.cancel(sp.Add(*group))), X, Y, A, B)
            bb = [sp.Poly(v, X, Y, A, B) for v in cc.RB]
            mon = set(p0.monoms()).union(*(set(x.monoms()) for x in bb))
            M = sp.Matrix([[x.coeff_monomial(k) for x in bb] for k in mon])
            r, _ = M.gauss_jordan_solve(sp.Matrix([p0.coeff_monomial(k) for k in mon]))
            r = tuple(map(sp.simplify, r))

            assert r[3] == (486 if pair[0] in (3, 11) and pair[1] in (11, 15) else 162)
            root = sp.sqrt(-3)
            expected = ((-1 + root) / 2, (-1 - root) / 2, (-1 - root) / 2, sp.S.One)
            assert all(sp.simplify(a / r[3] - b) == 0 for a, b in zip(r, expected, strict=True))
            print(pair, "3 local assignments × 61479 complements; common right profile", flush=True)


def main():
    info, _, data, _, _ = mix.context()
    eps, co = mix.opt_coeff(data[3])
    rb = mix.factors(data[1], data[2], data[3], data[4], (11, 15, 3), eps, co[0])
    right_profiles(info, data, rb)


if __name__ == "__main__":
    main()

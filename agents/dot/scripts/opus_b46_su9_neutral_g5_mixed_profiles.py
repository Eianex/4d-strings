"""Local right shell profiles for all six noncrossed mixed C+A supports."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import product

import opus_b46_su9_neutral_g5_mixed_census as cs
from opus_b46_su9_neutral_g5_local_rank import cross_signature, dot_key, sub


def main():
    s = cs.sp
    m = cs.mix
    info, _, data, _, _ = m.context()
    eps, co = m.opt_coeff(data[3])
    opts, C, K = m.factors(data[1], data[2], data[3], data[4], (11, 15, 3), eps, co[0])
    _, legs, p, _, _ = data
    key = tuple(int(-1 - sum(H[j] for _, _, H in legs)) for j in range(3))
    target = tuple(-sum(x[j] for x in p) for j in range(6))
    assert all(x.denominator == 1 for x in target)
    key += tuple(map(int, target))
    assert all(x.denominator == 1 for bank in opts for _, mom in bank for x in mom)
    rightbasis = (
        cs.A * cs.Y * (cs.X - cs.Y),
        cs.Y**2 * (cs.X - cs.A),
        cs.A * (cs.X - cs.Y) * (cs.X + cs.Y),
        cs.Y * (-cs.A * cs.Y + cs.X**2),
    )
    for ma in cs.NONCROSS:
        cs.set_pair(*ma)
        inner = m.S
        outer = tuple(sorted(set(range(18)) - set(inner), key=lambda j: (len(opts[j]), j)))
        outeropts = tuple(tuple(dot_key((v,)) for v in opts[i]) for i in outer)

        @cache
        def comp(k, raw, options=outeropts):
            if k == len(options):
                return int(not any(raw))
            return sum(
                comp(k + 1, sub(raw, v))
                for v in options[k]
                if all(x >= y for x, y in zip(raw[:3], v[:3], strict=True))
            )

        base = {q: F(info["right_base"][q[0]][q[1]]) for q in m.PAIRS}
        norm = {q: base[q] + m.WEIGHT[q] for q in m.PAIRS}
        needed = F(-7, 2) - sum(base.values())
        assert needed.denominator == 1 and all(v.denominator == 1 for v in norm.values())
        pos = {0: 0, **m.POS}
        groups = defaultdict(list)
        size = Counter()
        for ixs in product(*(range(len(opts[i])) for i in inner)):
            seq = dict(zip(inner, ixs, strict=True))
            g = {(i, j): K[i, j, seq[i], seq[j]] for i, j in m.PAIRS}
            if sum(e for sg, e in g.values()) != needed:
                continue
            charge = dot_key(opts[i][j] for i, j in seq.items())
            n = comp(0, sub(key, charge))
            if not n:
                continue
            sig = cross_signature(K, opts, inner, outer, ixs)
            fac = s.prod(C[i, j] for i, j in seq.items())
            fac *= s.prod(
                sg * (pos[i] - pos[j]) ** int(e + norm[i, j]) for (i, j), (sg, e) in g.items()
            )
            groups[charge, sig].append(fac)
            size[charge, sig] += n
        assert list(map(len, groups.values())) == [21]
        assert list(size.values()) == [163296]
        print(ma, "21 local options × 7776 exterior options", flush=True)
        for g in groups.values():
            p0 = s.Poly(s.cancel(s.Add(*g)), cs.X, cs.Y, cs.A, cs.B)
            bb = [s.Poly(v, cs.X, cs.Y, cs.A, cs.B) for v in rightbasis]
            mon = set(p0.monoms()).union(*(set(x.monoms()) for x in bb))
            M = s.Matrix([[x.coeff_monomial(k) for x in bb] for k in mon])
            r, _ = M.gauss_jordan_solve(s.Matrix([p0.coeff_monomial(k) for k in mon]))
            assert any(r)
            assert s.simplify(r[0] + r[2]) == s.simplify(r[1] + r[3] - r[0]) == 0


if __name__ == "__main__":
    main()

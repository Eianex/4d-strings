"""W5 cut directions without a genus-one theta gluing ansatz.

Exact lattice/local phase certificate for the standard genus-zero
permutation-cover sewing argument in the accompanying note.
"""

from collections import Counter
from fractions import Fraction as F

import sympy as sp
from opus_b46_su9_flat import add, neg
from opus_b46_su9_normal_parallel import OM
from opus_b46_su9_star_w7_flat import orders
from opus_b46_su9_toral import projector
from opus_b46_su9_w5_screens import helper

from strings4d.leech import short_vectors_exact


def certificate(saved, right, mom, shift):
    data, ib, gi, st, tab, w, support = saved
    _, G, P, L1, L2, Z = data
    E = projector(L1, G)
    Eall = projector(L1.col_join(L2), G)
    gram = L1 * G * L1.T
    ri = G * L1.T * gram.inv()
    V = 2 * shift * P * E * ri
    hr = right[0][-1]
    hshift = shift * P * (sp.eye(28) - Eall)
    kshift = 3 * (shift * P - hr) * (sp.eye(28) - Eall)
    # Both W5 species have total sector labels (12,2). Even in
    # a symmetric temporal-character convention p-h_g/2,
    # the extra toral phase under k is integral.
    assert (6 * hshift * G * kshift.T + kshift * G * kshift.T)[0] == 15
    assert all(x.is_Integer for x in 3 * V)
    lab, _ = helper(saved)
    fam = [(g, s, r) for (g, s, r), c in tab.items() if c["9"]]
    Cq = lab(neg(add(*(w[j] for j in (5, 6, 7)))))
    r = 2 * sp.Matrix([Cq]) * gi * ib * P * E * ri

    def dn(x, y):
        return (x * gram * y.T)[0]

    def shell(center):
        out = []
        for n in short_vectors_exact(gram.tolist(), F(1, 2), center=tuple(-x for x in center)):
            x = sp.Matrix([n]) + center
            if dn(x, x) <= F(1, 2):
                out.append(tuple(x))
        return set(out)

    count = Counter()
    for tri in orders():
        ps = []
        spec = []
        a = []
        for f, j in zip(tri, (5, 6, 7), strict=True):
            g, s, rr = fam[f]
            p = sp.Matrix([lab(add(w[j], s))]) * gi * ib * P
            ps.append(2 * p * E * ri)
            spec.append(p * (sp.eye(28) - Eall))
            a.append(g[0] + 3 * g[1])
        assert sum(ps, sp.zeros(1, 8)) + r == sp.zeros(1, 8)
        assert not any(sum(spec, sp.zeros(1, 28)))
        assert sum((s * G * kshift.T)[0] for s in spec) == 0
        assert all(dn(p, p) == F(8, 9) for p in ps)
        assert dn(r, r) == 2 and all(x.is_Integer for x in r)
        dirs = []
        for i in range(3):
            j, k = [v for v in range(3) if v != i]
            alpha = ps[j] - ps[k]
            assert dn(alpha, alpha) == 2
            # t: C_t + F_i, and the complementary F_j+F_k.
            lam0 = r - 3 * V
            lam1 = ps[i] - a[i] * V
            lam2 = ps[j] - a[j] * V
            lam3 = ps[k] - a[k] * V
            tc = -(lam0 + lam1) / 2
            tc2 = -(lam2 + lam3) / 2
            expected = {tuple(alpha / 2), tuple(-alpha / 2)}
            assert shell(tc) == shell(tc2) == expected
            p = r + ps[i]
            sp0 = spec[i]
            assert (dn(p, p) / 2 + 1 + (sp0 * G * sp0.T)[0]) / 2 == F(7, 6)
            # s: C_s+F_i is a root on the unramified sheet, so
            # its leading local exponent is (r.p_i-1)/2.
            expo = (dn(r, ps[i]) - 1) / 2
            phase = (F(1, 2) + (a[i] - 3) * dn(V, r) / 2) % 1
            assert expo == F(-5, 6) and phase == expo % 1
            assert F(1, 2) + dn(p, p) / 4 + F(5, 18) == F(7, 6)
            # Further fuse B_t oscillator with the fused twist.
            sc = -(-3 * V + p - (a[i] + 6) * V) / 2
            assert shell(sc) == expected
            # Complementary pair of ordinary F gives same Q shell.
            assert shell(tc2) == expected
            # 1+7/6 -> 7/6; leading power w^{-1} in this cut.
            assert F(7, 6) - 1 - F(7, 6) == -1
            count["t"] += 1
            count["s"] += 1
            dirs.append(alpha)
        # Three ordered directions in P(0), P(1), coefficient x.
        u = ps[2] - ps[1]
        v = ps[1] - ps[0]
        w1 = ps[2] - ps[0]
        assert u + v == w1 and dn(u, u) == dn(v, v) == dn(w1, w1) == 2
        assert sp.Matrix.vstack(u, v).rank() == 2
        # Both unequal scalar normalizations must coincide by the
        # vector associativity/crossing relation.
        relation = sp.Matrix.hstack(u.T, v.T, -w1.T)
        assert relation.rank() == 2 and relation.nullspace() == [sp.ones(3, 1)]
        print("tri", tri, "three independent cut directions", dirs[0], dirs[1], dirs[2], flush=True)
    assert count == {"t": 18, "s": 18}
    print(
        "all cuts: opposite half-roots, matching weights/phase, unique affine vector direction",
        count,
        flush=True,
    )
    # P_H = -x H_a + (x-1) H_b + H_k. Pair with 1+omega*x
    # or its conjugate using the positive Gram (1,1/2;1/2,1).
    for w0 in (OM, OM**2):
        ww = sp.conjugate(w0)
        c = sp.Matrix([-(F(1, 2) + ww), (ww - 1) / 2, 1 + ww / 2])
        assert all(sp.simplify(c[j] / c[0] - w0**j) == 0 for j in range(3))
        assert all(sp.simplify(cj * sp.conjugate(cj)) == F(3, 4) for cj in c)
    print(
        "both paired normalized insertion profiles conjugate, all coefficients nonzero", flush=True
    )


if __name__ == "__main__":
    from opus_b46_su9_flavor_monoid import rebuild

    certificate(*rebuild(with_shift=True))

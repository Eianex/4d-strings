"""Conditional genus-two affine cover diagnostics for the two W6 sources.

Six left exchanges in the t species, four in s. We verify the
candidate half-characteristic, its stabilizer, and factorization
at separations of three branch points. No integrated amplitude.
"""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations

import sympy as sp
from opus_b46_su9_flat import add, neg
from opus_b46_su9_flavor_monoid import spectrum
from opus_b46_su9_toral import projector
from opus_b46_su9_w5_screens import helper

# isort: split
from strings4d.leech import short_vectors_exact


def cover2(saved, right, mom, shift):
    sing, solve, fam = spectrum(saved, right, mom)
    q, _ = helper(saved)
    data, ib, gi, st, tab, w, support = saved
    _, G, P, L1, L2, Z = data
    E = projector(L1, G)
    Et = projector(L1 + L2, G)
    g = L1 * G * L1.T
    ri = G * L1.T * g.inv()
    V = 2 * shift * P * E * ri
    r = 2 * sp.Matrix([q(neg(add(*(w[j] for j in (5, 6, 7)))))]) * gi * ib * P * E * ri

    def dn(x, y):
        return (x * g * y.T)[0]

    roots = [
        sp.Matrix([u])
        for u in short_vectors_exact(g.tolist(), 2)
        if dn(sp.Matrix([u]), sp.Matrix([u])) == 2
    ]
    assert len(roots) == 240
    from functools import cache

    @cache
    def shell(center):
        a = sp.Matrix([center])
        vs = []
        for n in short_vectors_exact(g.tolist(), 2, center=tuple(-t for t in a)):
            x = sp.Matrix([n]) + a
            vs.append((dn(x, x), x))
        mi = min(n for n, v in vs)
        return mi, [v for n, v in vs if n == mi]

    def grad(a, b):
        m, vs = shell(tuple(a))
        ph = []
        for v in vs:
            n = 4 * dn(v, b)
            assert n.is_Integer
            ph.append(sp.I ** int(n % 4))
        sc = sp.simplify(sum(ph))
        ve = sum((p * v for p, v in zip(ph, vs, strict=True)), sp.zeros(1, 8)).applyfunc(
            sp.simplify
        )
        return m, len(vs), sc, ve

    # Six Weierstrass points, base at B_t. Nonzero differences
    # are an azygetic set of five half-periods, in order (a1,a2,b1,b2).
    Hs = ((0, 0, 0, 0), (1, 0, 0, 0), (0, 0, 1, 0), (1, 1, 1, 0), (1, 0, 1, 1), (1, 1, 1, 1))
    for i, j in combinations(range(1, 6), 2):
        assert sum(Hs[i][k] * Hs[j][k + 2] + Hs[i][k + 2] * Hs[j][k] for k in range(2)) % 2 == 1
    for si, tri in ((15, (0, 1, 6)), (18, (0, 3, 5))):
        sg, ss, sh, _, _, _ = sing[si]
        assert (sg[0] + 3 * sg[1]) == 3
        pp = []
        spec = []
        a = []
        for f, j in zip(tri, (5, 6, 7), strict=True):
            gg, s, hh = fam[f]
            p = sp.Matrix([q(add(w[j], s))]) * gi * ib * P
            pp.append(2 * p * E * ri)
            spec.append(p * (sp.eye(28) - Et))
            a.append(gg[0] + 3 * gg[1])
        assert sum(pp, sp.zeros(1, 8)) + r == sp.zeros(1, 8)
        assert sum(spec, sp.zeros(1, 28)) + sp.Matrix([ss]) == sp.zeros(1, 28)
        # t-species has branch labels B,C,S,F0,F1,F2.
        ps = [sp.zeros(1, 8), r, sp.zeros(1, 8), *pp]
        spc = [sp.zeros(1, 28), sp.zeros(1, 28), sp.Matrix([ss]), *spec]
        ll = [-3 * V, r - 3 * V, -3 * V] + [p - ai * V for p, ai in zip(pp, a, strict=True)]
        assert all(x.is_Integer for v in ll for x in v)
        assert all(x % 2 == 0 for x in sum(ll, sp.zeros(1, 8)))
        # Pair shells on the actual six branch points, ignoring the
        # Cartan oscillator at B (lower bound, not a physical pole).
        pairs = {}
        for i, j in combinations(range(6), 2):
            m, vs = shell(tuple(-(ll[i] + ll[j]) / 2))
            s = spc[i] + spc[j]
            hl = (dn(ps[i] + ps[j], ps[i] + ps[j]) / 2 + 2 * m + (s * G * s.T)[0]) / 2
            pairs[i, j] = hl
        assert pairs[0, 1] == 1 and pairs[0, 2] == F(1, 2)
        assert all(h > 1 for ij, h in pairs.items() if ij not in ((0, 1), (0, 2)))
        print("W6 t pair left shell bounds", si, pairs, flush=True)
        # Candidate standard affine trace: half-period coordinates
        # of the seed vertices and affine cycle shifts complete to
        # a_I,b_I = sum(lambda_j h_j,I)/2 modulo lattice.
        ch = [
            sum((h[i] * lam for h, lam in zip(Hs, ll, strict=True)), sp.zeros(1, 8)) / 2
            for i in range(4)
        ]
        assert sum(4 * dn(ch[i], ch[i + 2]) for i in range(2)) % 2 == 1
        stabilizer = [u for u in roots if all(dn(u, 2 * v) % 2 == 0 for v in ch)]
        assert len(stabilizer) == 32 and sp.Matrix.vstack(*stabilizer).rank() == 6
        for i, j in combinations(range(3), 2):
            assert all(dn(pp[i] - pp[j], u) == 0 for u in stabilizer)
        assert sp.Matrix.vstack(*stabilizer, pp[0] - pp[1], pp[0] - pp[2]).rank() == 8
        # A lattice reflection fixes both handle gradients, with no
        # residual character: a_I.u, b_I.u are integral and hence
        # the shift of b_I has integral pairing with a_I.
        for u in stabilizer:
            assert all(dn(u, v).is_Integer for v in ch)
        print(
            "W6 t genus2 odd, 32 stabilizer roots rank6, gradient span two seed differences",
            si,
            flush=True,
        )

        # Separating degeneration into two tori with three external
        # branch points each, and a common node. Local parity equals
        # sum of pair products of the three lambda labels (the node
        # label is their sum modulo 2E8).
        def par(group, ll=ll):
            return sum(dn(ll[i], ll[j]) for i, j in combinations(group, 2)) % 2

        count = Counter()
        triple_cut = []
        for i, j in combinations(range(1, 6), 2):
            a0 = (0, i, j)
            b0 = tuple(k for k in range(6) if k not in a0)
            pa, pb = par(a0), par(b0)
            assert pa + pb == 1
            count[pa, pb] += 1
            if pa != 1:
                continue
            assert i >= 3 and j >= 3
            # Choose odd handle's a cycle around the two Fs and b
            # cycle through B and one F. Its half-root is p_i-p_j.
            alpha = ps[i] - ps[j]
            ac = -(ll[i] + ll[j]) / 2
            bc = -(ll[0] + ll[i]) / 2
            assert all(x.is_Integer for x in ac - alpha / 2)
            m, n, scalar, vector = grad(ac, bc)
            assert m == F(1, 2) and n == 2 and scalar == 0 and any(vector)
            assert any(vector) and all(
                dn(vector, u) == 0 for u in roots if dn(u, alpha) == 0 and dn(u, 2 * bc) % 2 == 0
            )
            assert dn(alpha, alpha) == 2
            # Complement C,S,F_k. The two half-characteristics in
            # this even handle are represented by orthogonal roots.
            k = next(k for k in b0 if k >= 3)
            ae = -(ll[1] + ll[2]) / 2
            be = -(ll[1] + ll[k]) / 2
            me, ne, se, ve = grad(ae, be)
            assert me == F(1, 2) and ne == 2 and se in (-2, 2) and not any(ve)
            # Lower bound on exchange intermediate left weight of
            # B + two Fs, before oscillator projection.
            z = spc[i] + spc[j]
            hl = F(1, 2) + dn(ps[i] + ps[j], ps[i] + ps[j]) / 4 + (z * G * z.T)[0] / 2
            assert hl > 1
            triple_cut.append(hl)
            print(
                "odd B handle",
                si,
                (i, j),
                "odd theta gradient along",
                i,
                "minus",
                j,
                "even scalar leading",
                se,
                "intermediate hL",
                hl,
                flush=True,
            )
        assert count == {(0, 1): 7, (1, 0): 3}
        print("separating cuts", si, count, "B-odd weights", triple_cut, flush=True)
        # s species: C_s+F_i fuses in its genus-one cover. B is
        # replaced by S as pseed=0 branch, and A_s is the
        # untwisted odd Cartan current. This gives the same odd
        # residue characteristic as #687, with S instead of B.
        for i in range(3):
            j, k = [v for v in range(3) if v != i]
            l0 = -3 * V
            li = pp[i] + r - (a[i] + 6) * V
            lj = pp[j] - a[j] * V
            ac = -(l0 + li) / 2
            bc = -(l0 + lj) / 2
            assert 4 * dn(ac, bc) % 2 == 1
            m, n, sc, ve = grad(ac, bc)
            assert m == F(1, 2) and n == 2 and sc == 0 and any(ve)
            assert all(x.is_Integer for x in ac - (pp[j] - pp[k]) / 2)
        print("W6 s three C_s+F residues odd as well", si, flush=True)


if __name__ == "__main__":
    from opus_b46_su9_flavor_monoid import rebuild

    saved, right, mom, shift = rebuild(with_shift=True)
    cover2(saved, right, mom, shift)

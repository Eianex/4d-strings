"""Ward data and the three-PCO right blocks of the three untwisted W6 fibres."""

from fractions import Fraction as F
from itertools import permutations, product

import sympy as sp
from opus_b46_su9_flat import A, B, add, neg
from opus_b46_su9_flavor_monoid import rebuild, spectrum
from opus_b46_su9_s_cover import current_components
from opus_b46_su9_toral import projector
from opus_b46_su9_w5_screens import helper

# isort: split
from strings4d.front_a3 import Z6II_V

# isort: split
from strings4d.leech import short_vectors_exact

FIBRES = {2: (0, 2, 8), 5: (4, 5, 6), 8: (1, 3, 7)}
PERM = ((1, 0, 3, 2, 4, 5, 6, 8, 7), (0, 4, 2, 5, 1, 3, 7, 6, 8))


def inputs(saved, right, mom):
    sing, _, fam = spectrum(saved, right, mom)
    q, _ = helper(saved)
    w = saved[5]
    ha = (F(-1, 2), 0, F(-1, 2))
    cq = q(neg(add(*(w[j] for j in (5, 6, 7)))))
    _, G, _, _, _, _, rb, hr = right[0]
    rg = -rb * G * rb.T
    shift = hr * G * rb.T * (rb * G * rb.T).inv()

    def label(f, j):
        g, ss, r = fam[f]
        return g, q(add(w[j], ss)), tuple(v - F(1, 2) for v in r)

    for perm, target in zip(PERM, ((8, 5, 2), (2, 8, 5)), strict=True):
        assert [tuple(perm[f] for f in t) for t in FIBRES.values()] == [FIBRES[i] for i in target]
    D = {}
    for i, ids in FIBRES.items():
        g, s, h, *_ = sing[i]
        assert g == (0, 0) and h[1] == -1
        fs = [label(f, j) for f, j in zip(ids, (5, 6, 7), strict=True)]
        for gc, ga in ((A, B), (B, A)):
            legs = [(g, q(s), h), (gc, cq, ha), *fs, (ga, (0,) * 14, ha)]
            pp = []
            for sector, ch, he in legs:
                (p,) = mom[sector, ch, he]
                pp.append(p)
            hrem = tuple(1 + sum(v[2][k] for v in legs) for k in range(3))
            assert hrem == (-1, -1, -1)
            assert all(sum(x[0][j] for x in legs) % m == 0 for j, m in enumerate((6, 2)))
            r = neg(add(*pp))[:2] + (0,) * 4
            assert (-sp.Matrix([r]) * rg * shift.T)[0] % 1 == (-Z6II_V[2]) % 1
            # Odd affine label j+3e is the E8 exchange.
            assert sum((j + 3 * e) % 2 for (j, e), _, _ in legs) == 4
            D[i, gc] = (legs, pp)
    print("Both crossed species have four E8 branches and one PCO per plane", flush=True)
    return D, rg


def signature(legs, pp, rg, currents):
    def dot(v, w):
        return (sp.Matrix([v]) * rg * sp.Matrix(w))[0]

    r1, r3 = currents
    total = neg(add(*pp))
    a2 = total[:2] + (0,) * 4
    d4 = (0, 0) + total[2:]
    assert dot(a2, a2) == dot(d4, d4) == 2
    roots = [(v, a2, k) for v, k in product(r1, r3) if add(v, k) == d4]
    assert len(roots) == 3
    mats = []
    for a, b, c in roots:
        assert dot(a, c) == -1 and dot(a, b) == dot(c, b) == 0
        mats.append((r1[a] * r3[c] - r3[c] * r1[a]).applyfunc(sp.simplify))
    ix = next((i, j) for i, j in product(range(8), repeat=2) if mats[0][i, j])
    weights = [sp.simplify(m[ix] / mats[0][ix]) for m in mats]
    out = {}
    for r, c, m in zip(roots, weights, mats, strict=True):
        assert (m - c * mats[0]).applyfunc(sp.simplify) == sp.zeros(8)
        assert sp.simplify(c * sp.conjugate(c)) == 1
        e = tuple(
            tuple(dot(p, v) + z[2][k] + 1 for p, z in zip(pp, legs, strict=True))
            for k, v in enumerate(r)
        )
        assert all(t.is_Integer and t >= 0 for es in e for t in es)
        out[e] = c
    assert len(out) == 3
    return out


def polynomial(sig):
    y, z, u, x, a, b = sp.symbols("y z u x a b")
    var = (y, z, u)

    def poly(t):
        return sp.Poly(t, y, z, u, x, a, b, extension=sp.sqrt(-3))

    # From dot(r1,r3)=-1 and independent A2, ghost powers
    # are (-1,-2,-1) for the (1,2),(1,3),(2,3) pairs.
    num = poly(0)
    for es, c in sig.items():
        k = poly(c * (y - z) * (z - u))
        for v, ee in zip(var, es, strict=True):
            for p, e in zip((b, 0, x, a, None, 1), ee, strict=True):
                if p is not None and e:
                    k *= poly((v - p) ** e)
        num += k
    expr = num.as_expr()
    num = sum(
        (poly(expr.xreplace(dict(zip(var, p, strict=True)))) for p in permutations(var)), poly(0)
    )
    q, rem = num.div(poly((y - z) ** 2 * (y - u) ** 2 * (z - u) ** 2))
    assert rem.is_zero
    assert not q.as_expr().has(y, z, u)
    return q.as_expr()


def check(D, rg):
    comps = current_components()
    grams = []
    sigs = {}
    for (i, s), (legs, pp) in D.items():
        H = sp.Matrix([v[2] for v in legs])
        H[0, :] += sp.ones(1, 3) / 2
        H[5, :] += sp.ones(1, 3) / 2
        gh = sp.Matrix([-F(1, 2), -1, -1, -1, -1, -F(1, 2)])
        ss = sp.zeros(6)
        ss[0, 5] = ss[5, 0] = -F(1, 2)
        P = sp.Matrix(pp)
        grams.append(P * rg * P.T + H * H.T - gh * gh.T + ss)
        for k, r in enumerate(comps):
            sigs[i, s, k] = signature(legs, pp, rg, r)
    assert all(m == grams[0] for m in grams)
    p = (0, 1, 3, 2, 4, 5)
    assert grams[0].extract(p, p) == grams[0]
    a, b, x = sp.symbols("a b x")
    for s, k in product((A, B), (0, 1)):
        sig = sigs[2, s, k]
        assert all(sigs[i, s, k] == sig for i in FIBRES)
        zeta = (1 + (-1) ** (k + (s == B)) * sp.sqrt(-3)) / 2
        assert sp.expand(polynomial(sig) - b * (b - 1) * (x - zeta * a)) == 0
        print("U right block", s, k, "b(b-1)(x-zeta*a), zeta", zeta, flush=True)


def closed_cuts(weights, labs, gram, V, r):
    # Standard affine-cover characteristics, after fusing the ordinary
    # adjoint/anti84 into the selected F leg. This is not a correlator.
    def dn(a, b):
        return (a * gram * b.T)[0]

    def minimum(c):
        norms = []
        for n in short_vectors_exact(gram.tolist(), 1, center=tuple(-x for x in c)):
            x = sp.Matrix([n]) + c
            norms.append(dn(x, x))
        z = min(norms)
        return z, norms.count(z)

    even = sp.zeros(1, 8)
    for j in range(3):
        k = next(i for i in range(3) if i != j)
        for t in (0, 1):
            la = [r if t == 0 else even, *weights]
            la = [p - b * V for p, b in zip(la, [3, *labs], strict=True)]
            la[j + 1] += -6 * V + (r if t else even)
            assert all(x.is_Integer for v in la for x in v)
            assert all(x.is_Integer for x in sum(la, sp.zeros(1, 8)) / 2)
            a = -(la[0] + la[j + 1]) / 2
            b = -(la[0] + la[k + 1]) / 2
            assert (4 * dn(a, b)) % 2 == 1
            targets = [(F(1, 2), 2)] * 3 if t == 0 else [(F(1, 2), 2), (1, 16), (1, 16)]
            assert [minimum(c) for c in (a, b, a + b)] == targets


def left_cover(saved, right, mom, shift):
    sing, _, fam = spectrum(saved, right, mom)
    lab, _ = helper(saved)
    data, ib, gi, _, _, w, _ = saved
    _, G, P, L1, L2, _ = data
    E = projector(L1, G)
    Et = projector(L1 + L2, G)
    gram = L1 * G * L1.T
    ri = G * L1.T * gram.inv()
    V = 2 * shift * P * E * ri
    q = lab(neg(add(*(w[j] for j in (5, 6, 7)))))
    r = 2 * sp.Matrix([q]) * gi * ib * P * E * ri
    assert (r * gram * r.T)[0] == 2
    for i, ids in FIBRES.items():
        sv = sp.Matrix([sing[i][1]])
        assert not any(sv * Et)
        weights = []
        toral = []
        labs = []
        for f, j in zip(ids, (5, 6, 7), strict=True):
            g, ss, _ = fam[f]
            a = sp.Matrix([lab(add(w[j], ss))]) * gi * ib * P
            weights.append(2 * a * E * ri)
            toral.append(a * (sp.eye(28) - Et))
            labs.append(g[0] + 3 * g[1])
        assert labs == [1, 1, 7]
        assert sum(weights, sp.zeros(1, 8)) + r == sp.zeros(1, 8)
        m = sp.Matrix.vstack(*toral, sv)
        g = m * G * m.T
        assert g[:3, :3] == sp.eye(3) / 2 + sp.ones(3) / 18
        assert g[:3, 3] == -sp.ones(3, 1) * F(2, 3) and g[3, 3] == 2
        closed_cuts(weights, labs, gram, V, r)
    print("18 closed affine cuts: odd, but the three half-coset shell spectra differ", flush=True)


if __name__ == "__main__":
    data = rebuild(with_shift=True)
    check(*inputs(*data[:3]))
    left_cover(*data)

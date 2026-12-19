"""Complete three-PCO right blocks for the two W6 source channels.

No left-cover integration or normalization is inferred from this
calculation. Root cocycles are fixed via nested signed Lie brackets.
"""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product

import sympy as sp
from opus_b46_su9_flat import A, B, add, neg
from opus_b46_su9_flavor_monoid import spectrum
from opus_b46_su9_s_cover import current_components
from opus_b46_su9_w5_screens import helper


def screen(saved, right, mom):
    sing, solve, fam = spectrum(saved, right, mom)
    q, _ = helper(saved)
    w = saved[5]
    _, G, _, _, _, _, rb, hr = right[0]
    rg = -rb * G * rb.T
    hA = (F(-1, 2), F(0), F(-1, 2))
    cq = q(neg(add(*(w[j] for j in (5, 6, 7)))))
    y, z, u = sp.symbols("y z u")
    x, a, b = sp.symbols("x a b")
    var = (y, z, u)
    pos = (b, 0, x, a, None, 1)
    gen = (y, z, u, x, a, b)

    def poly(t):
        return sp.Poly(t, *gen, extension=sp.sqrt(-3))

    den = poly((y - z) ** 2 * (y - u) ** 2 * (z - u) ** 2)

    def dot(a, b):
        return (sp.Matrix([a]) * rg * sp.Matrix(b))[0]

    def comm(A, B):
        return (A * B - B * A).applyfunc(sp.simplify)

    out = {}
    grams = {}
    for sign, (r1, r3) in enumerate(current_components()):
        for si, tri in ((15, (0, 1, 6)), (18, (3, 5, 0))):
            g, ss, h, r, d, p = sing[si]
            L = [(g, q(ss), h)]
            for f, j in zip(tri, (5, 6, 7), strict=True):
                g0, sg, r = fam[f]
                L.append((g0, q(add(w[j], sg)), tuple(x - F(1, 2) for x in r)))
            for gc in (A, B):
                ga = gc
                legs = L[:1] + [(gc, cq, hA)] + L[1:] + [(ga, (0,) * 14, hA)]
                pp = [next(iter(mom[g, q, h])) for g, q, h in legs]
                # Scalar vertex H; fix two fermions (spectator and
                # adjoint), with PCO at generic independent positions.
                hh = sp.Matrix([h for g, q, h in legs])
                hh[0, :] += sp.ones(1, 3) / 2
                hh[5, :] += sp.ones(1, 3) / 2
                gh = sp.Matrix([-F(1, 2), -1, -1, -1, -1, -F(1, 2)])
                spin = sp.zeros(6)
                spin[0, 5] = spin[5, 0] = -F(1, 2)
                pmat = sp.Matrix(pp)
                base = pmat * rg * pmat.T + hh * hh.T - gh * gh.T + spin
                grams[si, gc] = base
                total = neg(add(*pp))
                assert dot(total, total) == 2
                if gc == A:
                    rs = [
                        (aa, bb, cc)
                        for aa, bb, cc in product(r1, r3, r3)
                        if add(aa, bb, cc) == total
                    ]
                    assert (
                        len(rs) == 12
                        and len({(aa, tuple(sorted((bb, cc)))) for aa, bb, cc in rs}) == 6
                    )
                    pats = Counter(
                        tuple(dot(rs0[i], rs0[j]) for i, j in combinations(range(3), 2))
                        for rs0 in rs
                    )
                    assert pats == {(-1, -1, 0): 6, (1, -1, -2): 3, (-1, 1, -2): 3}
                    # If alpha.beta=+1 then swap the two plane-3
                    # roots to first fuse alpha with the root which
                    # has product -1. Their product is -2 (even),
                    # so this swap does not change the root cocycle.
                    # For the other six paths both products are -1
                    # and the last two roots are orthogonal; their
                    # swap again leaves the root cocycle unchanged.
                    matrices = []
                    for aa, bb, cc in rs:
                        if dot(aa, bb) != -1:
                            bb, cc = cc, bb
                        assert dot(aa, bb) == -1
                        matrices.append(comm(comm(r1[aa], r3[bb]), r3[cc]))
                    i, j = next((i, j) for i in range(8) for j in range(8) if matrices[0][i, j])
                    co = [sp.simplify(M[i, j] / matrices[0][i, j]) for M in matrices]
                    assert all(
                        (M - c * matrices[0]).applyfunc(sp.simplify) == sp.zeros(8)
                        for M, c in zip(matrices, co, strict=True)
                    )
                    assert all(sp.simplify(c * sp.conjugate(c)) == 1 for c in co)
                    base_total = total
                else:
                    assert total == base_total
                expr = poly(0)
                for rr, c in zip(rs, co, strict=True):
                    ex = [
                        [dot(p, r) + h[pl] + 1 for p, (g, q, h) in zip(pp, legs, strict=True)]
                        for r, pl in zip(rr, (0, 2, 2), strict=True)
                    ]
                    assert all(t.is_Integer and t >= 0 for es in ex for t in es)
                    # Same plane-3 H exponent +1 cancels the ghost
                    # exponent -1; other PCO pairs have the ghost
                    # exponent -1 only. Hence each pair has power
                    # 0 or -2. Take a common polynomial denominator.
                    ex2 = [
                        dot(rr[i], rr[j]) + (1 if i > 0 and j > 0 else 0) - 1
                        for i, j in combinations(range(3), 2)
                    ]
                    assert set(ex2) <= {0, -2}
                    term = poly(c)
                    for vv, es in zip(var, ex, strict=True):
                        for p, e in zip(pos, es, strict=True):
                            if p is not None:
                                term *= poly((vv - p) ** e)
                    for (i, j), e in zip(combinations(range(3), 2), ex2, strict=True):
                        term *= poly((var[i] - var[j]) ** (e + 2))
                    expr += term
                # Two plane-3 ordered root assignments are already
                # counted; sum the three possible positions of the
                # plane-1 current. The PCOs are even.
                numerator = (
                    expr
                    + poly(expr.as_expr().xreplace({y: z, z: y}))
                    + poly(expr.as_expr().xreplace({y: u, u: y}))
                )
                v, rem = numerator.div(den)
                assert rem.is_zero
                full = sp.simplify(v.as_expr())
                assert full != 0 and not full.has(y, z, u)
                out[sign, si, gc] = full
                print(
                    "W6 right",
                    sign,
                    si,
                    gc,
                    "base powers",
                    base,
                    "complete polynomial",
                    full,
                    flush=True,
                )
    # Put the two repeated flavors at x,a and the third one at
    # infinity in both source channels. The entire right dependence
    # on moduli is identical after this reordering, up to a scalar.
    assert all(gram == grams[15, A] for gram in grams.values())
    for (sign, si, gc), full in out.items():
        ratio = sp.simplify(full / (a + x))
        assert ratio != 0 and not ratio.has(a, x, b, y, z, u)
        print("normalized common W6 polynomial a+x", sign, si, gc, ratio, flush=True)
    # The standard left cover geometry is also the same per species:
    # identical seed weights in the same order, spectator Gram, and
    # exchange labels differing only by 6V in the third F. This is
    # not a calculation of the projected external normalization.
    from opus_b46_su9_toral import projector

    _, G, P, L1, L2, Z = saved[0]
    E = projector(L1, G)
    ri = G * L1.T * (L1 * G * L1.T).inv()
    frames = []
    for si, tri in ((15, (0, 1, 6)), (18, (3, 5, 0))):
        vv = []
        seed = []
        labels = []
        for f, j in zip(tri, (5, 6, 7), strict=True):
            gg, ss, r = fam[f]
            vv.append(sp.Matrix([ss]))
            seed.append(2 * sp.Matrix([w[j]]) * E * ri)
            labels.append(gg[0] + 3 * gg[1])
        vv.append(sp.Matrix([sing[si][1]]))
        S = sp.Matrix.vstack(*vv)
        frames.append((S * G * S.T, seed, labels))
    assert (
        frames[0][:2] == frames[1][:2] and frames[0][2] == [1, 1, 7] and frames[1][2] == [1, 1, 1]
    )
    print(
        "same left spectator Gram and E8 seeds; Fthird branch labels differ by six",
        frames[0][0],
        flush=True,
    )
    return out, grams


if __name__ == "__main__":
    from opus_b46_su9_flavor_monoid import rebuild

    saved, right, mom = rebuild()
    screen(saved, right, mom)

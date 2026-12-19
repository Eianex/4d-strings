"""s-quintic cut shells and odd-characteristic period directions.

This is a conditional cover calculation, not a proof of the projected
intertwiner normalization. The E8 trace gradient direction is exact.
"""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations

import sympy as sp
from opus_b46_su9_flat import A, B, add, neg
from opus_b46_su9_toral import projector
from opus_b46_su9_w5_effective import TRI
from opus_b46_su9_w5_screens import helper

# isort: split
from strings4d.leech import short_vectors_exact


def cover(saved, right, mom, shift):
    data, ib, gi, st, tab, w, support = saved
    _, G, P, L1, L2, Z = data
    E = projector(L1, G)
    Eall = projector(L1 + L2, G)
    gram = L1 * G * L1.T
    ri = G * L1.T * gram.inv()
    V = 2 * shift * P * E * ri
    assert all(x.is_Integer for x in 3 * V)
    lab, split = helper(saved)
    families = [(g, s, r) for (g, s, r), c in tab.items() if c["9"]]
    hA = (F(-1, 2), F(0), F(-1, 2))
    Cq = lab(neg(add(*(w[j] for j in (5, 6, 7)))))
    # The cubic right correlators use opposite momenta. The s-quintic
    # swaps the two adjoint/anti84 roles AND negates their momenta;
    # equality of Gram matrices does not imply equality of momenta.
    (ca,) = mom[A, Cq, hA]
    (cb,) = mom[B, Cq, hA]
    (aa,) = mom[A, (0,) * 14, hA]
    (bb,) = mom[B, (0,) * 14, hA]
    assert ca == neg(aa) and cb == neg(bb)
    print("right C_s,C_t,A_s,B_t", ca, cb, aa, bb, flush=True)
    r = 2 * sp.Matrix([Cq]) * gi * ib * P * E * ri
    assert (r * gram * r.T)[0] == 2 and all(x.is_Integer for x in r)
    roots = [
        sp.Matrix([u])
        for u in short_vectors_exact(gram.tolist(), 2)
        if (sp.Matrix([u]) * gram * sp.Matrix(u))[0] == 2
    ]
    assert len(roots) == 240

    def dn(x, y):
        return (x * gram * y.T)[0]

    def coset(center, bound=1):
        pts = []
        for n in short_vectors_exact(gram.tolist(), bound, center=tuple(-x for x in center)):
            x = sp.Matrix([n]) + center
            nn = dn(x, x)
            if nn <= bound:
                pts.append((nn, x))
        assert pts
        mi = min(n for n, x in pts)
        return mi, [x for n, x in pts if n == mi]

    counts = Counter()
    for tri in TRI:
        ps = []
        spec = []
        a = []
        for f, j in zip(tri, (5, 6, 7), strict=True):
            g, s, rr = families[f]
            p = sp.Matrix([lab(add(w[j], s))]) * gi * ib * P
            ps.append(2 * p * E * ri)
            spec.append(p * (sp.eye(28) - Eall))
            a.append(g[0] + 3 * g[1])
        assert all(dn(p, p) == F(8, 9) for p in ps)
        assert all(dn(ps[i], ps[j]) == -F(1, 9) for i, j in combinations(range(3), 2))
        assert sum(ps, sp.zeros(1, 8)) + r == sp.zeros(1, 8)
        assert all((s * G * s.T)[0] == F(5, 9) for s in spec)
        assert sum(spec, sp.zeros(1, 28)) == sp.zeros(1, 28)
        assert all(dn(r, p) == -F(2, 3) for p in ps)
        # B_t has a Cartan oscillator in the seed, momentum zero.
        lam = [-3 * V] + [p - ai * V for p, ai in zip(ps, a, strict=True)]
        assert all(x.is_Integer for ll0 in lam for x in ll0)
        xps = [sp.zeros(1, 8)] + ps
        xspec = [sp.zeros(1, 28)] + spec
        for i, j in combinations(range(4), 2):
            center = -(lam[i] + lam[j]) / 2
            mi, pts = coset(center)
            s = xspec[i] + xspec[j]
            h = (dn(xps[i] + xps[j], xps[i] + xps[j]) / 2 + 2 * mi + (s * G * s.T)[0]) / 2
            if i == 0:
                assert mi == 1 and h == F(3, 2)
                counts["B,F", len(pts), F(h)] += 1
            else:
                assert mi == F(1, 2) and h == F(7, 6)
                counts["F,F", len(pts), F(h)] += 1
        # When C_s joins F_i the seed momentum becomes p_i+r.
        # The seed h changes by 1/6 on the double cover. For the
        # chosen odd eigenstate under exchange at a=3, its affine
        # monodromy at a=1 or 7 is exp(2 pi i*(1/2+(a-3)V.r/2)).
        # It is consistent with the leading local term's -5/6 power.
        for i in range(3):
            p = ps[i] + r
            assert F(1, 2) + dn(p, p) / 4 + F(5, 18) == F(7, 6)
            assert (F(1, 2) + (a[i] - 3) * dn(V, r) / 2) % 1 == F(1, 6)
            # Four exchange fields after the cut: B_t, fused leg,
            # the other two fundamentals. Keep unreduced affine label.
            j, k = [v for v in range(3) if v != i]
            ll = [-3 * V, p - (a[i] + 6) * V, ps[j] - a[j] * V, ps[k] - a[k] * V]
            assert all(x.is_Integer for ll0 in ll for x in ll0)
            assert all(x % 2 == 0 for x in sum(ll, sp.zeros(1, 8)))
            ac = -(ll[0] + ll[1]) / 2
            bc = -(ll[0] + ll[2]) / 2
            alpha = ps[j] - ps[k]
            assert dn(alpha, alpha) == 2 and all(x.is_Integer for x in ac - alpha / 2)
            assert (4 * dn(ac, bc)) % 2 == 1
            ma, pa = coset(ac)
            mb, pb = coset(bc)
            mc, pc = coset(ac + bc)
            assert ma == F(1, 2) and set(tuple(x) for x in pa) == {
                tuple(alpha / 2),
                tuple(-alpha / 2),
            }
            assert mb == mc == 1
            # Roots orthogonal to alpha and with even pairing to 2b
            # fix the characteristic AND its character (not merely
            # the coset). Hence they fix the theta gradient itself.
            stab = [u for u in roots if dn(u, alpha) == 0 and dn(u, 2 * bc) % 2 == 0]
            assert len(stab) == 56 and sp.Matrix.vstack(*stab).rank() == 7
            for u in stab:
                assert dn(ac, u).is_Integer
                shiftb = dn(bc, u) * u
                assert all(x.is_Integer for x in shiftb)
                assert dn(alpha / 2, shiftb) == 0
            # Odd theta scalar zero; gradient starts with the two
            # opposite half roots, with opposite nonzero imaginary
            # phases. It is not identically zero as a theta period.
            assert dn(alpha, 2 * bc) % 2 == 1
            counts["C,F", len(stab), F(7, 6)] += 1
            print(
                "s residue",
                tri,
                i,
                "half-coset minima",
                ma,
                mb,
                mc,
                "gradient along p",
                j,
                "minus p",
                k,
                flush=True,
            )
    assert counts == {("B,F", 16, F(3, 2)): 18, ("F,F", 2, F(7, 6)): 18, ("C,F", 56, F(7, 6)): 18}
    print("s-cut census", counts, flush=True)
    return counts


def current_components():
    """The actual SO8 current components in one common Cartan frame.

    Use their Lie commutators to fix the signs of the root OPE in the
    fused channel, not the signs of arbitrary root coordinates.
    """
    from itertools import product

    w = sp.Matrix([[0, 1, 0, 0], [0, 0, 1, 0], [-1, 0, 0, 0], [0, 0, 0, -1]])
    L = sp.diag(w.applyfunc(abs).T, w.T)
    z = (1 + sp.I * sp.sqrt(3)) / 2
    e = sp.eye(8)
    x = e[:, 0] + e[:, 1] + e[:, 2]
    y = e[:, 4] - e[:, 5] + e[:, 6]
    p = [
        x + sp.I * sp.sqrt(3) * e[:, 3],
        (L - z * sp.eye(8)).nullspace()[0],
        (L - z**2 * sp.eye(8)).nullspace()[0],
        y + sp.I * sp.sqrt(3) * e[:, 7],
    ]
    p = [v.applyfunc(sp.simplify) for v in p]
    U = sp.Matrix.hstack(*p, *(v.conjugate() for v in p))
    V = U.inv().applyfunc(sp.simplify)
    D = sp.Matrix([[1, -1, 0, 0], [0, 1, -1, 0], [0, 0, 1, -1], [0, 0, 1, 1]])

    def wedge(i, j):
        return e[:, i] * e[:, j].T - e[:, j] * e[:, i].T

    (v,) = (w.T - z.conjugate() * sp.eye(4)).nullspace()
    m1 = sum((v[i] * wedge(i, i + 4) for i in range(4)), sp.zeros(8))

    def comps(M):
        C = (V * M * V.T).applyfunc(sp.simplify)
        out = {}
        for i, j in product(range(8), repeat=2):
            if i >= j or not C[i, j]:
                continue
            r = [0] * 4
            r[i % 4] += 1 if i < 4 else -1
            r[j % 4] += 1 if j < 4 else -1
            q = -sp.Matrix([list(reversed(r))]) * D.inv()
            out[(0, 0) + tuple(q)] = (C[i, j] * U * wedge(i, j) * U.T).applyfunc(sp.simplify)
        assert (sum(out.values(), sp.zeros(8)) - M).applyfunc(sp.simplify) == sp.zeros(8)
        return out

    a = comps(m1)
    out = []
    for sign in (-1, 1):
        m3 = wedge(0, 4) - wedge(1, 5) + wedge(2, 6) + sign * sp.I * sp.sqrt(3) * wedge(3, 7)
        assert m1 * m3 == m3 * m1
        out.append((a, comps(m3)))
    return out


def right_transport(saved, right, mom):
    from itertools import product

    data, ib, gi, st, tab, weights, support = saved
    _, G, _, _, _, _, rb, _ = right[0]
    rg = -rb * G * rb.T
    lab, _ = helper(saved)
    fam = [(g, s, r) for (g, s, r), c in tab.items() if c["9"]]
    hA = (F(-1, 2), F(0), F(-1, 2))
    cq = lab(neg(add(*(weights[j] for j in (5, 6, 7)))))
    x, w, y, z = sp.symbols("x w y z")
    positions = (0, x, None, 1, w)
    out = {}
    for sign, (a, b) in enumerate(current_components()):
        for tri in TRI:
            # Order the same theta classes as #683.
            order = sorted(tri, key=lambda f: 0 if f in (0, 1, 4) else 1 if f in (2, 3, 5) else 2)
            fs = []
            for f, j in zip(order, (5, 6, 7), strict=True):
                g, s, r = fam[f]
                fs.append((g, lab(add(weights[j], s)), tuple(v - F(1, 2) for v in r)))
            for name, gc, ga in [("t", B, A), ("s", A, B)]:
                legs = [(gc, cq, hA), *fs, (ga, (0,) * 14, hA)]
                pp = [sp.Matrix([next(iter(mom[g, q, h]))]) for g, q, h in legs]
                hs = [h for g, q, h in legs]
                hh = sp.Matrix(hs)
                hh[3, :] += sp.ones(1, 3) / 2
                hh[4, :] += sp.ones(1, 3) / 2
                gh = sp.Matrix([-1, -1, -1, -F(1, 2), -F(1, 2)])
                ss = sp.zeros(5)
                ss[3, 4] = ss[4, 3] = -F(1, 2)
                X = sp.Matrix.vstack(*pp)
                base = X * rg * X.T + hh * hh.T - gh * gh.T + ss
                assert all(
                    base[i, j] == (-F(1, 2) if 4 in (i, j) else -F(5, 6))
                    for i, j in combinations(range(5), 2)
                ), (name, base)
                pairs = [
                    (u, v)
                    for u, v in product(a, b)
                    if not any(sum(pp, sp.zeros(1, 6)) + sp.Matrix([u]) + sp.Matrix([v]))
                ]
                assert len(pairs) == 3, (name, pairs)
                # Extract the three terms of the root commutator
                # as matrices, all proportional to the same E_gamma.
                cc = [(a[u] * b[v] - b[v] * a[u]).applyfunc(sp.simplify) for u, v in pairs]
                assert sum(cc, sp.zeros(8)).applyfunc(sp.simplify) == sp.zeros(8)
                i0, j0 = next((i, j) for i, j in product(range(8), repeat=2) if cc[0][i, j])
                ratios = [sp.simplify(c[i0, j0] / cc[0][i0, j0]) for c in cc]
                assert all(
                    (c - rat * cc[0]).applyfunc(sp.simplify) == sp.zeros(8)
                    for c, rat in zip(cc, ratios, strict=True)
                )
                assert all(sp.simplify(rat**3 - 1) == 0 for rat in ratios) and len(set(ratios)) == 3
                N = 0
                rows = []
                for (u, v), coef in zip(pairs, ratios, strict=True):
                    aa, bb = sp.Matrix([u]), sp.Matrix([v])
                    assert (aa * rg * bb.T)[0] == -1
                    ey = [(p * rg * aa.T)[0] + h[0] + 1 for p, h in zip(pp, hs, strict=True)]
                    ez = [(p * rg * bb.T)[0] + h[2] + 1 for p, h in zip(pp, hs, strict=True)]
                    assert all(q in (0, 1) for q in ey + ez)
                    term = coef
                    for p, e1, e2 in zip(positions, ey, ez, strict=True):
                        if p is not None:
                            term *= (y - p) ** e1 * (z - p) ** e2
                    N += term
                    rows.append((u, v, ey, ez, coef))
                full = sp.simplify(
                    sp.cancel((N + N.xreplace({y: z, z: y})) / (y - z) ** 2).expand()
                )
                assert not full.has(y, z, w)
                # Normalize by constant coefficient and compare ratios
                # of the Cartan insertion coefficients after integration.
                u0 = sp.simplify(full.subs(x, 0))
                u1 = sp.simplify(sp.diff(full, x))
                assert u0 != 0
                q = sp.simplify(u1 / u0)
                assert sp.simplify(q**2 + q + 1) == 0
                out[sign, tri, name] = q
                print("right", sign, tri, name, "rows", rows, "polynomial ratio", q, flush=True)
    handedness = Counter()
    omega = (-1 + sp.I * sp.sqrt(3)) / 2
    for sign, tri in ((s, t) for s in (0, 1) for t in TRI):
        qt, qs = out[sign, tri, "t"], out[sign, tri, "s"]
        assert sp.simplify(qs - sp.conjugate(qt)) == 0
        assert sp.simplify(qt - (omega if sign == 0 else sp.conjugate(omega))) == 0
        handedness["conjugate"] += 1
    assert handedness == {"conjugate": 12}
    print("s/t handedness", handedness, flush=True)
    return out


if __name__ == "__main__":
    from opus_b46_su9_flavor_monoid import rebuild

    saved, right, mom, shift = rebuild(with_shift=True)
    cover(saved, right, mom, shift)
    right_transport(saved, right, mom)

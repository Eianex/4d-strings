"""Odd half-characteristic E8 theta gradient for the four-exchange cover.

An exact genus-one chiral theta identity, conditional on identifying the
physical block with this standard theta characteristic and no extra
nonconstant external gluing. The latter is not proved by pair shells.
"""

from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import isqrt

import sympy as sp
from opus_b46_su9_toral import projector

from strings4d.leech import short_vectors_exact


def convolve(a, b, cutoff):
    out = defaultdict(F)
    for i, x in a.items():
        for j, y in b.items():
            if i + j <= cutoff:
                out[i + j] += x * y
    return dict(out)


def power(a, k, cutoff):
    out = {0: F(1)}
    for _ in range(k):
        out = convolve(out, a, cutoff)
    return out


def formal_series(cutoff=48):
    # t = exp(pi i tau/4). Use integer exponents and rational coefficients.
    theta2, theta3, theta4, J = (defaultdict(F) for _ in range(4))
    for n in range(-isqrt(cutoff) - 1, isqrt(cutoff) + 2):
        e = (2 * n + 1) ** 2
        if e <= cutoff:
            theta2[e] += 1
            J[e] += F(2 * n + 1, 2) * (-1 if n % 2 else 1)
        e = (2 * n) ** 2
        if e <= cutoff:
            theta3[e] += 1
            theta4[e] += -1 if n % 2 else 1
    common = convolve(convolve(convolve(J, theta2, cutoff), theta3, cutoff), theta4, cutoff)
    rhs = [convolve(common, power(t, 4, cutoff), cutoff) for t in (theta4, theta3, theta2)]
    # Direct lattice enumeration of 2G/i, G=sum Q exp(pi i tau Q^2+2pi i Q.b).
    # E8 = D8 union D8+(1/2)^8, a=(1,-1,0,...)/2,
    # b=(0,1,-1,0,...)/2. Work with 2Q integral.
    alpha = (1, -1, 0, 0, 0, 0, 0, 0)
    lhs = defaultdict(lambda: [0] * 8)
    counts = defaultdict(int)
    for shift in (0, 1):
        choices = [
            [q for q in range(-isqrt(cutoff), isqrt(cutoff) + 1) if (q - shift - alpha[i]) % 2 == 0]
            for i in range(8)
        ]

        def visit(p, e, par, choices=choices, shift=shift):
            i = len(p)
            if i == 8:
                if par % 2:
                    return
                phase = (p[1] - p[2]) % 4
                assert phase in (1, 3)
                sign = 1 if phase == 1 else -1
                counts[e] += 1
                for j, q in enumerate(p):
                    lhs[e][j] += sign * q
                return
            for q in choices[i]:
                if e + q * q <= cutoff:
                    visit(p + [q], e + q * q, par + (q - shift - alpha[i]) // 2)

        visit([], 0, 0)
    for e in range(cutoff + 1):
        assert lhs[e] == [-rhs[0].get(e, 0), rhs[1].get(e, 0), -rhs[2].get(e, 0)] + [0] * 5, (
            e,
            lhs[e],
        )
    assert lhs[2] == [-2, 2, 0, 0, 0, 0, 0, 0]
    print("E8 odd theta exact formal series", dict(sorted(counts.items())), flush=True)
    print("G/i = eta^6 theta3^4 [-(1-lambda) alpha + lambda beta]", flush=True)


def phase_support(gram, alpha, beta):
    """Finite Fourier uniqueness if the affine cover reduces to one theta.

    Any finite-period coefficient on E8+a whose S transform has just
    the coset E8+b is a character. This is the period-two exact example;
    the argument works over E8/mE8 for any even period m.
    """
    assert gram.det() == 1
    bits = list(product((0, 1), repeat=8))
    # Use integer bit vectors for the Fourier transform, no numerics.
    Gi = [[int(gram[i, j]) % 2 for j in range(8)] for i in range(8)]

    def key(v):
        return sum((int(x) % 2) << i for i, x in enumerate(v))

    def dual(v):
        return key([sum(Gi[i][j] * v[j] for j in range(8)) for i in range(8)])

    kbeta = dual([int(x) for x in beta])
    kalpha = dual([int(x) for x in alpha])

    def fourier(k):
        out = {}
        for v in bits:
            z = k ^ dual(v)
            out[key(v)] = sum((-1 if (z & key(n)).bit_count() % 2 else 1) for n in bits)
        return out

    # The character selected by the dual cut; T multiplies it by the
    # character of alpha since E8 is even, selecting the third cut.
    fb = fourier(kbeta)
    ft = fourier(kbeta ^ kalpha)
    assert {k: v for k, v in fb.items() if v} == {key(beta): 256}
    assert {k: v for k, v in ft.items() if v} == {key(alpha + beta): 256}
    print("finite theta phase support: one character and its T translate", flush=True)


def characteristics(saved, right, shift):
    data, ib, gi, st, tab, w, support = saved
    _, G, P, L1, L2, Z = data
    E = projector(L1, G)
    V = 2 * shift * P * E
    gram = L1 * G * L1.T
    ri = G * L1.T * gram.inv()
    labels = {n: (g, q, h) for g, q, h, n in support}
    labs = ("anti84_(3, 0)", "9_0_5", "9_3_6", "9_6_7")
    pp = sp.Matrix([labels[n][1] for n in labs]) * gi * ib * P
    seed = 2 * pp * E
    a = [labels[n][0][0] + 3 * labels[n][0][1] for n in labs]
    lam = [(seed.row(i) - a[i] * V) * ri for i in range(4)]
    assert all(x.is_Integer for v in lam for x in v)
    total = sum(lam, sp.zeros(1, 8))
    assert all(x % 2 == 0 for x in total)
    # Standard affine-cover trace: branch coordinates
    # (0, 1/2, tau/2, (1+tau)/2) for the four legs in labs.
    # A and B cycles surround pairs (0,1) and (0,2). Each
    # exchange twist shifts a_i V/2 on one sheet per circuit.
    # The momentum-dependent theta argument is sum p_i z_i.
    # Completing the square shifts a0,b0 by the corresponding
    # half sums of the two opposite vertex momenta.
    assert sum((seed.row(i) for i in range(4)), sp.zeros(1, 28)) == sp.zeros(1, 28)
    a0 = (a[0] + a[1]) * V * ri / 2
    b0 = (a[0] + a[2]) * V * ri / 2
    achar = a0 + (seed.row(2) + seed.row(3)) * ri / 2
    bchar = b0 + (seed.row(1) + seed.row(3)) * ri / 2
    assert achar == -(lam[0] + lam[1]) / 2
    assert bchar == -(lam[0] + lam[2]) / 2
    assert all(x % 2 == 0 for x in 2 * (achar + bchar) + (lam[0] + lam[3]))
    print("affine trace holonomies and theta completion agree with all cut classes", flush=True)
    roots = []
    for j in (1, 2, 3):
        center = -(lam[0] + lam[j]) / 2
        vv = []
        for n in short_vectors_exact(gram.tolist(), F(1, 2), center=tuple(-x for x in center)):
            x = sp.Matrix([n]) + center
            if (x * gram * x.T)[0] == F(1, 2):
                vv.append(2 * x)
        assert len(vv) == 2 and vv[0] == -vv[1]
        roots.append(vv[0])
    alpha, beta, gamma = roots
    if (alpha * gram * beta.T)[0] == 1:
        beta = -beta
    assert (alpha * gram * beta.T)[0] == -1
    assert gamma == alpha + beta or gamma == -alpha - beta
    # Fix signs using a specific Cartan of the earlier support.
    aa = (4, 4, 4, 8, 8, -15, -10, -2, -1)
    HA = 2 * sum((aa[i] * sp.Matrix([w[i]]) for i in range(9)), sp.zeros(1, 28)) * E
    dots = [(x * L1 * G * HA.T)[0] for x in (alpha, beta, alpha + beta)]
    if dots[0] < 0:
        alpha, beta = -alpha, -beta
        dots = [-x for x in dots]
    assert dots == [8, -13, -5]
    assert alpha * L1 == 2 * sp.Matrix([[w[7][i] - w[6][i] for i in range(28)]]) * E
    assert beta * L1 == 2 * sp.Matrix([[w[5][i] - w[7][i] for i in range(28)]]) * E
    # Weyl transitivity on ordered adjacent root pairs in E8 can be
    # verified by their exact counts: 240 first roots, 56 neighbors
    # each. An explicit orbit certificate uses reflections from the
    # root shell (not an assumption of equality of all amplitudes).
    rr = [
        sp.Matrix([v])
        for v in short_vectors_exact(gram.tolist(), 2)
        if (sp.Matrix([v]) * gram * sp.Matrix(v))[0] == 2
    ]
    assert len(rr) == 240
    nei = [r for r in rr if (r * gram * alpha.T)[0] == -1]
    ort = [r for r in rr if (r * gram * alpha.T)[0] == 0]
    assert len(nei) == 56 and len(ort) == 126
    # E7 stabilizer of alpha acts transitively on its 56 neighbors.
    seen = {tuple(beta)}
    stack = [beta]
    while stack:
        x = stack.pop()
        for r in ort:
            y = x - (x * gram * r.T)[0] * r
            if tuple(y) not in seen:
                seen.add(tuple(y))
                stack.append(y)
    assert seen == {tuple(r) for r in nei}
    assert len([r for r in ort if (r * gram * beta.T)[0] == 0]) == 72  # E6
    phase_support(gram, alpha, beta)
    print("half-characteristics A2 with Cartan pairings", dots, flush=True)
    print(
        "conditional period along A: common factor (-8-5 lambda); no zero on 0<lambda<1", flush=True
    )


def right_picture_gram(saved, right, mom):
    """Search a right-picture representative with the same base powers.

    Five labels ordered C_t,F0,F3,F6,A_s. If the four twist pair
    exponents differ from -5/6 exactly on a perfect matching, and A
    exponents are all -1/2, the sphere pairing reduces to a two-dimensional
    symmetric positive Gram matrix, independently of the unknown scalar norm.
    """
    from strings4d.front_a3 import Z6II_V

    data, ib, gi, st, tab, w, support = saved
    _, G, P, L1, L2, Z, rb, hr = right[0]
    rg = -rb * G * rb.T
    H = hr * G * rb.T * (rb * G * rb.T).inv()
    roots = [
        (0, 0) + tuple(v)
        for v in short_vectors_exact(rg[2:, 2:].tolist(), 2)
        if (sp.Matrix([v]) * rg[2:, 2:] * sp.Matrix(v))[0] == 2
    ]
    currents = [
        [v for v in roots if (-sp.Matrix([v]) * rg * H.T)[0] % 1 == -Z6II_V[i + 1] % 1]
        for i in (0, 2)
    ]
    D = {n: (g, q, h) for g, q, h, n in support}
    labs = ("anti84_(3, 0)", "9_0_5", "9_3_6", "9_6_7", "A_s")
    gs, qs, hs = zip(*(D[n] for n in labs), strict=True)
    ps = [sp.Matrix([next(iter(mom[g, q, h]))]) for g, q, h in zip(gs, qs, hs, strict=True)]
    assert all(len(mom[g, q, h]) == 1 for g, q, h in zip(gs, qs, hs, strict=True))
    from itertools import combinations

    out = []
    unique = 0
    for i, j in product(range(5), repeat=2):
        if i == j:
            continue
        rr = []
        for a, b in product(*currents):
            aa, bb = sp.Matrix([a]), sp.Matrix([b])
            if any(sum(ps, sp.zeros(1, 6)) + aa + bb):
                continue
            if (ps[i] * rg * aa.T)[0] != -1 - hs[i][0] or (ps[j] * rg * bb.T)[0] != -1 - hs[j][2]:
                continue
            rr.append((aa, bb))
        if len(rr) != 1:
            continue
        unique += 1
        aa, bb = rr[0]
        pp = ps.copy()
        pp[i] += aa
        pp[j] += bb
        for f1, f2 in combinations([k for k in range(5) if k not in (i, j)], 2):
            h = sp.Matrix(hs)
            h[i, 0] += 1
            h[j, 2] += 1
            for k in (f1, f2):
                h[k, :] += sp.ones(1, 3) / 2
            assert not any(sp.ones(1, 5) * h) and not any(sum(pp, sp.zeros(1, 6)))
            gh = sp.Matrix(
                [0 if k in (i, j) else -F(1, 2) if k in (f1, f2) else -1 for k in range(5)]
            )
            ss = sp.zeros(5)
            ss[f1, f2] = ss[f2, f1] = -F(1, 2)
            X = sp.Matrix.vstack(*pp)
            gram = X * rg * X.T + h * h.T - gh * gh.T + ss
            for k in range(5):
                assert sum(gram[k, jj] for jj in range(5) if jj != k) == -2
            if not all(gram[4, k] == -F(1, 2) for k in range(4)):
                continue
            diff = {(k, jj): gram[k, jj] + F(5, 6) for k, jj in combinations(range(4), 2)}
            if sorted(diff.values()) != [0] * 4 + [1] * 2:
                continue
            match = tuple(k for k, v in diff.items() if v)
            assert len(set(sum(match, ()))) == 4
            out.append((i, j, f1, f2, match, tuple(aa), tuple(bb), gram))
    assert unique == 9
    print("ordered pictures with symmetric base and matching polynomial", len(out), flush=True)
    for row in out:
        print(row, flush=True)
    return out


def current_products(pairs):
    """Norms of actual normalized D4 current coefficients.

    Equal absolute values do not prescribe a cocycle. The commuting
    Cartan currents give the zero sum of coefficients in the common
    fused root channel, which fixes the relative phases to cube roots.
    """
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
    p = [q.applyfunc(sp.simplify) for q in p]
    p = [(q / sp.sqrt(sp.simplify((q.conjugate().T * q)[0]))).applyfunc(sp.simplify) for q in p]
    U = sp.Matrix.hstack(*p, *(q.conjugate() for q in p))
    assert (U.conjugate().T * U).applyfunc(sp.simplify) == sp.eye(8)
    V = U.inv().applyfunc(sp.simplify)
    D = sp.Matrix([[1, -1, 0, 0], [0, 1, -1, 0], [0, 0, 1, -1], [0, 0, 1, 1]])

    def wedge(i, j):
        return e[:, i] * e[:, j].T - e[:, j] * e[:, i].T

    (v,) = (w.T - z.conjugate() * sp.eye(4)).nullspace()
    m1 = sum((v[i] * wedge(i, i + 4) for i in range(4)), sp.zeros(8))

    def coeff(M):
        C = (V * M * V.T).applyfunc(sp.simplify)
        out = {}
        for i, j in product(range(8), repeat=2):
            if i >= j or not C[i, j]:
                continue
            r = [0] * 4
            r[i % 4] += 1 if i < 4 else -1
            r[j % 4] += 1 if j < 4 else -1
            q = -sp.Matrix([list(reversed(r))]) * D.inv()
            out[(0, 0) + tuple(q)] = C[i, j]
        return out

    a = coeff(m1)
    for sign in (-1, 1):
        m3 = wedge(0, 4) - wedge(1, 5) + wedge(2, 6) + sign * sp.I * sp.sqrt(3) * wedge(3, 7)
        assert m1 * m3 == m3 * m1
        b = coeff(m3)
        c = [sp.simplify(a[x] * b[y]) for x, y in pairs]
        assert [sp.simplify(q * sp.conjugate(q)) for q in c] == [F(1, 2)] * 3
    print(
        "normalized right current root products: equal square modulus 1/2; Cartan commutator zero",
        flush=True,
    )


def complete_picture_transport(rows, saved, right, mom):
    # The earlier count of unique picture assignments was ordered in
    # the two H planes. An unordered physical picture contains BOTH
    # plane assignments, which must be added before integration.
    (a,) = [r for r in rows if r[:4] == (0, 1, 3, 4)]
    (b,) = [r for r in rows if r[:4] == (0, 2, 3, 4)]
    assert a[5:7] == b[5:7]
    assert a[4] == ((0, 2), (1, 3)) and b[4] == ((0, 1), (2, 3))
    assert any(r[:4] == (1, 0, 3, 4) for r in rows)
    assert any(r[:4] == (2, 0, 3, 4) for r in rows)
    pairs = [
        ((0, 0, 1, 0, 0, 0), (0, 0, 0, 1, 1, 1)),
        ((0, 0, 0, 0, 1, 0), (0, 0, 1, 1, 0, 1)),
        ((0, 0, 0, 0, 0, 1), (0, 0, 1, 1, 1, 0)),
    ]
    _, G, _, _, _, _, rb, _ = right[0]
    rg = -rb * G * rb.T
    D = {n: (g, q, h) for g, q, h, n in saved[-1]}
    labs = ("anti84_(3, 0)", "9_0_5", "9_3_6", "9_6_7", "A_s")
    gs, qs, hs = zip(*(D[n] for n in labs), strict=True)
    ps = [sp.Matrix([next(iter(mom[g, q, h]))]) for g, q, h in zip(gs, qs, hs, strict=True)]
    # The six spectator-neutral triangles each use the same two
    # distinct theta D4 classes, followed by theta^4 k; their A2
    # momenta are permuted among the three vertices of one triangle.
    from opus_b46_su9_w5_effective import TRI
    from opus_b46_su9_w5_screens import helper

    q, _ = helper(saved)
    fam = [(g, s, r) for (g, s, r), c in saved[4].items() if c["9"]]
    fp = []
    for g, s, r in fam:
        h = tuple(x - F(1, 2) for x in r)
        u = q(tuple(a + b for a, b in zip(saved[5][0], s, strict=True)))
        (p,) = mom[g, u, h]
        fp.append((h, p))
    dp = [tuple(p[:, 2:]) for p in ps[1:4]]
    ag = rg[:2, :2]
    for tri in TRI:
        mat = []
        for i in tri:
            h, p = fp[i]
            mat.append(dp.index(p[2:]))
        assert sorted(mat) == [0, 1, 2]
        U = sp.Matrix([fp[i][1][:2] for i in tri])
        assert U * ag * U.T == sp.eye(3) / 3 - sp.ones(3) / 9
    print("all six neutral triangles have the same right pattern", flush=True)
    hh = sp.Matrix(hs)
    hh[3, :] += sp.ones(1, 3) / 2
    hh[4, :] += sp.ones(1, 3) / 2
    gh = sp.Matrix([-1, -1, -1, -F(1, 2), -F(1, 2)])
    ss = sp.zeros(5)
    ss[3, 4] = ss[4, 3] = -F(1, 2)
    X = sp.Matrix.vstack(*ps)
    base = X * rg * X.T + hh * hh.T - gh * gh.T + ss
    for i, j in product(range(5), repeat=2):
        if i != j:
            assert base[i, j] == (-F(1, 2) if 4 in (i, j) else -F(5, 6))
    expected = [
        ([1, 1, 0, 0, 0], [0, 0, 1, 1, 0]),
        ([1, 0, 1, 0, 0], [0, 1, 0, 1, 0]),
        ([0, 1, 1, 0, 0], [1, 0, 0, 1, 0]),
    ]
    for (a0, b0), (ea, eb) in zip(pairs, expected, strict=True):
        aa, bb = sp.Matrix([a0]), sp.Matrix([b0])
        assert not any(sum(ps, sp.zeros(1, 6)) + aa + bb)
        assert (aa * rg * bb.T)[0] == -1
        assert [(p * rg * aa.T)[0] + h[0] + 1 for p, h in zip(ps, hs, strict=True)] == ea
        assert [(p * rg * bb.T)[0] + h[2] + 1 for p, h in zip(ps, hs, strict=True)] == eb
    current_products(pairs)
    # Generic right PCO coordinates y,z, with external C=0,F0=x,
    # F6=1,F3=infinity,A_s=w. With both scalar picture raises
    # unperformed, the external-exponent base is precisely the
    # common fractional powers. The ghost contribution gives the
    # second pole in y-z. No other H-current assignment contributes.
    x, y, z, c1, c2, c3 = sp.symbols("x y z c1 c2 c3")
    N = (z - 1) * (c1 * y * (y - x) + c2 * y * (z - x) + c3 * (y - x) * z)
    assert sp.expand(N.subs(y, z)) == sp.expand(z * (z - 1) * (z - x) * (c1 + c2 + c3))
    # Cartan commutation cancels the leading current-current pole,
    # forcing c1+c2+c3=0 for the full coefficients including cocycles.
    R = sp.cancel(N.subs(c2, -c1 - c3) / (y - z) ** 2)
    assert sp.simplify(R - (z - 1) * (c1 * y + c3 * x) / (y - z)) == 0
    # The two PCOs are even operators: add the term with y,z exchanged.
    # This cancels the other pole and produces a position-independent
    # physical right polynomial. Ordered-only terms are NOT amplitudes.
    full = sp.cancel(R + R.xreplace({y: z, z: y}))
    assert sp.expand(full) == -c1 - c3 * x
    print("full right PCO sum independent of insertion points:", full, flush=True)
    gram = sp.Matrix([[1, F(1, 2)], [F(1, 2), 1]])
    assert gram.det() == F(3, 4)
    P = sp.Matrix([8, 5])
    pairings = [(P.T * gram * f)[0] for f in (sp.Matrix([1, -1]), sp.Matrix([0, 1]))]
    assert pairings == [F(3, 2), 9]
    # The pure-cover left ansatz P=8+5x gives, after BOTH ordered
    # terms are included, 21/2*c1bar + 9*c3bar times I.
    out = P.T * gram
    assert out == sp.Matrix([[F(21, 2), 9]])
    omega = (-1 + sp.I * sp.sqrt(3)) / 2
    for zeta in (omega, sp.conjugate(omega)):
        # Cartan left polynomial u+vx has
        # u=H7-H6 and v=H6-H5.
        u, v = sp.Matrix([1, zeta]).T * gram
        coeff = sp.Matrix([-v, v - u, u])
        assert all(sp.simplify(coeff[k] / coeff[0] - zeta**k) == 0 for k in range(3)) or all(
            sp.simplify(coeff[k] / coeff[0] - sp.conjugate(zeta) ** k) == 0 for k in range(3)
        )
        assert not any([sp.simplify(sum(coeff))])
    print("conditional invariant coefficient profile (1, omega, omega^2), or conjugate", flush=True)
    assert F(21, 2) ** 2 + 9**2 - F(21, 2) * 9 == F(387, 4)
    # All three current products have equal modulus; fusing the
    # commuting currents gives c1+c2+c3=0. Thus c3/c1 is omega or
    # omega^2 and the conditional integral cannot vanish.
    print("conditional pure-cover integrated magnitude / (I |c1|) = sqrt(387)/2", flush=True)
    print("ordered pieces alone", pairings, "must not be compared as physical pictures", flush=True)


if __name__ == "__main__":
    formal_series()
    from opus_b46_su9_flavor_monoid import rebuild

    saved, right, mom, shift = rebuild(with_shift=True)
    characteristics(saved, right, shift)

    complete_picture_transport(right_picture_gram(saved, right, mom), saved, right, mom)

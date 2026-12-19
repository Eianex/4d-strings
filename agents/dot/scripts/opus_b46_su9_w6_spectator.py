"""Leading spectator F6 constraints of the normal SU9 cycle.

The R2=0 spectator sector has no W3--W5 interaction on the
SM x hidden-SU3 light neutral field space with X=0. W6 source correction is
therefore not the usual perturbation of a nonsingular W5 Hessian.
No physical W6 amplitude is assumed.
"""

from collections import Counter
from fractions import Fraction as F
from itertools import product

import sympy as sp
from opus_b46_su9_flat import A, B, add, neg
from opus_b46_su9_flavor_monoid import spectrum
from opus_b46_su9_w5_screens import helper

# isort: split
from strings4d.front_a3 import Z6II_V

# isort: split
from strings4d.leech import short_vectors_exact


def screen(saved, right, mom):
    sing, solve, fam = spectrum(saved, right, mom)
    q, _ = helper(saved)
    w = saved[5]
    hA = (F(-1, 2), F(0), F(-1, 2))
    cq = q(neg(add(*(w[j] for j in (5, 6, 7)))))
    _, G, _, _, _, _, rb, hr = right[0]
    rg = -rb * G * rb.T
    H = hr * G * rb.T * (rb * G * rb.T).inv()
    roots = [
        tuple(v) + (0,) * 4
        for v in short_vectors_exact(rg[:2, :2].tolist(), 2)
        if (sp.Matrix([v]) * rg[:2, :2] * sp.Matrix(v))[0] == 2
    ]
    roots += [
        (0,) * 2 + tuple(v)
        for v in short_vectors_exact(rg[2:, 2:].tolist(), 2)
        if (sp.Matrix([v]) * rg[2:, 2:] * sp.Matrix(v))[0] == 2
    ]
    currents = [
        [
            u
            for u in roots
            if (not any(u[2:]) if i == 1 else not any(u[:2]))
            and (-sp.Matrix([u]) * rg * H.T)[0] % 1 == (-Z6II_V[i + 1]) % 1
        ]
        for i in range(3)
    ]
    assert list(map(len, currents)) == [5, 3, 6]

    def label(f, j):
        g, s, r = fam[f]
        return g, q(add(w[j], s)), tuple(x - F(1, 2) for x in r)

    def sectors(legs):
        return tuple(sum(g[i] for g, u, h in legs) % m for i, m in enumerate((6, 2)))

    def screen_legs(legs):
        if sectors(legs) != (0, 0):
            return "sector veto"
        d = len(legs)
        Hrem = tuple(sum(h[i] for g, u, h in legs) + 1 for i in range(3))
        if not all(x.denominator == 1 for x in Hrem) or sum(abs(x) for x in Hrem) > d - 3:
            return "H veto"
        assert all(x <= 0 for x in Hrem) and sum(Hrem) == 3 - d
        p = [next(iter(mom[g, u, h])) for g, u, h in legs]
        planes = [i for i in range(3) for _ in range(-int(Hrem[i]))]
        rrs = [rs for rs in product(*(currents[k] for k in planes)) if add(*rs, *p) == (0,) * 6]
        if not rrs:
            return "momentum veto"
        for rs in rrs:
            opts = [
                [
                    j
                    for j, x in enumerate(p)
                    if (sp.Matrix([x]) * rg * sp.Matrix(r))[0] == -1 - legs[j][2][pl]
                ]
                for r, pl in zip(rs, planes, strict=True)
            ]
            if any(len(set(ix)) == len(planes) for ix in product(*opts)):
                return "local"
        return "momentum only"

    # W5 possible SU9 polynomial with one neutral spectator, three F
    # and one C. Complete charge fibres (minimum degree 3) suffice.
    # The R2=0 spectator pairs would need n_F=3 mod9, n_C=1 mod3
    # with X=0, hence cannot contribute a W3--W5 Hessian either.
    totals = Counter()
    triples = {}
    normalizations = {}
    for i, (g, s, h, r, _d, _p) in enumerate(sing):
        if r != 0:
            continue
        _, bases = solve([-x for x in s])
        ts = [tuple(j for j, x in enumerate(n) for _ in range(x)) for n in bases if sum(n) == 3]
        assert all(len(set(t)) == 3 for t in ts)
        triples[i] = ts
        for tri in ts:
            legs = [(g, q(s), h), *(label(f, j) for f, j in zip(tri, (5, 6, 7), strict=True))]
            for gc in (A, B):
                W5 = [*legs, (gc, cq, hA)]
                assert not any(add(*(u for g, u, h in W5)))
                out = screen_legs(W5)
                totals[5, out] += 1
                assert out == "sector veto"
                for ga in (A, B):
                    W6 = [*W5, (ga, (0,) * 14, hA)]
                    out = screen_legs(W6)
                    totals[6, out] += 1
                    if out == "local":
                        normalizations[i, tri, gc, ga] = True
                    print("spectator", i, tri, gc, ga, "W6", out, flush=True)
    assert totals == {(5, "sector veto"): 42, (6, "sector veto"): 42, (6, "local"): 42}
    print("full minimal spectator W5/W6 screen", totals, flush=True)
    print("local W6 species by singlet", Counter(x[0] for x in normalizations), flush=True)
    # Explicit two F6 source constraints at the normal cycle background.
    # Ordered wedge coefficients on the three legs of each invariant.
    om = (-1 + sp.I * sp.sqrt(3)) / 2
    e = sp.eye(4)
    AA = sp.zeros(4)
    BB = sp.zeros(4)
    for i, phase in enumerate((om, 1, -1, -1)):
        AA[(i + 1) % 4, i] = sp.Rational(1, 2)
        BB[(i + 1) % 4, i] = phase * sp.Rational(1, 2)

    def C(v):
        return sp.Matrix.hstack(*v)[:3, :].det()

    ass = {0: 0, 3: 1, 6: 2, 1: 0, 5: 1, 8: 2}
    active = []
    for i, tri, gc, ga in normalizations:
        if not all(f in ass for f in tri):
            continue
        values = []
        for leg in range(3):
            vs = [e[:, ass[f]] for f in tri]
            vs[leg] = (AA if ga == A else BB) * vs[leg]
            values.append(sp.simplify(C(vs)))
        if any(values):
            active.append((i, tri, gc, ga, values))
    for row in active:
        print("active W6 gauge coefficient", row, flush=True)
    assert len(active) == 4 and {row[0] for row in active} == {15, 18}
    acts = {(i, gc, ga): sp.Matrix(vals) for i, tri, gc, ga, vals in active}
    assert acts[15, A, A] == sp.Matrix([-F(1, 2), F(1, 2), 0])
    assert (acts[15, B, B] - om * acts[15, A, A]).applyfunc(sp.simplify) == sp.zeros(3, 1)
    assert acts[18, A, A] == acts[18, B, B] == sp.Matrix([0, -F(1, 2), F(1, 2)])
    return totals, active


def flavor_reflections(saved, right, mom, shift):
    """Integral reflections for the repeated-weight W6 flavor pairs.

    Also construct simultaneous quadratic-sign lifts on the integral
    lattice. This does not yet lift the action to the fractional external
    operators and the right plane-2 fermionic supercurrent.
    """
    from itertools import combinations

    sing, solve, fam = spectrum(saved, right, mom)
    q, _ = helper(saved)
    w = saved[5]
    _, G, P, L1, L2, Z, rb, hr = right[0]
    pi = P.inv()
    RG = rb * G * rb.T
    data = []
    for g, s, r in fam:
        (p,) = mom[g, q(add(w[5], s)), tuple(x - F(1, 2) for x in r)]
        data.append((g, sp.Matrix([s]), sp.Matrix([p]) * rb, r))
    Rs = []
    Ts = []
    perms = []
    for i, j, si, k in ((0, 1, 15, 6), (3, 5, 18, 0)):
        dl = data[i][1] - data[j][1]
        dr = data[i][2] - data[j][2]
        assert (dl * G * dl.T)[0] == F(2, 3) and (dr * G * dr.T)[0] == -F(2, 3)
        R = (
            sp.eye(28)
            - 2 * G * dl.T * dl / (dl * G * dl.T)[0]
            - 2 * G * dr.T * dr / (dr * G * dr.T)[0]
        )
        assert R * G * R.T == G and R**2 == sp.eye(28)
        assert L1 * R == L1 and L2 * R == L2 and rb[2:, :] * R == rb[2:, :]
        T = P * R * pi
        assert all(x.is_Integer for x in T)
        dt = shift * P * (R - sp.eye(28)) * pi
        dk = 3 * (shift * P - hr) * (R - sp.eye(28)) * pi
        assert all(x.is_Integer for x in dt) and all(x.is_Integer for x in dk)
        pp = []
        for g, left, r, h in data:
            matches = [
                n
                for n, (gg, ll, rr, hh) in enumerate(data)
                if (g, left * R, r * R, h) == (gg, ll, rr, hh)
            ]
            assert len(matches) == 1
            pp.append(matches[0])
        assert pp[i] == j and pp[j] == i and pp[k] == k
        g, s, h, r, d, p = sing[si]
        assert (
            sp.Matrix([s]) * R == sp.Matrix([s]) and sp.Matrix([p]) * rb * R == sp.Matrix([p]) * rb
        )
        diff = dl + dr
        assert all(x.is_Integer for x in diff * pi) and (diff * G * diff.T)[0] == 0
        for f in (i, j, k):
            assert (diff * G * (data[f][1] + data[f][2]).T)[0] == 0
        assert (diff * G * (sp.Matrix([s]) + sp.Matrix([p]) * rb).T)[0] == 0
        # All spectator/ right charge pairings on these external
        # momenta are invariant, and the plane-2 current root set is
        # preserved as a set; the actual current coefficients need
        # the additional operator lift.
        MR = rb * R * rb.T * (rb * rb.T).inv()
        assert MR[2:, 2:] == sp.eye(4)
        assert MR[:2, 2:] == sp.zeros(2, 4) and MR[2:, :2] == sp.zeros(4, 2)
        ph = hr * G * rb.T * RG.inv()
        rt = [
            sp.Matrix([u])
            for u in short_vectors_exact((-RG[:2, :2]).tolist(), 2)
            if (sp.Matrix([u]) * (-RG[:2, :2]) * sp.Matrix(u))[0] == 2
        ]
        pos = {tuple(u) for u in rt if (u * RG[:2, :2] * ph[:, :2].T)[0] % 1 == (-Z6II_V[2]) % 1}
        # Z6II_V[2] is the second internal plane.
        assert len(pos) == 3
        assert {tuple(sp.Matrix([u]) * MR[:2, :2]) for u in pos} == pos
        Rs.append(R)
        Ts.append(T)
        perms.append(tuple(pp))
        print(
            "flavor reflection",
            i,
            j,
            "perm",
            pp,
            "source fixed",
            si,
            "shift defects integral; delta null integral",
            flush=True,
        )
    assert (Rs[0] * Rs[1]) ** 3 == sp.eye(28) and Rs[0] * Rs[1] != sp.eye(28)
    print("flavor reflections generate S3 on lattice", flush=True)
    # Construct a pair of honest sign lifts on the even integral
    # lattice for Coxeter presentation s^2=t^2=(st)^3=1.
    n = 28
    gram = P * G * P.T
    assert all(x.is_Integer for x in gram) and all(gram[i, i] % 2 == 0 for i in range(n))
    coc = sp.zeros(n)
    for i in range(n):
        coc[i, i] = gram[i, i] // 2 % 2
        for j in range(i):
            coc[i, j] = gram[i, j] % 2

    def mod(M):
        return M.applyfunc(lambda x: int(x) % 2)

    ts = [mod(T) for T in Ts]
    ds = [mod(T * coc * T.T - coc) for T in ts]
    assert all(D == D.T and all(D[i, i] == 0 for i in range(n)) for D in ds)
    cols = [tuple(tuple(int(T[i, j]) for j in range(n)) for i in range(n)) for T in ts]
    qps = [[(i, j) for i, j in combinations(range(n), 2) if D[i, j]] for D in ds]

    def step(v, s):
        return tuple(sum(v[i] * cols[s][i][j] for i in range(n)) % 2 for j in range(n))

    def bit(v):
        return sum(int(x) % 2 << i for i, x in enumerate(v))

    def linear(v, word):
        a = 0
        b = 0
        for s in word:
            a ^= bit(v) << (n * s)
            b ^= sum(v[i] * v[j] for i, j in qps[s]) % 2
            v = step(v, s)
        return a, b, v

    rels = ((0, 0), (1, 1), (0, 1, 0, 1, 0, 1))
    basis = [tuple(int(i == j) for j in range(n)) for i in range(n)]
    eq = []
    for word in rels:
        for v in basis:
            a, b, u = linear(v, word)
            assert u == v
            eq.append((a, b))
    # Fix both E8 factors and the D4 simple roots pointwise as
    # lattice vertex operators. This is possible in the shared cocycle.
    for s in (0, 1):
        for row in (L1.col_join(L2).col_join(rb[2:, :]) * pi).tolist():
            assert all(x.is_Integer for x in row)
            v = tuple(int(x) % 2 for x in row)
            a, b, u = linear(v, (s,))
            assert u == v
            eq.append((a, b))
    # In a common SU3 matrix convention the Coxeter-eigen Cartan
    # becomes E12+E23+E31 by the finite Fourier transform. In lattice
    # root conventions E13=[E12,E23]=epsilon(a1,a2)V_{a1+a2},
    # while [V_a,V_-a]=-H_a. Therefore E31=-epsilon(a1,a2)V_-sum.
    a1, a2 = rb[0, :] * pi, rb[1, :] * pi
    eps = (-1) ** int((a1 * coc * a2.T)[0] % 2)
    jj = {tuple(a1): 1, tuple(a2): 1, tuple(-a1 - a2): -eps}
    # Both reflections preserve this root triangle; require a minus
    # on the bosonic current, which a minus on the complex fermion
    # of plane two can compensate. The fermion Ramond lift remains
    # separate from the lattice sign calculation.
    for s, T in enumerate(Ts):
        for p, c in jj.items():
            target = tuple(sp.Matrix([p]) * T)
            assert target in jj
            need = 0 if c == -jj[target] else 1
            v = tuple(int(x) % 2 for x in p)
            aa, bb, u = linear(v, (s,))
            assert u == tuple(int(x) % 2 for x in target)
            eq.append((aa, bb ^ need))
    piv = {}
    for a, b in eq:
        while a:
            j = a.bit_length() - 1
            if j not in piv:
                piv[j] = (a, b)
                break
            z, c = piv[j]
            a ^= z
            b ^= c
        if not a:
            assert b == 0
    signbits = 0
    for j, (a, b) in sorted(piv.items()):
        if ((a & signbits).bit_count() % 2) ^ b:
            signbits |= 1 << j
    assert all((a & signbits).bit_count() % 2 == b for a, b in eq)
    # The sign of a relation is a character. Check all single and
    # pair sums independently, to guard the cocycle sign convention.
    for word in rels:
        for v in basis + [
            tuple(a ^ b for a, b in zip(u, v, strict=True)) for u, v in combinations(basis, 2)
        ]:
            a, b, u = linear(v, word)
            assert u == v and (a & signbits).bit_count() % 2 == b
    print(
        "S3 integral-lattice sign lifts (plane-2 current odd): binary rank",
        len(piv),
        "free",
        2 * n - len(piv),
        "sign bits",
        hex(signbits),
        flush=True,
    )
    # The same flavor group is free and transitive on the six
    # neutral W5 triangles. This reduces potentially independent
    # physical normalizations, once the operator lift is established.
    from opus_b46_su9_w5_effective import TRI

    group = {tuple(range(9))}
    todo = list(group)
    while todo:
        v = todo.pop()
        for p in perms:
            y = tuple(p[i] for i in v)
            if y not in group:
                group.add(y)
                todo.append(y)
    assert len(group) == 6 and {tuple(sorted(p[i] for i in TRI[0])) for p in group} == set(TRI)
    print("S3 acts freely and transitively on six neutral W5 triangles", flush=True)
    assert len(piv) == 50 and perms == [(1, 0, 3, 2, 4, 5, 6, 8, 7), (0, 4, 2, 5, 1, 3, 7, 6, 8)]
    return perms, len(piv), Rs


def toral_module_certificate(saved, right, mom, shift, Rs):
    """The reflection is trivial on all 144 shifted-toral module labels.

    This is also a short counterexample to using one alternating
    bimultiplicative cocycle on the whole fractional charge lattice.
    """
    from opus_b46_su9_toral import projector
    from sympy.matrices.normalforms import hermite_normal_form, smith_normal_form
    from sympy.polys.domains import ZZ

    _, G, P, L1, L2, Z, rb, hr = right[0]
    pi = P.inv()
    tor = sp.eye(28) - projector(L1.col_join(L2), G)
    assert all(x.is_Integer for x in P * tor * pi)
    D = hermite_normal_form((P * tor * pi).T.applyfunc(int)).T * P
    gg = D * G * D.T
    assert D.shape == (12, 28) and gg.det() == 1
    di = G * D.T * gg.inv()
    h = shift * P * tor * di
    k = 3 * (shift * P - hr) * tor * di
    assert all(x.is_Integer for x in 6 * h) and all(x.is_Integer for x in 2 * k)
    E = hermite_normal_form((6 * sp.eye(12)).col_join(6 * h).col_join(6 * k).T.applyfunc(int)).T / 6
    B0 = E.inv()
    assert B0.det() == 12 and all(x.is_Integer for x in B0)
    assert [
        (j, e) for j in range(6) for e in range(2) if all(x.is_Integer for x in j * h + e * k)
    ] == [(0, 0)]
    # The dual of the enlarged charge lattice is exactly the local
    # shift-invariant sublattice. Its discriminant is order 144.
    L0 = (gg * E.T).inv()
    assert abs(L0.det()) == 12 and all(x.is_Integer for x in L0)
    assert L0 * gg * E.T == sp.eye(12)
    dg = L0 * gg * L0.T
    smith = smith_normal_form(dg, domain=ZZ)
    assert tuple(abs(smith[i, i]) for i in range(12)) == (1,) * 8 + (2, 2, 2, 18)
    for R in Rs:
        rt = D * R * di
        assert all(x.is_Integer for x in rt)
        assert all(x.is_Integer for x in E * (rt - sp.eye(12)) * L0.inv())
    # Differences of the swapped external charges are local null
    # vectors orthogonal to the charges they exchange.
    lab, _ = helper(saved)
    fam = [(g, s, r) for (g, s, r), c in saved[4].items() if c["9"]]
    for i, j in ((0, 1), (3, 5)):
        vv = []
        for f in (i, j):
            g, s, r = fam[f]
            (p,) = mom[g, lab(add(saved[5][5], s)), tuple(x - F(1, 2) for x in r)]
            vv.append((sp.Matrix([s]) + sp.Matrix([p]) * rb) * di)
        assert all(x.is_Integer for v in vv for x in v * B0)
        delta = vv[0] - vv[1]
        assert all(x.is_Integer for x in delta * L0.inv())
        assert (delta * gg * delta.T)[0] == (delta * gg * vv[0].T)[0] == 0
        print(
            "same local module, flavor pair",
            i,
            j,
            "delta.H,K",
            (delta * gg * h.T)[0],
            (delta * gg * k.T)[0],
            flush=True,
        )
    # The adjoint/anti84 toral momenta of the t W5 pair sum to
    # P_D. For the s pair they sum to -P_D. Their common local
    # module has order two, and 2P_D is an integral D4 vector
    # fixed by the sign lifts above. In any compatible operator
    # lift the two pairs have the same transformation phase.
    hA = (F(-1, 2), F(0), F(-1, 2))
    cq = lab(neg(add(*(saved[5][i] for i in (5, 6, 7)))))
    (pa,) = mom[A, (0,) * 14, hA]
    (pc,) = mom[B, cq, hA]
    (pb,) = mom[B, (0,) * 14, hA]
    (ps,) = mom[A, cq, hA]
    assert add(pa, pc, pb, ps) == (0,) * 6
    pD = sp.Matrix([add(pa, pc)]) * rb
    assert all(x.is_Integer for x in 2 * sp.Matrix([add(pa, pc)]))
    assert not any(add(pa, pc)[:2])
    assert all(x.is_Integer for x in 2 * pD * di * L0.inv())
    assert not all(x.is_Integer for x in pD * di * L0.inv())
    assert all(pD * R == pD for R in Rs)
    print("W5 adjoint/anti84 toral pair class order 2; twice is fixed integral D4", flush=True)
    # A single alternating, bilinear extended commutator cannot
    # reproduce all local exchange signs. The s-label charge v has
    # 2v in the local lattice with odd pairing 2 v^2. Bilinearity
    # and alternation would instead give E(2v,v)=0 mod 2.
    v = 3 * h + k
    assert all(x.is_Integer for x in 2 * v * L0.inv())
    assert not all(x.is_Integer for x in v * L0.inv())
    assert (2 * v * gg * v.T)[0] == 29
    assert (h * gg * h.T)[0] == -F(1, 18) and all(x.is_Integer for x in 18 * h * L0.inv())
    print(
        "toral local discriminant 2^3 x 18; both reflections trivial; "
        "2v.v=29: need the sector associator",
        flush=True,
    )
    return dg


if __name__ == "__main__":
    from opus_b46_su9_flavor_monoid import rebuild

    saved, right, mom, shift = rebuild(with_shift=True)
    screen(saved, right, mom)
    _, _, Rs = flavor_reflections(saved, right, mom, shift)
    toral_module_certificate(saved, right, mom, shift, Rs)

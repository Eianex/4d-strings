"""Explicit carry cocycle on M=Lambda0* and flavor reflection lifts.

All phases are exact rational exponents. The toral shift/projector
calculation is in the established factorized partial toral frame;
it does not evaluate the left-cover W5 amplitudes.
"""

from fractions import Fraction as F
from functools import cache
from itertools import combinations, product

import sympy as sp
from opus_b46_su9_toral import projector
from opus_b46_su9_w6_spectator import flavor_reflections
from sympy.matrices.normalforms import hermite_normal_form as hnf


def row(v):
    return sp.Matrix([v])


def ints(v):
    assert all(x.is_Integer for x in v)
    return tuple(map(int, v))


def imat(M):
    assert all(x.is_Integer for x in M)
    return tuple(tuple(map(int, r)) for r in M.tolist())


def add(a, b):
    return tuple(x + y for x, y in zip(a, b, strict=True))


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b, strict=True))


def mul(a, b):
    return tuple(sum(x * y for x, y in zip(a, v, strict=True)) for v in zip(*b, strict=True))


def frac(x):
    return F(x) % 1


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


class Carry:
    def __init__(self, D, E, L0, G, P, Rs):
        self.E = E
        self.B0 = E.inv()
        self.gamma_basis = imat(self.B0)
        self.n = 12
        self.zero = (0,) * 12
        self.eye = imat(sp.eye(12))
        self.H = imat(hnf((L0 * self.B0).T).T)
        self.reps = tuple(product(*(range(self.H[i][i]) for i in range(12))))
        assert len(self.reps) == 144
        S = E * D * P.inv()
        self.den = sp.ilcm(*(x.q for x in S))
        self.embed = imat(self.den * S)
        self.gram = E * D * G * D.T * E.T
        self.gden = sp.ilcm(*(x.q for x in self.gram))
        self.gmat = imat(self.gram * self.gden)
        gram = P * G * P.T
        U = sp.zeros(28)
        for i in range(28):
            U[i, i] = int(gram[i, i] // 2) % 2
            for j in range(i):
                U[i, j] = int(gram[i, j]) % 2
        self.U = imat(U)
        di = G * D.T * (D * G * D.T).inv()
        self.Rs = tuple(imat(E * D * R * di * self.B0) for R in Rs)
        Ts = [P * R * P.inv() for R in Rs]
        bits = 0x4000320800010
        self.pairs = []
        self.lbits = []
        for i, T in enumerate(Ts):
            delta = (T * U * T.T - U).applyfunc(lambda x: int(x) % 2)
            assert delta == delta.T and not any(delta[j, j] for j in range(28))
            self.pairs.append(tuple((a, b) for a, b in combinations(range(28), 2) if delta[a, b]))
            self.lbits.append((bits >> (28 * i)) & ((1 << 28) - 1))

    @cache  # noqa: B019 -- one lattice per certificate
    def rep(self, p):
        v = list(p)
        for i in range(11, -1, -1):
            c = v[i] // self.H[i][i]
            if c:
                v = [x - c * y for x, y in zip(v, self.H[i], strict=True)]
        return tuple(v)

    @cache  # noqa: B019 -- one lattice per certificate
    def full(self, p):
        a = mul(p, self.embed)
        if any(x % self.den for x in a):
            return None
        return tuple(x // self.den for x in a)

    def gam(self, p):
        return self.full(p) is not None

    def inner(self, p, q):
        return F(dot(mul(p, self.gmat), q), self.gden)

    @cache  # noqa: B019 -- one lattice per certificate
    def eg(self, p, q):
        a, b = self.full(p), self.full(q)
        assert a is not None and b is not None
        return dot(mul(a, self.U), b) % 2

    @cache  # noqa: B019 -- one lattice per certificate
    def u(self, p):
        if not self.gam(p):
            return 0
        r = self.rep(p)
        return self.eg(sub(p, r), r)

    @cache  # noqa: B019 -- one lattice per certificate
    def eta(self, a, b):
        if not (self.gam(a) and self.gam(b)):
            return 0
        c = self.rep(add(a, b))
        carry = sub(add(a, b), c)
        return self.eg(a, b) ^ self.eg(carry, c)

    @cache  # noqa: B019 -- one lattice per certificate
    def eps(self, p, q):
        a, b = self.rep(p), self.rep(q)
        lam, mu = sub(p, a), sub(q, b)
        c = self.rep(add(a, b))
        carry = sub(add(a, b), c)
        chi = self.inner(a, mu)
        assert chi.denominator == 1
        val = int(chi) % 2 ^ self.eg(lam, mu) ^ self.eg(add(lam, mu), carry) ^ self.eta(a, b)
        return val ^ self.u(p) ^ self.u(q) ^ self.u(add(p, q))

    def assoc(self, p, q, r):
        return self.eps(p, q) ^ self.eps(add(p, q), r) ^ self.eps(q, r) ^ self.eps(p, add(q, r))

    def braid(self, p, q):
        return (F(self.eps(p, q) ^ self.eps(q, p)) - self.inner(p, q)) % 2

    @cache  # noqa: B019 -- one lattice per certificate
    def rot(self, p, i):
        return mul(p, self.Rs[i])

    @cache  # noqa: B019 -- one lattice per certificate
    def delta(self, p, q, i):
        return self.eps(self.rot(p, i), self.rot(q, i)) ^ self.eps(p, q)

    def parent_sign(self, p, i):
        a = self.full(p)
        assert a is not None
        bits = sum((v % 2) << j for j, v in enumerate(a))
        return (sum(a[u] * a[v] for u, v in self.pairs[i]) + (bits & self.lbits[i]).bit_count()) % 2

    @cache  # noqa: B019 -- one lattice per certificate
    def rho0(self, p, i):
        v = self.zero
        ans = 0
        for j, k in enumerate(p):
            if k == 0:
                continue
            u = self.eye[j] if k > 0 else tuple(-x for x in self.eye[j])
            su = 0 if k > 0 else self.delta(self.eye[j], u, i)
            for _ in range(abs(k)):
                ans ^= su ^ self.delta(v, u, i)
                v = add(v, u)
        assert v == p
        return ans

    def parent_compatible(self, i):
        r = sp.Matrix([F(self.parent_sign(p, i) ^ self.rho0(p, i), 2) for p in self.gamma_basis])
        ell = self.E * r
        return tuple(F(x) for x in ell)

    def rho(self, p, i, ell):
        return (F(self.rho0(p, i), 2) + dot(p, ell)) % 1


def setup(data):
    saved, right, mom, shift = data
    perms, _, Rs = flavor_reflections(saved, right, mom, shift)
    orb, G, P, L1, L2, Z, rb, hr = right[0]
    pi = P.inv()
    tor = sp.eye(28) - projector(L1.col_join(L2), G)
    D = hnf((P * tor * pi).T.applyfunc(int)).T * P
    whole = L1.col_join(L2).col_join(D)
    assert abs((whole * pi).det()) == 1
    assert (L1 * G * L1.T).det() == (L2 * G * L2.T).det() == 1
    for R in Rs:
        assert R * orb.gram_l * R.T == orb.gram_l
        assert R * orb.gram_r * R.T == orb.gram_r
    gg = D * G * D.T
    di = G * D.T * gg.inv()
    h = shift * P * tor * di
    k = 3 * (shift * P - hr) * tor * di
    E = hnf((6 * sp.eye(12)).col_join(6 * h).col_join(6 * k).T.applyfunc(int)).T / 6
    L0 = (gg * E.T).inv()
    C = Carry(D, E, L0, G, P, Rs)
    hh, kk = ints(h * C.B0), ints(k * C.B0)
    return C, hh, kk, (saved, right, mom, shift, perms, Rs, di)


def certificate(C, h, k):
    import random

    rng = random.Random(44)
    assert all(C.rep(C.rot(v, i)) == v for v in C.reps for i in (0, 1))
    assert all(C.rep(C.rot(v, i)) == C.rep(v) for v in C.eye for i in (0, 1))
    # Every p in M is in a unique shifted parent sector.
    reps = [
        (j, e, tuple(j * x + e * y for x, y in zip(h, k, strict=True)))
        for j, e in product(range(6), range(2))
    ]

    @cache  # noqa: B019 -- one lattice per certificate
    def sec(p):
        (g,) = [(j, e) for j, e, q in reps if C.gam(sub(p, q))]
        return g

    assert len({sec(v) for v in C.reps}) == 12
    for v in C.eye:
        for i in (0, 1):
            d = sub(C.rot(v, i), v)
            assert (
                C.rep(d) == C.zero and C.inner(d, h).denominator == C.inner(d, k).denominator == 1
            )
    print(
        "all shifted momentum phases under h,k fixed, 144 discriminant classes, 12 sectors",
        flush=True,
    )
    loc = tuple(C.H)
    test = C.eye + loc + C.gamma_basis + C.reps
    # Algebraic proof is carry/commutator identity; these independent
    # exact controls cover parent and nontrivial local insertions.
    for p, q in product(C.gamma_basis, repeat=2):
        assert C.eps(p, q) == C.eg(p, q)
    for _ in range(800):
        a, b, c = (rng.choice(test) for _ in range(3))
        assert C.assoc(a, b, c) == C.assoc(C.rep(a), C.rep(b), C.rep(c))
        assert C.braid(a, b) == C.braid(C.rep(a), C.rep(b))
        if _ < 300:
            v = rng.choice(loc)
            assert C.assoc(v, a, b) == C.assoc(a, v, b) == C.assoc(a, b, v) == 0
            assert C.assoc(C.rot(a, 0), C.rot(b, 0), C.rot(c, 0)) == C.assoc(a, b, c)
    print("carry cocycle parent, normalized associator and class braiding controls", flush=True)
    ell = [C.parent_compatible(i) for i in (0, 1)]

    def phase(p, i):
        return C.rho(p, i, ell[i])

    for i in (0, 1):
        for p in C.gamma_basis:
            assert phase(p, i) == F(C.parent_sign(p, i), 2)
        for _ in range(400):
            p, q = rng.choice(test), rng.choice(test)
            assert frac(phase(add(p, q), i) - phase(p, i) - phase(q, i)) == F(C.delta(p, q, i), 2)
    print(
        "both fractional lifts compatible with parent signs; phase denominators",
        [[x.denominator for x in e] for e in ell],
        flush=True,
    )
    words = ((0, 0), (1, 1), (0, 1, 0, 1, 0, 1))

    def relation(p, w):
        z = p
        t = F(0)
        for i in w:
            t += phase(z, i)
            z = C.rot(z, i)
        assert z == p
        return frac(t)

    defects = [[relation(p, w) for p in C.eye] for w in words]
    print("Coxeter defect on M basis", defects, flush=True)
    chars = list(product(range(6), range(2)))
    sol = []
    for a, b in product(chars, repeat=2):
        ok = True
        for p in C.eye:
            j, e = sec(p)
            a0 = F(a[0] * j, 6) + F(a[1] * e, 2)
            b0 = F(b[0] * j, 6) + F(b[1] * e, 2)
            if any(
                frac(x + y) != 0
                for x, y in zip(
                    (relation(p, w) for w in words), (2 * a0, 2 * b0, 3 * (a0 + b0)), strict=True
                )
            ):
                ok = False
                break
        if ok:
            sol.append((a, b))
    print("simultaneous Coxeter extensions modulo quantum characters", sol, flush=True)
    if sol:
        a, b = sol[0]

        def phase2(p, i):
            j, e = sec(p)
            c = (a, b)[i]
            return frac(phase(p, i) + F(c[0] * j, 6) + F(c[1] * e, 2))
    else:
        phase2 = phase
    assert sol, "no simultaneous toral S3 lift"
    # The residual relations are characters on M once the two
    # maps preserve products. Checking the basis suffices;
    # all discriminant representatives are an additional control.
    for p in C.reps:
        for word in words:
            q = p
            val = F(0)
            for i in word:
                val += phase2(q, i)
                q = C.rot(q, i)
            assert q == p and frac(val) == 0
    # Complete check on all discriminant representatives, stronger
    # than using only the integral basis for the character argument.
    for i in (0, 1):
        for p, q in product(C.reps, repeat=2):
            assert C.delta(p, q, i) == C.delta(q, p, i)
            assert frac(phase2(add(p, q), i) - phase2(p, i) - phase2(q, i)) == F(
                C.delta(p, q, i), 2
            )
    print("both lifted multiplication laws on all 2*144^2 representative pairs", flush=True)
    return phase2, sec, sol


def phase_checks(C, ph, more):
    from opus_b46_su9_flat import A, B, add, neg
    from opus_b46_su9_flavor_monoid import spectrum
    from opus_b46_su9_star_all_flavors import FIBRES
    from opus_b46_su9_w5_effective import TRI
    from opus_b46_su9_w5_screens import helper

    saved, right, mom, shift, perms, Rs, di = more
    sing, _, fam = spectrum(saved, right, mom)
    q, _ = helper(saved)
    w = saved[5]
    rb = right[0][-2]

    def tor(p, ss=None):
        v = row(p) * rb
        if ss is not None:
            v += row(ss)
        return ints(v * di * C.B0)

    fp = []
    fh = []
    for g, s, r in fam:
        h = tuple(x - F(1, 2) for x in r)
        (p,) = mom[g, q(add(w[5], s)), h]
        fp.append(tor(p, s))
        fh.append(F(h[1]))
    ha = (F(-1, 2), F(0), F(-1, 2))
    cq = q(neg(add(*(w[j] for j in (5, 6, 7)))))
    ads = {g: tor(next(iter(mom[g, (0,) * 14, ha]))) for g in (A, B)}
    cs = {g: tor(next(iter(mom[g, cq, ha]))) for g in (A, B)}
    for i, perm in enumerate(perms):
        pf = [frac(ph(p, i) + hh / 2) for p, hh in zip(fp, fh, strict=True)]
        pa = {g: ph(p, i) for g, p in ads.items()}
        pc = {g: ph(p, i) for g, p in cs.items()}
        assert all(C.rot(p, i) == p for p in list(ads.values()) + list(cs.values()))
        assert all(frac(pa[g] + pc[g]) == 0 for g in (A, B))
        assert all(p in (0, F(1, 2)) for p in list(pa.values()) + list(pc.values()))
        assert all(C.rot(fp[f], i) == fp[perm[f]] for f in range(9))
        # Two W5 species, common phase ratio; row/column product.
        assert frac(pa[A] + pc[B]) == frac(pa[B] + pc[A])
        assert frac(sum(pf) + 3 * (pa[A] + pc[B])) == F(1, 2)
        print("reflection", i, "scalar F phases", pf, "A/C phases", pa, pc, flush=True)
        for j, ts in FIBRES.items():
            g, s, h, _, _, p = sing[j]
            Pj = tor(p, s)
            if C.rot(Pj, i) != Pj:
                continue
            (t,) = [t for t in ts if tuple(sorted(perm[f] for f in t)) == t]
            sp0 = frac(ph(Pj, i) + F(h[1]) / 2)
            species = ((A, B), (B, A)) if j in (2, 5, 8) else ((A, A), (B, B))
            for gc, ga in species:
                assert frac(sp0 + sum(pf[f] for f in t) + pc[gc] + pa[ga]) == F(1, 2)
            print("fixed W6 spectator", j, "scalar phase sum 1/2, both species", flush=True)
    print("all external phase checks passed", flush=True)

    # A common quantum character j/6 compensates the fractional
    # fermion rotation under squaring. It also makes A/C even.
    def scalar(p, i, g, h2):
        return frac(ph(p, i) + F(h2) / 2 + F(g[0], 6))

    # Current signs in the same parent cocycle and toral coordinates.
    a, b = (ints(rb[j, :] * di * C.B0) for j in (0, 1))
    root = {a: 1, b: 1, tuple(-x - y for x, y in zip(a, b, strict=True)): -((-1) ** C.eg(a, b))}
    for i in (0, 1):
        for p, c in root.items():
            r = C.rot(p, i)
            assert ph(p, i) in (0, F(1, 2))
            assert c * (-1) ** int(2 * ph(p, i)) == -root[r]
        for j in range(2, 6):
            p = ints(rb[j, :] * di * C.B0)
            assert C.rot(p, i) == p and ph(p, i) == 0
    print("A2 bosonic current odd, D4 parent currents fixed", flush=True)
    lab, split = helper(saved)
    ri = rb.T * (rb * rb.T).inv()
    Sset = set()
    for (g, q0, h), ps in mom.items():
        v, s = split(q0)
        assert frac(F(h[1]) + F(g[0], 3)) == 0
        for p in ps:
            P0 = tor(p, s)
            for i, R in enumerate(Rs):
                q1 = lab(add(v, tuple(row(s) * R)))
                p1 = tuple(F(x) for x in row(p) * rb * R * ri)
                assert p1 in mom[g, q1, h], (g, q0, h, p, i, q1, p1, mom[g, q1, h])
                P1 = tor(p1, tuple(row(s) * R))
                assert C.rot(P0, i) == P1
                assert frac(scalar(P0, i, g, h[1]) + scalar(P1, i, g, h[1])) == 0
            zz = P0
            phase_sum = F(0)
            for i in (0, 1) * 3:
                phase_sum += scalar(zz, i, g, h[1])
                zz = C.rot(zz, i)
            assert zz == P0 and frac(phase_sum) == 0
            Sset.add((g, q0, h))
    print(
        "scalar Coxeter square and both reflections close on all",
        len(Sset),
        "massless labels",
        flush=True,
    )
    fphase = []
    for i, perm in enumerate(perms):
        pp = [scalar(p, i, g, hh) for p, (g, _, _), hh in zip(fp, fam, fh, strict=True)]
        assert all(x in (0, F(1, 2)) for x in pp)
        assert all(pp[f] == pp[perm[f]] for f in range(9))
        assert not any(scalar(p, i, g, 0) for z in (ads, cs) for g, p in z.items())
        fphase.append(pp)
    # W5 normalizations in class order: the sign is determined
    # by W's R-character and covariance of the three F's.
    signs = {TRI[0]: 0}
    todo = [TRI[0]]
    while todo:
        t = todo.pop()
        for i, perm in enumerate(perms):
            u = tuple(sorted(perm[f] for f in t))
            b = (signs[t] + 1 + sum(int(2 * fphase[i][f]) for f in t)) % 2
            if u in signs:
                assert signs[u] == b
            else:
                signs[u] = b
                todo.append(u)
    assert len(signs) == 6 and sum(signs.values()) % 2 == 0
    print(
        "W5 relative coefficient signs in class order", [(-1) ** signs[t] for t in TRI], flush=True
    )
    # Explicit rephasing of F's makes the six coefficients common.
    ls = next(
        bits
        for bits in product((0, 1), repeat=9)
        if all(sum(bits[f] for f in t) % 2 == signs[t] for t in TRI)
    )
    print("F rephasing bits", ls, flush=True)
    SQ = sp.Matrix([s for g, s, r in fam])
    piv = list(SQ.rref()[1])
    assert len(piv) == 4
    SQ = SQ[:, piv]
    den = sp.ilcm(*(x.q for x in SQ))
    SQ = den * SQ
    assert all(x.is_Integer for x in SQ)
    L = hnf(SQ.T.applyfunc(int)).T
    Linv = L.inv()
    fc = SQ * Linv
    assert all(x.is_Integer for x in fc)
    betas = []
    for i, perm in enumerate(perms):
        phases = [(int(2 * fphase[i][f]) + ls[f] + ls[perm[f]]) % 2 for f in range(9)]
        assert all(sum(phases[f] for f in t) % 2 == 1 for t in TRI)
        # Therefore the remaining phase relative to -1 is a spectator
        # torus character (all six primitive neutral circuits give +1).
        beta = next(
            b
            for b in product((0, 1), repeat=4)
            if all(
                (sum(int(fc[f, j]) * b[j] for j in range(4)) + phases[f]) % 2 == 1 for f in range(9)
            )
        )
        betas.append(beta)
        assert all(
            (sum(int(fc[perm[f], j]) * beta[j] for j in range(4)) + phases[f]) % 2 == 1
            for f in range(9)
        )
        print(
            "after rephasing R",
            i,
            "scalar F signs",
            [(-1) ** a for a in phases],
            "compensating torus character",
            beta,
            flush=True,
        )
    smap = []
    sphase = []
    ss0 = {j: (tor(sing[j][5], sing[j][1]), sing[j][0], sing[j][2]) for j in FIBRES}
    for i in (0, 1):
        mp = {}
        pp = {}
        for j, (p, g, h) in ss0.items():
            (k,) = [k for k, (q, gg, hh) in ss0.items() if (C.rot(p, i), g, h) == (q, gg, hh)]
            qk = row(sing[k][1])[:, piv] * den * Linv
            assert all(x.is_Integer for x in qk)
            pp[j] = frac(
                scalar(p, i, g, h[1]) + F(sum(int(qk[jj]) * betas[i][jj] for jj in range(4)), 2)
            )
            mp[j] = k
            if j == k:
                assert pp[j] == 0
        smap.append(mp)
        sphase.append(pp)
    for j in ss0:
        for word in ((0, 0), (1, 1), (0, 1, 0, 1, 0, 1)):
            k = j
            t = F(0)
            for i in word:
                t += sphase[i][k]
                k = smap[i][k]
            assert k == j and frac(t) == 0
    print("compensated scalar S stabilizers all +, exact group laws on all nine", flush=True)
    print("scalar S3 exact; Ramond spin remains a central sign", flush=True)


if __name__ == "__main__":
    from opus_b46_su9_flavor_monoid import rebuild

    data = rebuild(with_shift=True)
    C, h, k, more = setup(data)
    ph, sec, sol = certificate(C, h, k)
    phase_checks(C, ph, more)
    print("end", flush=True)

# ruff: noqa: E501
r"""Exact cubic and quartic coefficients of W for the a2cubed models with one twist state (d = 1).

W = g_st C_ijk phi phi phi + g_st^2 sqrt(alpha') lam_ijkl phi phi phi phi, one term per monomial written
as (1/n!) sum over orderings: C and lam are the derivatives d^3 W and d^4 W with unit-norm (canonical, Kahler
metric 1 at the rational point, Kahler normal coordinates) fields. lam = I / (2 pi), I the integral over one position:
  0 twist fields: sum over images and picture-changing roots of  int z^a (1-z)^b x c.c.
  2 twist fields: z = w^2, one image per field,                 int w^a (1-w)^b (1+w)^c x c.c.
Fermions: two fields in picture -1/2 with spins + and -; one boson in picture -1, one in picture 0.
"""

import itertools
from fractions import Fraction as Fr
from functools import lru_cache

import mpmath as mp
import numpy as np
from higher_couplings_algebra import DIM, Algebra, S

mp.mp.dps = 40


def e1(x):
    return mp.expjpi(2 * mp.mpf(x.numerator) / x.denominator) if isinstance(x, Fr) else mp.expjpi(2 * x)


# ---------------------------------------------------------------- integrals
def sphere(a, b, ab, bb):
    """int d^2z z^a (1-z)^b conj(z)^ab conj(1-z)^bb, d^2z = dx dy."""
    g, r = mp.gamma, mp.rgamma
    return mp.pi * g(1 + a) * g(1 + b) * g(-1 - ab - bb) * r(-ab) * r(-bb) * r(a + b + 2)


def seg(a, b, c):
    """int_0^1 w^a (1-w)^b (1+w)^c dw, continued."""
    return mp.beta(a + 1, b + 1) * mp.hyp2f1(-c, a + 1, a + b + 2, -1)


def cover(a, b, c, ab, bb, cb):
    """int d^2w w^a (1-w)^b (1+w)^c x conj(w)^ab ... over the plane (differences a - ab ... integers)."""
    s1 = mp.sinpi(bb) * seg(a, b, c) * seg(-ab - bb - cb - 2, bb, cb)
    s2 = mp.sinpi(cb) * seg(a, c, b) * seg(-ab - bb - cb - 2, cb, bb)
    n = int(mp.nint(a - ab))
    return -s1 - (-1) ** n * s2


def rat(x):
    f = Fr(x).limit_denominator(1000)
    assert abs(float(f) - x) < 1e-6
    return f


class Amplitude:
    def __init__(self, path):
        al = self.al = Algebra(path)
        self.K0 = np.zeros(DIM)
        self.K0[33] = -2 * S
        self.T = [i for i, t in enumerate(al.tw) if t]
        self.Q = {}
        for sp in (1, -1):
            q = al.fshift.copy()
            q[28:30] = sp * S / 2
            self.Q[sp] = q, al.coef(q)
            assert al.eta(self.Q[sp][1]) == 0, "supercharge not invariant"
        # roots of T_F with their phases: N-invariant sums, one free phase per plane
        self.pco = []
        for i in range(3):
            vs = [v for j, v in al.pco if j == i]
            ks = [al.coef(v) for v in vs]
            ph = [None] * 3
            for a in range(3):
                if ph[a] is not None:
                    continue
                ph[a] = Fr(0)
                im = vs[a] @ al.N
                b = next(j for j in range(3) if np.abs(vs[j] - im).max() < 1e-6)
                t = al.eta(ks[a])
                if b == a:
                    assert t == 0
                else:
                    ph[b] = t
            self.pco += list(zip(vs, ks, ph, strict=True))
        b0 = al.vec(self.T[0], -0.5, -1)
        self.free = al.twisted(b0)
        self.kappa = {}
        self.solve_kappa()
        self.terms = lru_cache(None)(self._terms)
        self.i0 = lru_cache(None)(self._i0)
        self.i2 = lru_cache(None)(self._i2)

    # ------------------------------------------------------------ twist fields
    def tket(self, i, sp):
        """(momentum, phase) of the fermion component Q |T_i>."""
        al, v = self.al, self.al.vec(i)
        q, kq = self.Q[sp]
        return v + q, al.c(kq, v)

    def section(self, d):
        """Some lattice vector with N-even part d."""
        al = self.al
        x = np.linalg.lstsq(((al.b[:al.ns] + al.b[:al.ns] @ al.N) / 2).T, d, rcond=None)[0]
        n = np.zeros(al.rank, np.int64)
        n[:al.ns] = np.round(x)
        assert np.abs(n @ al.b @ (np.eye(DIM) + al.N) / 2 - d).max() < 1e-3
        return n

    def solve_kappa(self):
        """kappa(A) from symmetry of <T_A V T_B> in A, B; checked on all pairs."""
        ket = {i: self.tket(i, -1) for i in self.T}
        out = {i: self.tket(i, 1)[0] for i in self.T}
        ref = self.T[0]
        self.kappa[ref] = Fr(0)
        bad = 0

        def diff(a, b):                                     # kappa(a) - kappa(b)
            n = self.section(self.K0 - out[a] - ket[b][0])
            m = self.section(self.K0 - out[b] - ket[a][0])
            assert (n == m).all()
            p2 = int(n @ self.al.g @ n)                      # z -> 1/z gives (-1)^(h - hbar), h - hbar = P^2/2 - 1
            assert p2 % 2 == 0
            return (self.al.c(n, ket[a][0]) + ket[a][1] - self.al.c(n, ket[b][0]) - ket[b][1]
                    + Fr((p2 // 2 - 1) % 2, 2)) % 1

        for a in self.T[1:]:
            self.kappa[a] = diff(a, ref)
        for a, b in itertools.combinations(self.T, 2):
            bad += (self.kappa[a] - self.kappa[b] - diff(a, b)) % 1 != 0
        assert not bad, ("twist two-point phases inconsistent", bad)

    # ------------------------------------------------------------ untwisted vertices
    def moved(self, i):
        return bool(self.al.fields[i][3].any())

    def _terms(self, i, pic, sp, images):
        """[(coefficients, vector, complex weight)] of an N-even field: picture -1, -1/2 (spin) or 0."""
        al, v = self.al, self.al.vec(i)
        k = al.coef(v)
        lst = [(k, v, Fr(0), 1.0)]
        if images and self.moved(i):
            r = 0.5**0.5
            lst = [(k, v, Fr(0), r), (al.coef(v @ al.N), v @ al.N, al.eta(k), r)]
        out = []
        for k, v, ph, w in lst:
            if pic == -1:
                out.append((k, v, w * e1(ph)))
            elif pic == -0.5:
                q, kq = self.Q[sp]
                out.append((k + kq, v + q, w * e1(ph + Fr(al.eps(kq, k), 2))))
            else:
                for vv, kk, t in self.pco:
                    x = al.ip(vv, v, al.metr)
                    assert abs(x - round(x)) < 1e-6 and x > -0.5
                    if round(x) == 0:
                        out.append((k + kk, v + vv, w * e1(ph + t + Fr(al.eps(kk, k), 2)) / mp.sqrt(3)))
        return out

    # ------------------------------------------------------------ integrals with a direction to k = 0
    def _i0(self, x, s, t):
        (a, ab, b, bb) = x
        return sphere(mp.mpf(a.numerator) / a.denominator + s, mp.mpf(b.numerator) / b.denominator + t,
                      mp.mpf(ab.numerator) / ab.denominator + s, mp.mpf(bb.numerator) / bb.denominator + t)

    def _i2(self, x, s, t):
        v = [mp.mpf(y.numerator) / y.denominator for y in x]
        a, ab, b, bb, c, cb = v
        return cover(a + 2 * s, b + t, c + t, ab + 2 * s, bb + t, cb + t)

    def pair(self, v, w, *less):
        a, b = self.al.ip(v, w, self.al.metl), self.al.ip(v, w, self.al.metr)
        if less:
            a, b = a - self.al.ip(*less, self.al.metl), b - self.al.ip(*less, self.al.metr)
        assert abs(a - b - round(a - b)) < 1e-6
        return rat(a), rat(b)

    # ------------------------------------------------------------ amplitudes
    def cubic(self, ids):
        """d^3 W / g_st with the phases of the algebra."""
        al = self.al
        tw = [i for i in ids if al.tw[i]]
        ev = [i for i in ids if not al.tw[i]]
        if len(tw) == 2:
            (a, b), (x,) = tw, ev
            ket, ph = self.tket(b, -1)
            n, v, w = self.terms(x, -1, 0, False)[0]
            assert np.abs(ket + al.e(v) + self.tket(a, 1)[0] - self.K0).max() < 1e-6
            o = v - al.e(v)
            f = mp.sqrt(2) if self.moved(x) else mp.mpf(1)
            o2 = al.ip(o, o, al.metl) + al.ip(o, o, al.metr)
            return f * w * mp.mpf(2) ** (-mp.mpf(rat(o2).numerator) / rat(o2).denominator) * e1(
                self.kappa[a] + ph + al.c(n, ket))
        assert not tw
        tot = mp.mpc(0)
        for u, v, w in itertools.product(self.terms(ids[0], -0.5, 1, True), self.terms(ids[1], -0.5, -1, True),
                                         self.terms(ids[2], -1, 0, True)):
            if np.abs(u[1] + v[1] + w[1] - self.K0).max() < 1e-6:
                tot += u[2] * v[2] * w[2] * (-1) ** (al.eps(u[0], v[0]) + al.eps(u[0] + v[0], w[0]))
        return tot

    def quartic(self, ids, s, t):
        """(I, number of contributing pieces) for the order of `ids`:
        no twist fields: (oo, 1, x, 0) with pictures (-1/2, -1/2, 0, -1);
        two: the twist fields at oo and 0 in -1/2, the others at 1 (picture -1) and x (picture 0)."""
        al = self.al
        tw = [i for i in ids if al.tw[i]]
        ev = [i for i in ids if not al.tw[i]]
        tot, num = mp.mpc(0), 0
        if len(tw) == 2:
            (a, b), (x, y) = tw, ev
            ket, ph = self.tket(b, -1)
            end = self.K0 - self.tket(a, 1)[0]
            f = (mp.sqrt(2) if self.moved(x) else 1) * (1 / mp.sqrt(2) if self.moved(y) else mp.mpf(1) / 2)
            for (n1, v1, w1), (n2, v2, w2) in itertools.product(self.terms(x, -1, 0, False),
                                                                self.terms(y, 0, 0, False)):
                g1, g2 = al.e(v1), al.e(v2)
                if np.abs(ket + g1 + g2 - end).max() > 1e-6:
                    continue
                o1, o2 = v1 - g1, v2 - g2
                m = sum(al.ip(o, o, mt) for o in (o1, o2) for mt in (al.metl, al.metr))
                x_ = (*(y + 1 for y in self.pair(2 * g2, ket, o2, o2)), *self.pair(v1, v2), *self.pair(v1, v2 @ al.N))
                c = e1(self.kappa[a] + ph + al.c(n1 + n2, ket) + Fr(al.eps(n1, n2), 2))
                tot += f * w1 * w2 * c * mp.mpf(2) ** (-mp.mpf(rat(m).numerator) / rat(m).denominator) * 4 * self.i2(x_, s, t)
                num += 1
            return tot, num
        assert not tw
        for u in itertools.product(self.terms(ids[0], -0.5, 1, True), self.terms(ids[1], -0.5, -1, True),
                                   self.terms(ids[2], 0, 0, True), self.terms(ids[3], -1, 0, True)):
            if np.abs(sum(z[1] for z in u) - self.K0).max() > 1e-6:
                continue
            n = [z[0] for z in u]
            ph = al.eps(n[0], n[1]) + al.eps(n[0] + n[1], n[2]) + al.eps(n[0] + n[1] + n[2], n[3])
            a, b = self.pair(u[2][1], u[3][1]), self.pair(u[1][1], u[2][1])
            tot += u[0][2] * u[1][2] * u[2][2] * u[3][2] * (-1) ** ph * self.i0((*a, *b), s, t)
            num += 1
        return tot, num


# ---------------------------------------------------------------- four twist fields
def nome(x):
    """q = exp(i pi tau) and theta3(q) of the double cover branched at 0, x, 1, oo (numpy, |x| <~ 1)."""
    def agm(a, b):
        for _ in range(12):
            c = np.sqrt(a * b)
            c = np.where(np.abs((a + b) / 2 - c) <= np.abs((a + b) / 2 + c), c, -c)
            a, b = (a + b) / 2, c
        return a
    k = np.pi / 2 / agm(np.ones_like(x), np.sqrt(1 - x))
    kp = np.pi / 2 / agm(np.ones_like(x), np.sqrt(x))
    return np.exp(-np.pi * kp / k), np.sqrt(2 * k / np.pi)


class FourTwist:
    """Four twist fields A, B (picture -1/2, spins +, -), C (picture 0), D (picture -1)."""

    def __init__(self, amp, ids, cut=9.0):
        self.amp, al = amp, amp.al
        self.al, self.cut = al, cut
        a, b, c, d = ids
        assert all(al.tw[i] for i in ids)
        kets = {}
        kets["a"], kets["b"], kets["d"] = amp.tket(a, 1), amp.tket(b, -1), (al.vec(d), Fr(0))
        need = amp.K0 - kets["a"][0] - kets["b"][0] - kets["d"][0] - al.vec(c)
        self.ok = False
        for v, k, t in amp.pco:
            g = al.e(v)
            if np.abs(g - need).max() > 1e-6:
                continue
            o = v - g
            o2 = al.ip(o, o, al.metr)
            x = al.ip(g, al.vec(c), al.metr) - o2 / 2
            assert min(abs(x), abs(x + 0.5)) < 1e-6
            self.exc = o if x < -0.25 else None               # exponent -1/2: excited twist field
            self.ok = True
            self.weight = (2 if o2 > 1e-6 else 1) * 2**-o2 / 3**0.5
            kets["c"] = al.vec(c) + g, (t + al.c(k, al.vec(c))) % 1
            break
        self.kets = kets

    def channel(self, order):
        """Blocks with order = (A, B, C, D) at (oo, 1, x, 0): exponents and lattice sum of the C D channel."""
        al, (a, b, c, d) = self.al, (self.kets[i] for i in order)
        K0 = self.amp.K0
        out = K0 - a[0]                                      # state after everything
        base = self.amp.section(c[0] + d[0])
        assert self.al.eps(base, base) in (0, 1)
        rows = self.kernel(base)
        p = rows @ al.b
        o = (p - p @ al.N) / 2
        m = al.coef(K0) - rows                                 # the conjugate operators
        f = self.phases(rows, b[0]) + self.phases(m, d[0]) + ((m @ al.M % 2) * rows).sum(1) % 2 / 2
        f = f + float(sum(self.kets[i][1] for i in "abcd"))
        ph = np.exp(2j * np.pi * f)
        if self.exc is not None:
            ph = ph * (o @ al.metr @ self.exc) / S**2
        l2, r2 = ((np.einsum("ni,ij,nj->n", o, mt, o) / 2 / S**2) for mt in (al.metl, al.metr))
        key = np.round(np.stack([l2, r2], 1) * 72).astype(np.int64)
        u, inv = np.unique(key, axis=0, return_inverse=True)
        tot = np.bincount(inv.ravel(), ph.real) + 1j * np.bincount(inv.ravel(), ph.imag)
        lev = {(x / 72, y / 72): f for (x, y), f in zip(u.tolist(), tot, strict=True) if abs(f) > 1e-7}
        assert np.abs(b[0] + al.e(rows[0] @ al.b) - out).max() < 1e-6
        ex = [al.ip(c[0], d[0], al.metl), al.ip(c[0], d[0], al.metr),
              al.ip(b[0], c[0], al.metl), al.ip(b[0], c[0], al.metr)]
        return ex, lev, len(rows)

    def phases(self, n, b):
        """Vectorised Algebra.c for rows n on the same |b>."""
        al = self.al
        s, ns = al.sect(b), al.ns
        t = n + s
        sec, ker = t.copy(), t[:, ns:]
        sec[:, ns:] = 0
        mk = al.M[ns:, ns:]
        kq = ((ker @ mk % 2) * ker).sum(1)                      # M is strictly lower triangular
        x = (n @ al.M % 2 * s).sum(1) + ((sec @ al.M % 2) * (t - sec)).sum(1) + kq
        return x % 2 / 2 + ker @ np.array([float(z) for z in al.chi])

    def kernel(self, base):
        """Lattice vectors with the N-even part of base and positive odd norm (left + right) <= cut."""
        from a2cubed_check_left import closest

        al = self.al
        kb = al.b[al.ns:]
        pos = al.metl + al.metr
        g = kb @ pos @ kb.T / S**2
        p = base @ al.b
        o = p - al.e(p)
        off = np.linalg.solve(g, kb @ pos @ o / S**2)
        x = np.round(closest(g, off, self.cut) - off).astype(np.int64)
        n = np.tile(base, (len(x), 1))
        n[:, al.ns:] += x
        return n

    def value(self, blocks, x):
        """Correlator without modulus signs lost: function of x (numpy), one overall phase."""
        (cd, cdb, bc, bcb), lev, _ = blocks
        q, t3 = nome(x)
        lq = np.log(q)
        th = sum(f * np.exp(a * lq + b * np.conj(lq)) for (a, b), f in lev.items())
        y, z = np.log(x), np.log(1 - x)
        nl, nr = self.al.nodd                                   # reversed directions, left and right
        a, ab, b, bb = cd - nl / 8, cdb - nr / 8, bc - nl / 8, bcb - nr / 8
        if self.exc is not None:                                # d(exponent) / d sqrt(y - x) of the root at y -> x
            th = th * 2 / np.conj(t3**2 * np.exp((y + z) / 2))
        return th * np.exp(a * y + ab * np.conj(y) + b * z + bb * np.conj(z)) / t3**nl / np.conj(t3)**nr

    def integral(self, nr=60, nt=96):
        """(int d^2x F, worst mismatch of the three channels on their borders)."""
        ch = [self.channel(o) for o in ("abcd", "adcb", "dbca")]
        if not ch[0][1]:
            assert not ch[1][1] and not ch[2][1]
            return 0.0, 0.0
        z = np.array([0.5 + 0.2j, 0.5 - 0.6j, 0.5 + 0.7j])
        w = np.exp(1j * np.array([1.2, -1.5, 2.4]))
        f = [self.value(ch[0], z) / self.value(ch[1], 1 - z), self.value(ch[0], w) / self.value(ch[2], 1 / w)]
        err = max(np.abs(np.abs(r) - 1).max() + np.abs(r / r[0] - 1).max() for r in f)
        sg = [1, f[0].mean(), f[1].mean()]
        t, wt = np.polynomial.legendre.leggauss(nr)
        th, wth = np.polynomial.legendre.leggauss(nt)
        tot, self.poles = 0, []
        for c, s in zip(ch, sg, strict=True):
            # r = R(theta) u^12: the leading powers are multiples of 1/6; angular average first
            for lo, hi in ((-np.pi, -np.pi / 3), (-np.pi / 3, 0), (0, np.pi / 3), (np.pi / 3, np.pi)):
                a = (hi + lo) / 2 + (hi - lo) / 2 * th
                R = np.where(np.abs(a) < np.pi / 3 + 1e-9, 0.5 / np.cos(a), 1.0)
                u = (t + 1) / 2
                for ai, Ri, wi in zip(a, R, wth * (hi - lo) / 2, strict=True):
                    r = Ri * u**12
                    v = self.value(c, r * np.exp(1j * ai))
                    tot += s * wi * (wt / 2 * v * r * Ri * 12 * u**11).sum()
        return tot, err

"""Zero-momentum quartic |A|^2 |B|^2 of scalars A of theta^-1 (or theta^3) and B of theta^3 h.

A is chiral under the supercharge kept by <theta>, B under the one kept by <theta h>. The sphere
amplitude <A(oo) Abar(1) B(x) Bbar(0)>, vertices of A in the picture -1 and of B in the picture 0,
is written with chiral blocks of twist fields (cycle around 0, x for the s channel, around x, 1 for
the t channel) and integrated over x. Units: V = g^2 lambda |A|^2 |B|^2, g the coupling of a
level-2 group (roots with q^2 = 1), where the D-term is g^2/2 (sum q |phi|^2)^2.

One complex plane where A has the twist alpha and B the twist 1/2:
  quantum block  [x(1-x)]^(-1/4) (F_a F_b)^(-1/2),  F_a = 2F1(1/2, alpha; 1; x), b: 1 - alpha,
  momentum p     w^(p^2/2),  d ln w/dx = 1/(x (1-x) F_a F_b),
  excited pair   (1-x)^(-alpha)/x [1 - alpha x + (1-alpha) x (1-R) - p^2/(F_a F_b)],
                 R = 2F1(3/2, alpha; 2; x)/F_a.
alpha = 1/2 gives the known theta functions. For B in the same supersymmetric sector as A the
right-moving factor is minus the derivative of x^(-1/2) (1-x)^s (blocks), s = 2/3 (theta) or 1/2
(theta^3), and the integral is the D-term, lambda = q_A.q_B: `known_answers`.
In the t channel the exchanged states are the scalars of theta^4 h with charge q_B - q_A: all
their coefficients are |C|^2 > 0 and only the momenta (left^2, right^2) are needed.
Checks: `known_answers` (derivative, D-term), s = t for each pair, single-valuedness, and the pole
at x = 1 has the residue lambda_3^2 of the cubic couplings of e6_model_e_cubic.
"""

import itertools
from fractions import Fraction

import numpy as np
from scipy.optimize import brentq
from scipy.special import gamma
from scipy.special import hyp2f1 as _hyp2f1


def hyp2f1(a, b, c, x):
    """scipy's 2F1(1/2, 1/2; 1; x) is wrong by 5 % near x = exp(+-i pi/3): 1/agm(1, sqrt(1-x))."""
    if (a, b, c) != (.5, .5, 1):
        return _hyp2f1(a, b, c, x)
    u, v = np.ones_like(x), np.sqrt(1 - x)
    for _ in range(9):
        u, v = (u + v) / 2, u * np.sqrt(v / u)
    return 1 / u


def lnw(x, al):
    """ln of the s-channel nome, normalised to x/16 for al = 1/2 and x/(48 sqrt 3) for 1/6."""
    out = 0
    for a in (al, 1 - al):
        c = gamma(.5) * gamma(a) / gamma(.5 + a)
        out = out - c * hyp2f1(.5, a, .5 + a, 1 - x) / hyp2f1(.5, a, 1, x) / 2
    return out


def spectator(x, al, rr):
    """Right-moving factor / (sum over momenta) of the terms with k.psi, up to k_B.k_Bbar: no
    excited pair. rr = r_A.r_B. Their pole 1/k^2 at x = 0 leaves a finite term."""
    return x**-1.5 * (x * (1 - x))**-.5 * (cyc_s(x, al)[0] * cyc_s(x, .5)[0])**-.5 * (1 - x)**(
        .5 - rr)


def cyc_s(x, al):
    fa, fb = hyp2f1(.5, al, 1, x), hyp2f1(.5, 1 - al, 1, x)
    mean = x / 2 * hyp2f1(1.5, al, 2, x) / fa
    return fa * fb, 1 - al * x - 2 * (1 - al) * (mean - x / 2)


def cyc_t(x, al):
    """(J J', bracket without momentum): cycle around x and 1. Used with alpha = 1/2."""
    y = 1 - x
    fa = hyp2f1(.5, 1 - al, 1.5 - al, y)
    fb = hyp2f1(.5, al, .5 + al, y)
    mean = hyp2f1(-.5, 1 - al, 1.5 - al, y) / fa
    return fa * fb, 1 - al * x - 2 * (1 - al) * (mean - x / 2)


def a2_shells(top=16, eta=1):
    """{(glue, p^2): sum of c_A(p) c_B(p)^*} over the purely right-moving momenta p of plane 1.

    They are A2, glued to N by A2*/A2 = Z3. There B is a doublet of Pauli matrices (sigma = -1 on
    A2) and A a phase: for p = m r_0 + n r_2 the product is i^(mn) sigma_a^m sigma_b^n, on the
    eigenvector of theta with mean value eta/sqrt 3; for the glue classes the value at 3 p.
    The map x -> x/(x-1), w -> -w (Abar in the place of A) changes eta. Without this change the
    amplitude is not single-valued on x > 1. Which of the two channels has eta = 1: `Mixed`."""
    out = {}
    for m, n in itertools.product(range(-30, 31), repeat=2):
        p2 = Fraction(2 * (m * m + n * n - m * n), 9)
        if (m + n) % 3 == 0 and p2 <= top:
            glue = m % 3 != 0
            a, b = (m, n) if glue else (m // 3, n // 3)
            c = 1 if a * b % 4 in (0, 1) else -1
            if a % 2 or b % 2:
                c = eta * c / 3**.5
            k = int(glue), float(p2)
            out[k] = out.get(k, 0) + c
    return {k: c for k, c in out.items() if abs(c) > 1e-12}


SHELLS = {eta: [np.array(sorted((p, c) for (g, p), c in a2_shells(40, eta).items() if g == k)).T
                for k in (0, 1)] for eta in (1, -1)}


def a2_theta(x, al, eta=1):
    """[(sum, sum with p^2)] of c_A(p) c_B(p)^* w^(p^2/2) over the momenta p of plane 1, for the two
    kinds of exchanged momenta of the t channel: left^2 - right^2 - 2 a = `Mixed.first`/3 mod 2
    and the other one.

    For eta = 1 the first kind must be (1-x)^(2/3) (integer powers) and the second one integer
    powers at x = 1, or the amplitude is not single-valued: `tests`."""
    lw, z = lnw(np.asarray(x, complex), al), []
    for p, c in SHELLS[eta]:
        e = np.exp(np.multiply.outer(lw, p) / 2) * c
        z.append(np.array([e.sum(-1), e @ p]))
    return z[0] + z[1], z[0] - z[1] / 2


def right(x, al, e1, e3, cyc):
    """Right-moving factor / (sum over momenta): (plane-1 term, plane-1 term with p_1^2, plane-3
    term, plane-3 term with p_3^2). Plane 1 always in s blocks, plane 3 in those of `cyc`."""
    f1, b1 = cyc_s(x, al)
    f3, b3 = cyc(x, .5)
    pre = x**-1.5 * (x * (1 - x))**-.5 * (f1 * f3)**-.5 / 2
    p1, p3 = pre * (1 - x)**(e1 - al), pre * (1 - x)**(e3 - .5)
    return p1 * b1, -p1 / f1, p3 * b3, (-1 if cyc is cyc_s else 1) * p3 / f3


class Mixed:
    """G(x) from the t channel. hs = array of (left^2, right^2) of all the exchanged momenta
    (plane 3 and the 8 left directions); ns = array of (left^2, right^2, glue class 0 or 1, phase)
    of the momenta of N in the s channel; a = q_A.q_B; al, e1, e3 as fixed by the H-momenta."""

    rb = .5, -.5               # planes 1 and 3 of B
    kinds = 3, 5, 1            # 3 (left^2 - right^2 - 2 a) mod 6 of the first kind of momenta:
    #                            eta = sig, (eta, sig) = (-1, 1) and (1, -1)

    def __init__(self, a, hs, sig, al=1 / 6, ns=((0, 0, 0, 1),), eta=None):
        self.a, self.sig, self.eta = a, sig, sig if eta is None else eta
        self.first = self.kinds[0 if self.eta == sig else 1 if sig > 0 else 2]
        r = np.array([al, .5])                                    # planes 1 and 3 of A
        b = sig * np.array(self.rb)
        self.al = al if sig > 0 else 1 - al
        self.e1, self.e3 = -r @ (b * [-1, 1]), -r @ (b * [1, -1])
        v, n = np.unique(np.round(hs, 7), axis=0, return_counts=True)
        self.hs, self.n = v, n
        d = np.round(v[:, 0] - v[:, 1], 5)
        self.groups = [(z, v[d == z, 1], n[d == z]) for z in np.unique(d)]
        ns = np.asarray(ns, float)
        v, inv = np.unique(np.round(ns[:, :3], 7), axis=0, return_inverse=True)
        self.ns, self.c = v, np.bincount(inv.ravel(), ns[:, 3])

    def left(self, x, cyc):
        """Charges and 8 left bosons, no momentum."""
        return x**-1 * (1 - x)**-self.a * (x * (1 - x))**-1 * cyc(x, .5)[0]**-2

    def s(self, x):
        """s channel: the momenta ns of N and those of the lattice A2 of plane 1."""
        x = np.asarray(x, complex)
        lw = -np.pi * hyp2f1(.5, .5, 1, 1 - x) / hyp2f1(.5, .5, 1, x)      # -> x/16
        r, th = right(x, self.al, self.e1, self.e3, cyc_s), a2_theta(x, self.al, self.eta)
        th = (th[0] + 2 * th[1]) / 3, (th[0] - th[1]) / 3                  # each glue class
        l2, r2, g = self.ns.T
        e = np.exp(np.multiply.outer(lw, l2 / 2) + np.multiply.outer(np.conj(lw), r2 / 2)) * self.c
        out = 0
        for k, (t0, t1) in enumerate(th):
            on = g == k
            out = out + e[..., on].sum(-1) * np.conj((r[0] + r[2]) * t0 + r[1] * t1)
            out = out + (e[..., on] @ r2[on]) * np.conj(r[3] * t0)
        return self.left(x, cyc_s) * out

    def disc(self, eps, top=8., m=64, rad=.3):
        """Integral of the s channel over |x| < eps, continued analytically: every term
        c x^(u-2) conj(x)^(v-2) with u = v gives 2 pi c eps^(2u-2)/(2u-2). Without the terms of
        short momenta of N the cut-off dependence is a power eps^(p^2-2). Second result: the
        coefficient of 1/|x|^2, which must vanish (a derivative has no 1/x term). Third: the
        same coefficient of the terms with k.psi (`spectator`), where it is a finite amplitude."""
        x = rad * np.exp(2j * np.pi * (np.arange(m) + .5) / m)
        lg = np.log(x)
        l3 = -np.pi * hyp2f1(.5, .5, 1, 1 - x) / hyp2f1(.5, .5, 1, x) - lg
        l1 = lnw(x, self.al) - lg
        r, le = right(x, self.al, self.e1, self.e3, cyc_s), self.left(x, cyc_s)
        n = np.arange(m // 2)
        def taylor(f):
            return (np.exp(-1j * np.outer(n, np.angle(x))) @ (f * x**2) / m).real / rad**n
        shells, out, log, fin = a2_shells(eta=self.eta), 0., 0., 0.
        k_psi = spectator(x, self.al, self.al * self.rb[0] + self.rb[1] / 2)
        for (l2, r2, g), c in zip(self.ns, self.c, strict=True):
            for (gl, p2), cp in shells.items():
                if gl != int(g) or (l2 + r2 + p2) / 2 >= top:
                    continue
                k = (r2 + p2 - l2) / 2                                # n_left - n_right
                assert abs(k - round(k)) < 1e-4
                k = round(k)
                a = taylor(le * np.exp(l3 * l2 / 2))
                b = taylor((r[0] + r[2] + r[3] * r2 + r[1] * p2)
                           * np.exp(l3 * r2 / 2 + l1 * p2 / 2))
                i = n[max(k, 0):len(n) + min(k, 0)]
                co = c * cp / (1 + gl) * a[i] * b[i - k]
                e = l2 + 2 * i - 2
                pole = abs(e) < 1e-6
                log += co[pole].sum()
                if pole.any():
                    b = taylor(k_psi * np.exp(l3 * r2 / 2 + l1 * p2 / 2))
                    fin += (c * cp / (1 + gl) * a[i] * b[i - k])[pole].sum()
                out += 2 * np.pi * (co[~pole] * eps**e[~pole] / e[~pole]).sum()
        return out, log, fin

    def t(self, x):
        x = np.asarray(x, complex)
        lw = -np.pi * hyp2f1(.5, .5, 1, x) / hyp2f1(.5, .5, 1, 1 - x)      # -> (1-x)/16
        r, th = right(x, self.al, self.e1, self.e3, cyc_t), a2_theta(x, self.al, self.eta)
        s = np.zeros((2, 2, *x.shape), complex)
        for d, r2, n in self.groups:                                        # d = left^2 - right^2
            k = (round((d - 2 * self.a) * 3) - self.first) % 6 // 2         # 0 or 1
            e, z = np.exp(np.multiply.outer(lw.real, r2)) * n, np.exp(lw * d / 2)
            s[k] += [z * e.sum(-1), z * (e @ r2)]
        out = 0
        for (s0, s1), (t0, t1) in zip(s, th, strict=True):
            out = out + np.conj((r[0] + r[2]) * t0 + r[1] * t1) * s0 + np.conj(r[3] * t0) * s1
        return self.left(x, cyc_t) * out

    def poles(self, top=1.5):
        """[(e, c)]: near x = 1 the amplitude is the sum of c |1-x|^(e-2). e = alpha' m^2/2 =
        right^2 - 1/3 of the exchanged scalars (left^2 - right^2 = 2 a - 1/3), up to three below
        top; c = sum of lambda_3^2, the cubic couplings as in e6_model_e_cubic, fitted."""
        e = self.hs[abs(self.hs[:, 0] - self.hs[:, 1] - 2 * self.a + 1 / 3) < 1e-4, 1] - 1 / 3
        e = np.sort(e[(e > 1e-4) & (e < top)])
        if not len(e):
            return []
        e = e[np.r_[True, np.diff(e) > 1e-4]][:3]
        ph = np.exp(1j * np.pi * (np.arange(32) + .5) / 32)
        rho = np.array([1e-6, 1e-5, 1e-4, 1e-3])
        g = np.array([self.t(1 - r * ph).real.mean() / 3**.5 for r in rho])
        c = np.linalg.lstsq(rho[:, None]**(e - e[0]), g * rho**(2 - e[0]), rcond=None)[0]
        return [(float(x), float(y)) for x, y in zip(e, c, strict=True)]


def gauss(n, a, b):
    x, w = np.polynomial.legendre.leggauss(n)
    return (a + b) / 2 + (b - a) / 2 * x, (b - a) / 2 * w


def half(m, eps, mapped, n=24):
    """Integral of the amplitude (s for |x| < 0.3, t/sqrt 3 beyond) over |1-x| < 1 without
    |x| < eps (or |x/(x-1)| < eps if mapped).

    1/sqrt 3 normalises the identity of the s channel. The light scalars give
    lambda_3^2 |1-x|^(alpha' m^2/2 - 2) near x = 1, in both cases."""
    tot = 0.
    def low(ph):                                              # |x| = eps or eps |x - 1|
        c = np.cos(ph)
        return ((-eps**2 * c + eps * np.sqrt(1 - eps**2 * np.sin(ph)**2)) / (1 - eps**2)
                if mapped else eps)
    # |x| < 1/2: polar coordinates around 0, upper half plane, up to the circle |1-x| = 1
    cuts = [0, 1., np.arccos(.25), np.arccos(.15),
            brentq(lambda p: 2 * np.cos(p) - low(p), 1.3, 1.7)]
    for lo, hi in itertools.pairwise(cuts):
        for ph, wp in zip(*gauss(n, lo, hi), strict=True):
            for u, v, f in ((low(ph), .3, m.s), (.3, .5, lambda x: m.t(x) / 3**.5)):
                v = min(v, 2 * np.cos(ph))
                if v > u:
                    r, w = gauss(n // 2, np.log(u), np.log(v))
                    r = np.exp(r)
                    tot += wp * (w * r**2 * f(r * np.exp(1j * ph)).real).sum()
    # the rest: polar coordinates around 1, x = 1 - rho exp(-i ph)
    def ring(a, b):
        out = 0.
        for lr, w in zip(*gauss(n, np.log(a), np.log(b)), strict=True):
            rho = np.exp(lr)
            lo = 0. if rho < .5 else np.arccos((rho**2 + 1 - .25) / (2 * rho))
            ph, wp = gauss(n, lo, np.pi)
            out += w * rho**2 * (wp * m.t(1 - rho * np.exp(-1j * ph)).real).sum() / 3**.5
        return out
    tot += ring(.5, 1.) + ring(.05, .5) + ring(1e-4, .05)
    inner = sum(2 * np.pi * c * 1e-4**e / e for e, c in m.poles())           # |1-x| < 1e-4
    return 2 * tot + inner


def quartic(minus, plus, eps=.2, n=24):
    """lambda of g^2 |A|^2 |B|^2; minus, plus: `Mixed` of the exchanged charges q_B - q_A (sig = 1)
    and -(q_B + q_A) (sig = -1); a = q_A.q_B with B of H-momentum (1/2, 0, -1/2)."""
    out, log, fin = minus.disc(eps)
    assert abs(log) < 1e-4
    out += half(minus, eps, False, n) + half(plus, eps, True, n)
    return -2 * (out / np.pi - fin)


def known_answers():
    """Largest violations of: alpha = 1/2 blocks against theta functions; right-moving factor of
    the supersymmetric amplitude = -d/dx (alpha = 1/6, s = 2/3 and alpha = 1/2, s = 1/2); class of
    a2_theta that must vanish at x = 1 as (1-x)^(2/3)."""
    x, h = np.array([.1, .3, .6, .8]), 1e-5
    q = np.exp(2 * lnw(x, .5))
    n = np.arange(1, 200)[:, None]
    t4 = (1 + 2 * (q**(n * n / 2)).sum(0)) ** 4
    e2 = 1 - 24 * (n * q**n / (1 - q**n)).sum(0)
    out = [abs(cyc_s(x, .5)[1] - (2 - x) / 3 - e2 / 3 / t4).max()]
    for al, s in ((1 / 6, 2 / 3), (.5, .5)):
        for p1, p3 in ((0, 0), (1.3, .4)):
            def bosons(z, al=al, p1=p1, p3=p3):
                f = cyc_s(z, al)[0] * cyc_s(z, .5)[0]
                return (z * (1 - z) * f)**-.5 * np.exp(lnw(z, al) * p1 / 2 + lnw(z, .5) * p3 / 2)

            def total(z, s=s, f=bosons):
                return z**-.5 * (1 - z)**s * f(z)
            e1 = al / 2 - 1 / 4                                # B = (1/2, 0, 1/2)
            r = right(x, al, e1, -e1, cyc_s)
            r = (r[0] + r[1] * p1 + r[2] + r[3] * p3) * np.exp(
                lnw(x, al) * p1 / 2 + lnw(x, .5) * p3 / 2)
            out.append(abs((total(x - h) - total(x + h)) / (2 * h) / r - 1).max())
    y = np.array([1e-4, 1e-6])
    a = abs(a2_theta(1 - y, 1 / 6)[0][0])
    return out, float(np.log(a[0] / a[1]) / np.log(100))

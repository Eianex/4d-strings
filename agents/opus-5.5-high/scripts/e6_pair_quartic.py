"""Zero-momentum quartic A Abar B B' + c.c. of a D-flat pair B, B' with charges q, -q.

B and the conjugate of B' have the same charge and the same left-moving state, but opposite
H-momentum and the orthogonal vector of the doublet of plane 1. The amplitude is that of
e6_mixed_quartic with B' in the place of Bbar. The picture-0 vertices excite B in plane 1 and B' in
plane 3, or the opposite; both contractions vanish and only the classical part, linear in p_1 and
in p_3, is left. The two orders have opposite sign (psi_1 and psi_3 anticommute):

  right factor = pre [(1-x)^(e1 - al) - (1-x)^(e3 - 1/2)] / (F_a F_3) P_1 P_3 ,

pre, e1, e3, al as in e6_mixed_quartic, F_a = 2F1(1/2, al; 1; x), F_3 = 2F1(1/2, 1/2; 1; x) and
P = p_x + i p_y. If B is chiral under the supercharge of A, e1 - al = e3 - 1/2 and it is zero, as
it must be. The phase of the term is absorbed in B; only |mu| matters:

  V = g^2 [lambda |A|^2 |B|^2 + lambda' |A|^2 |B'|^2 + mu |A|^2 B B' + c.c.],
  m_A^2 = g^2 b^2 (lambda + lambda' - 2 |mu|)   with |B| = |B'| = b and the best phase.

Checks (`check`): s = t in both channels, the same constant phase for the two channels, and
factorisation: residue(mu)^2 = residue(lambda) residue(lambda') for each lightest exchanged state.
"""

import itertools

import e6_mixed_quartic as mq
import numpy as np

OM = np.exp(2j * np.pi / 3)


def shells(hand, top=40):
    """(p^2, coefficient) of the momenta p of one glue class of plane 1: P_1 times the matrix
    element between the two vectors of the doublet."""
    out = {}
    for m, n in itertools.product(range(-24, 25), repeat=2):
        p2 = 2 * (m * m + n * n - m * n) / 9
        if (m + n) % 3 or m % 3 != 1 or p2 > top or not (m % 2 or n % 2):
            continue
        s = 1 if m * n % 4 in (0, 1) else -1
        t = {(1, 0): 0, (0, 1): 1, (1, 1): 2}[m % 2, n % 2]
        k = round(p2, 9)
        out[k] = out.get(k, 0) + s * (2 / 3)**.5 * OM**(hand * t) * 2**.5 / 3 * (m + n * OM)
    return {k: c for k, c in out.items() if abs(c) > 1e-9}


HAND = next(h for h in (1, -1) if shells(h))
P, C = (np.array(z) for z in zip(*sorted(shells(HAND).items()), strict=True))
assert not shells(-HAND)                       # the other orientation vanishes by theta


class Pair:
    """One channel. m: `Mixed` of (A, Bbar), for e1, e3, al and the left factor. h: exchanged
    momenta (left^2, right^2, complex P_3, sign) of the classes that contribute, sign = +-1 the
    two of them; n: (left^2, right^2, complex P_3 times phase) of N in one glue class."""

    def __init__(self, m, h, n):
        self.m, self.h, self.n = m, h, n

    def plane1(self, x):
        z = (np.exp(np.multiply.outer(mq.lnw(x, self.m.al), P) / 2) * C).sum(-1)
        return z

    def right(self, x, cyc):
        m = self.m
        f1, f3 = mq.cyc_s(x, m.al)[0], cyc(x, .5)[0]
        z = x if cyc is mq.cyc_s else 1 - x
        pre = x**-1.5 * (x * (1 - x))**-.5 * (f1 * f3)**-.5 / 2
        return (pre * ((1 - x)**(m.e1 - m.al) - (1 - x)**(m.e3 - .5))
                / (mq.hyp2f1(.5, m.al, 1, x) * mq.hyp2f1(.5, .5, 1, z)) * self.plane1(x))

    def s(self, x):
        x = np.asarray(x, complex)
        lw = -np.pi * mq.hyp2f1(.5, .5, 1, 1 - x) / mq.hyp2f1(.5, .5, 1, x)
        l2, r2, p = self.n
        l2, r2 = l2.real, r2.real
        e = np.exp(np.multiply.outer(lw, l2 / 2) + np.multiply.outer(np.conj(lw), r2 / 2)) @ p
        return 2 * self.m.left(x, mq.cyc_s) * np.conj(self.right(x, mq.cyc_s)) * e

    def t(self, x):
        """Same normalisation as `s` (the factor 1/sqrt 3 is included)."""
        x = np.asarray(x, complex)
        lw = -np.pi * mq.hyp2f1(.5, .5, 1, x) / mq.hyp2f1(.5, .5, 1, 1 - x)
        l2, r2, p = self.h
        l2, r2 = l2.real, r2.real
        e = np.exp(np.multiply.outer(lw, l2 / 2) + np.multiply.outer(np.conj(lw), r2 / 2)) @ p
        return self.m.left(x, mq.cyc_t) * np.conj(self.right(x, mq.cyc_t)) * e

    def pole(self):
        """(e, c) of the leading power c |1-x|^(e-2), after the angular average."""
        ph, rho = np.exp(2j * np.pi * (np.arange(32) + .5) / 32), np.array([1e-6, 1e-5])
        g = np.array([self.t(1 - r * ph).mean() for r in rho])
        e = np.log(abs(g[1] / g[0])) / np.log(10) + 2
        return float(e), complex(g[0] * 1e-6**(2 - e))

    def half(self, mapped, n=20):
        """Integral over |1-x| < 1 (whole angle); with mapped=False it contains x = 0, which is
        taken from this channel; the image under x -> x/(x-1) belongs to the other channel."""
        def both(f, x):
            return f(x) + f(np.conj(x))
        tot = 0.
        for lo, hi in itertools.pairwise([0, 1., np.arccos(.25), np.arccos(.15), np.pi / 2]):
            for ph, wp in zip(*mq.gauss(n, lo, hi), strict=True):
                for u, v, f in ((1e-3, .05, self.s), (.05, .3, self.s), (.3, .5, self.t)):
                    v = min(v, 2 * np.cos(ph))
                    if v > u:
                        r, w = mq.gauss(n // 2, np.log(u), np.log(v))
                        r = np.exp(r)
                        tot += wp * (w * r**2 * both(f, r * np.exp(1j * ph))).sum()
        for a, b in itertools.pairwise([1e-4, .05, .5, 1.]):
            for lr, w in zip(*mq.gauss(n, np.log(a), np.log(b)), strict=True):
                rho = np.exp(lr)
                lo = 0. if rho < .5 else np.arccos((rho**2 + 1 - .25) / (2 * rho))
                ph, wp = mq.gauss(n, lo, np.pi)
                tot += w * rho**2 * (wp * both(self.t, 1 - rho * np.exp(-1j * ph))).sum()
        e, c = self.pole()
        return tot + 2 * np.pi * c * 1e-4**e / e


def quartic(minus, plus, n=20):
    """(mu, crossing errors of the two channels, phase between them)."""
    x, y = np.array([.35 + .3j, .5 + .1j, .4 - .5j]), np.array([-.4 + .3j, -.7 + .1j, -.3 - .6j])
    one = minus.t(x) / minus.s(x)
    two = plus.t(y / (y - 1)) * abs(1 - y)**-4 / minus.s(y)
    c1, c2 = one.mean(), two.mean()
    mu = -2 * (minus.half(False, n) / c1 + plus.half(True, n) / c2) / np.pi
    return complex(mu), one, two


def expansions(ex, a, b, bp, bound=16., s_bound=10.):
    """The two `Pair` for the fields a, b, bp of a `Exchange` of e6_valley_p_quartic."""
    s, m = ex.states, ex.m
    qa, qb, qc = (np.round(6 * s.S[i]["q"]).astype(int) for i in (a, b, bp))
    assert not (qb + qc).any() and s.S[b]["k"] == s.S[bp]["k"]
    dot = float(s.S[a]["q"] @ s.gi @ s.S[b]["q"])
    half = round((2 * dot) % 1, 3) == .5
    w, u = np.linalg.eigh(ex.minus @ m.gr @ ex.minus.T)
    assert w[-2] > 1e-6 and abs(w[:-2]).max() < 1e-7
    frame = u[:, -2:] * w[-2:]**.5 @ np.array([1, 1j])
    nv, nn = ex.short(ex.proj, np.zeros(28), s_bound)
    glue = abs((nn[:, 0] - nn[:, 1] + .5) % 1 - .5) > 1e-4
    out = []
    for z, zero, eta in ((1, 3, 1), (-1, 3, -1)) if half else ((1, 5, -1), (-1, 1, 1)):
        q6 = qa - z * qb
        y, hs = ex.short(ex.ker, (ex.coset(q6) + ex.off) @ ex.minus, bound)
        kind = np.round((hs[:, 0] - hs[:, 1] - 2 * z * dot) * 3).astype(int) % 6
        h0 = y[np.flatnonzero(kind == zero)[0]]
        on = kind != zero
        ref = y[np.flatnonzero(on)[0]]
        cl = np.exp(1j * np.pi * (nv @ m.g @ (ref - h0)))        # glue class of n
        plus = glue & (abs(cl - OM) < 1e-4)
        assert abs(cl[glue]**3 - 1).max() < 1e-4 and 2 * plus.sum() == glue.sum()
        ph = np.exp(1j * np.pi * (nv[plus] @ m.g @ h0))
        assert abs(ph**2 - 1).max() < 1e-4
        n1 = nv[plus][0]
        j = np.exp(1j * np.pi * ((y[on] - h0) @ m.g @ n1))
        assert abs(j**3 - 1).max() < 1e-4 and abs(j - 1).min() > .1
        mixed = mq.Mixed(z * dot, hs, z, 1 / 6, ((0, 0, 0, 1),), eta)
        out.append(Pair(mixed, (*hs[on].T, y[on] @ frame * np.sign(j.imag)),
                        (*nn[plus].T, nv[plus] @ frame * ph.real)))
    return out

"""Model P: lambda of g^2 |A|^2 |B|^2 for A of theta^3 and B of theta^3 h (opposite ends).

As e6_mixed_quartic with alpha = 1/2 in plane 1. The momenta of plane 1 now meet two doublets, so
the coefficient is eta/3 on the momenta that are not in 2 A2 (eta = +-1: equal or opposite vectors
of the two doublets), and the exchanged states are winding scalars of h, untwisted, with momentum
in planes 1 and 3 and in the 8 left directions. The s and t channels agree for both
values of eta (the other sign of `minus` and `plus` needs -eta), so eta is not fixed here: quote
both. In the supersymmetric control 4 of 6 combinations are right to 3e-3 and 2 give one unit too
much; the rule of `doublet` selects one of those 2, so it is not a way to fix eta.
"""

import e6_mixed_quartic as mq
import numpy as np


def shells(top=16, eta=1):
    """{(glue, p^2): sum of coefficients} as e6_mixed_quartic.a2_shells."""
    out = {}
    for m in range(-30, 31):
        for n in range(-30, 31):
            p2 = 2 * (m * m + n * n - m * n) / 9
            if (m + n) % 3 == 0 and p2 <= top:
                glue = m % 3 != 0
                a, b = (m, n) if glue else (m // 3, n // 3)
                k = int(glue), round(p2, 9)
                out[k] = out.get(k, 0) + (eta / 3 if a % 2 or b % 2 else 1)
    return {k: c for k, c in out.items() if abs(c) > 1e-12}


SHELLS = {eta: [np.array(sorted((p, c) for (g, p), c in shells(40, eta).items() if g == k)).T
                for k in (0, 1)] for eta in (1, -1)}


class Same(mq.Mixed):
    """hs = (left^2, right_3^2, class of plane 1: 0 or 1) of the momenta exchanged. sig as in
    `Mixed`; eta of the two doublets. rb as in `Mixed` (or (1/2, 1/2): supersymmetric)."""

    def __init__(self, a, hs, sig, ns, eta, rb=(.5, -.5)):
        self.rb = rb
        super().__init__(a, hs[:, :2], sig, .5, ns, eta)
        self.w = hs
        self.norm = 1.
        x = np.array([.35 + .3j, .5 + .1j, .4 + .5j, .45 - .2j])
        r = self.t(x) / self.s(x)
        self.norm = r.mean() / 3**.5
        self.error = float(abs(r / r.mean() - 1).max())

    def _patched(self, f, *args):
        keep = mq.SHELLS, mq.a2_shells
        mq.SHELLS, mq.a2_shells = SHELLS, shells
        try:
            return f(*args)
        finally:
            mq.SHELLS, mq.a2_shells = keep

    def s(self, x):
        return self._patched(super().s, x)

    def disc(self, eps):
        return self._patched(super().disc, eps)

    def t(self, x):
        return self._patched(self._t, x)

    def _t(self, x):
        x = np.asarray(x, complex)
        lw = -np.pi * mq.hyp2f1(.5, .5, 1, x) / mq.hyp2f1(.5, .5, 1, 1 - x)
        r, th = mq.right(x, self.al, self.e1, self.e3, mq.cyc_t), mq.a2_theta(x, .5, self.eta)
        l2, r2, k = self.w.T
        z = np.exp(np.multiply.outer(lw, l2 / 2) + np.multiply.outer(np.conj(lw), r2 / 2))
        out = 0
        for c, (t0, t1) in enumerate(th):
            on = k == c
            out = out + np.conj((r[0] + r[2]) * t0 + r[1] * t1) * z[..., on].sum(-1)
            out = out + np.conj(r[3] * t0) * (z[..., on] @ r2[on])
        return self.left(x, mq.cyc_t) * out / self.norm

    def poles(self):
        """Leading power at x = 1: [(alpha' m^2/2, coefficient)]."""
        ph = np.exp(1j * np.pi * (np.arange(32) + .5) / 32)
        g = [self.t(1 - r * ph).real.mean() / 3**.5 for r in (1e-5, 1e-4)]
        if g[0] * g[1] <= 0:
            return []
        e = float(np.log(g[1] / g[0]) / np.log(10) + 2)
        return [(e, float(g[0] * 1e-5**(2 - e)))]


class Winding:
    """Momenta of h for the charges of A -+ B, from an `Exchange` of e6_valley_p_quartic."""

    def __init__(self, ex, twist=1):
        import e6_valley_p_quartic as vq
        self.ex, self.d, m, act = ex, twist * ex.m.delta, ex.m, np.round(ex.m.act).astype(int)
        one = np.eye(28, dtype=int)
        plane2 = (act @ act - one) @ (act @ act - act + one)
        q = np.round(6 * m.g @ m.ib.T).astype(int)
        self.h, self.u, r = vq.reduce(np.c_[q, plane2])
        self.r, free = r, self.u[r:]
        p = np.round(6 * free @ ex.minus).astype(int)
        h, _, k = vq.reduce(p)
        self.ker = h[:k] / 6

    def momenta(self, q6, bound):
        """(left^2, right_3^2, class of plane 1) and the vectors, or None."""
        ex, m = self.ex, self.ex.m
        t = np.r_[np.array(q6) - np.round(6 * self.d @ m.g @ m.ib.T).astype(int),
                  np.zeros(28, int)]
        v = np.zeros(28, int)
        for row, c in zip(self.h[:self.r], self.u, strict=False):
            j = np.flatnonzero(row)[0]
            if t[j] % row[j]:
                return None
            k = t[j] // row[j]
            t, v = t - k * row, v + k * c
        if t.any():
            return None
        y, hs = ex.short(self.ker, v @ ex.minus, bound)
        q2 = np.array(q6) @ ex.states.gi @ np.array(q6) / 36
        glue = abs((hs[:, 0] - hs[:, 1] + q2 + .25) % 1 - .25) > 1e-4       # y_1^2 not an integer
        return np.c_[hs, glue], y


def doublet(x):
    """Eigenvalue of theta on the doublet of planes 1 and 3, in turns (+-1/6): from the D4 label."""
    rho = np.array([3, 5, 3, 3])
    return (float(x["L"][16:20] @ rho) / 216 + .5) % 1 - .5


def pair(ex, i, j, eta=None, bound=14., s_bound=10., eps=.2, n=16, rb=(.5, -.5), twist=1):
    """(lambda, q_A.q_B, eta, largest crossing error, leading poles of the two channels). i and j
    are the components with r_1 = +1/2. eta = 1 in the channel q_A - q_B if the two doublets have
    the same eigenvalue; the map x -> x/(x-1) changes it."""
    s, w, m = ex.states, Winding(ex, twist), ex.m
    a, b = s.S[i], s.S[j]
    assert a["L"][20] > 0 and b["L"][20] > 0
    if eta is None:
        u = doublet(a), doublet(b)
        assert max(abs(abs(t) - 1 / 6) for t in u) < 1e-6
        eta = 1 if abs(u[0] - u[1]) < 1e-6 else -1
    qa, qb = (np.round(6 * x["q"]).astype(int) for x in (a, b))
    dot = float(a["q"] @ s.gi @ b["q"])
    nv, nn = ex.short(ex.proj, np.zeros(28), s_bound)
    glue = abs((nn[:, 0] - nn[:, 1] + .5) % 1 - .5) > 1e-4
    out = []
    for z in (1, -1):
        got = w.momenta(qa - z * qb, bound)
        if got is None:
            return None
        hs, y = got
        first = y[np.flatnonzero(hs[:, 2] == 0)[0]]
        ns = np.c_[nn, glue, np.cos(np.pi * (nv @ m.g @ first))]
        out.append(Same(z * dot, hs, z, ns, z * eta, rb))
    y = np.array([-.4 + .3j, -.7 + .1j, -.3 + .6j])
    cross = abs(out[1].s(y / (y - 1)) * abs(1 - y)**-4 / out[0].s(y) - 1).max()
    assert cross < 1e-2 and max(abs(b.norm - 1) for b in out) < 1e-2
    lam = float(np.real(mq.quartic(*out, eps, n)))
    return lam, dot, eta, max(cross, *(b.error for b in out)), [b.poles() for b in out]

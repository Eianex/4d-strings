"""Independent checks of the mixed quartic of e6_mixed_quartic.py (model 2532, |A|^2 |B|^2).

`integral`: the plane is cut into the three regions nearest to 0, 1 and oo (images of each other
under x -> 1-x, 1/x), each with its own channel. The divergence at x = 0 is removed with functions
f = x^(u-2) xbar^(v-2) |1-x|^(2p), whose integral over the whole plane is a product of gammas; the
rest converges. Here there is no cut-off and no analytic continuation of a disc. The residues at
x = 1 and oo are measured, not taken from the cubic couplings.
`Susy`: the same integrand when B is chiral under the supercharge of A. In the orbifold by <theta>
(B in theta^3) or by <theta h> (A in theta^-1 h) the answer is the D-term, lambda = q_A.q_B, when
no massless state is exchanged. Same lattice sums, same blocks, another H-momentum.
`crossing`: relative difference of the s channel with the two other expansions at given points.
"""

import itertools

import e6_mixed_quartic as mq
import numpy as np
from scipy.special import binom, gamma

P = -.7


class Susy(mq.Mixed):
    """B with H-momentum (1/2, 0, 1/2): W = A B X gives |dW|^2, otherwise only the D-term."""

    rb, first = (.5, .5), 0


def series(m, top=2.6, size=64, rad=.3):
    """{(u, v): c} of the terms c x^(u-2) conj(x)^(v-2) with u + v < top at x = 0."""
    x = rad * np.exp(2j * np.pi * (np.arange(size) + .5) / size)
    lg, n = np.log(x), np.arange(6)
    l3 = -np.pi * mq.hyp2f1(.5, .5, 1, 1 - x) / mq.hyp2f1(.5, .5, 1, x) - lg
    l1 = mq.lnw(x, m.al) - lg
    r, le = mq.right(x, m.al, m.e1, m.e3, mq.cyc_s), m.left(x, mq.cyc_s)

    def taylor(f):
        return (np.exp(-1j * np.outer(n, np.angle(x))) @ (f * x**2) / size).real / rad**n
    out = {}
    for (l2, r2, g), c in zip(m.ns, m.c, strict=True):
        for (gl, p2), cp in mq.a2_shells().items():
            if gl != int(g) or (l2 + r2 + p2) / 2 >= top:
                continue
            a = taylor(le * np.exp(l3 * l2 / 2))
            b = taylor((r[0] + r[2] + r[3] * r2 + r[1] * p2) * np.exp(l3 * r2 / 2 + l1 * p2 / 2))
            for i, j in itertools.product(n, n):
                u, v = l2 / 2 + i, (r2 + p2) / 2 + j
                if u + v < top:
                    k = round(u, 6), round(v, 6)
                    out[k] = out.get(k, 0) + c * cp / (1 + gl) * a[i] * b[j]
    return {k: c for k, c in out.items() if abs(c) > 1e-13}


def comparison(m, top=2.6):
    """[(u, v, c)] with G - sum c x^(u-2) xbar^(v-2) |1-x|^(2P) = O(|x|^(top-4))."""
    left, out = series(m, top), []
    while left:
        u, v = min(left, key=lambda k: (sum(k), k))
        c = left.pop((u, v))
        if abs(c) < 1e-12:
            continue
        out.append((u, v, c))
        for i, j in itertools.product(range(6), repeat=2):
            if (i or j) and u + v + i + j < top:
                k = next((z for z in left if abs(z[0] - u - i) + abs(z[1] - v - j) < 1e-5),
                         (round(u + i, 6), round(v + j, 6)))
                left[k] = left.get(k, 0) - c * binom(P, i) * binom(P, j) * (-1)**(i + j)
    return out


def plane(u, v):
    """Integral over the plane of x^(u-2) xbar^(v-2) |1-x|^(2P), analytically continued."""
    def rg(z):                                                       # 1/gamma
        return 0. if abs(z - round(z)) < 1e-7 and z < .5 else 1 / gamma(z)
    top = 1 / rg(u - 1) if rg(u - 1) else None
    if top is None:                                                  # use the other ordering
        u, v = v, u
        top = 1 / rg(u - 1) if rg(u - 1) else None
        if top is None:
            # u and v integers <= 1: limit of equal shifts of u and v
            return (plane(u + 1e-4, v + 1e-4) + plane(u - 1e-4, v - 1e-4)) / 2
    return np.pi * top * gamma(1 + P) * gamma(1 - v - P) * rg(2 - v) * rg(-P) * rg(u + P)


def integral(minus, plus, n=14, low=.01):
    """Integral of the amplitude over the plane; minus, plus: Mixed or Susy of the two channels.
    Returns (value, [(exponent, measured residue)] at 1 and at oo, contribution of |x| < low)."""
    comp = comparison(minus)

    def s(x):
        return sum(c * x**(u - 2) * np.conj(x)**(v - 2) for u, v, c in comp) * abs(1 - x)**(2 * P)

    def polar(f, a, b, centre):
        """Region nearest to 0: |x| < 1, Re x < 1/2; upper half plane, doubled."""
        out = 0.
        for t, w in zip(*mq.gauss(n, 0., 1.), strict=True):            # square root at |x| = 1/2
            r, w = a * (b / a)**(t * t), w * 2 * t * np.log(b / a)
            ph, wp = mq.gauss(n, 0. if r < .5 else np.arccos(.5 / r), np.pi)
            y = r * np.exp(1j * ph)
            jac = 1. if centre < 2 else abs(y)**-4
            out += 2 * w * r**2 * (wp * jac * f(y).real).sum()
        return out
    tot = sum(c * plane(u, v) for u, v, c in comp)
    cuts = [low, .05, .15, .3, .5, 1.]
    for a, b in itertools.pairwise(cuts):
        tot += polar(lambda x: minus.s(x) - s(x), a, b, 0)
    tail = polar(lambda x: minus.s(x) - s(x), low / 10, low, 0)         # below 1e-3: ~ 1e-5
    res, one = [], [1e-5, 1e-3, .03, .15, .5, 1.]
    # x = 1 - y, and x = 1/y; near oo G(x) = G_plus(x/(x-1)) |1-x|^-4
    amp = (lambda y: minus.t(1 - y) / 3**.5,
           lambda y: plus.t(1 / (1 - y)) / 3**.5 * abs(1 - 1 / y)**-4)
    sub = (lambda y: s(1 - y), lambda y: s(1 / y))
    for k in (0, 1):
        for a, b in itertools.pairwise(one):
            tot += polar(lambda y, k=k: amp[k](y) - sub[k](y), a, b, k + 1)
        ph = np.exp(1j * np.pi * (np.arange(32) + .5) / 32)
        for f, sign in ((amp[k], 1), (sub[k], -1)):                  # |y| < 1e-5: one power
            g = [(f(z * ph).real * (abs(z)**-4 if k else 1.)).mean() for z in (1e-5, 1e-4)]
            e = np.log(g[1] / g[0]) / np.log(10) + 2
            tot += sign * 2 * np.pi * g[0] * 1e-10 / e
            if sign > 0:
                res.append((float(e), float(g[0] / 1e-5**(e - 2))))
    return tot + tail, res, tail


def value(minus, plus, **k):
    """lambda from `integral`."""
    out, res, tail = integral(minus, plus, **k)
    return -2 * (out / np.pi - minus.disc(.1)[2]), res, tail


def crossing(minus, plus):
    """The factor sqrt 3 is one number for the two channels and all the pairs."""
    x, y = np.array([.35 + .3j, .5 + .1j, .4 + .5j]), np.array([-.4 + .3j, -.7 + .1j, -.3 + .6j])
    return (abs(minus.t(x) / 3**.5 / minus.s(x) - 1).max(),
            abs(plus.t(y / (y - 1)) / 3**.5 * abs(1 - y)**-4 / minus.s(y) - 1).max())


def channels(q, i, j, kind=mq.Mixed, bound=12., s_bound=10.):
    """The two Mixed (or Susy) of the scalars i, j of e6_cubics_2532.Quartic, or None."""
    a, b = q.states.S[i], q.states.S[j]
    qa, qb = (np.round(6 * s["q"]).astype(int) for s in (a, b))
    dot = float(a["q"] @ q.states.gi @ b["q"])
    ex = [q.exchange(qa - z * qb, bound, s_bound, int(kind is mq.Mixed)) for z in (1, -1)]
    if any(e is None for e in ex):
        return None
    return [kind(z * dot, e[0], z, 1 / 6, e[1]) for z, e in zip((1, -1), ex, strict=True)]


def main():
    """Six minutes. CACHE as in e6_cubics_2532.py."""
    import sys

    import e6_cubics_2532 as c
    q = c.Quartic(sys.argv[1])
    q.at(c.vc.model()["inner_eps"])
    s = q.states.S
    print("mixed pairs: q_A.q_B, crossing, [exponent, residue] at 1 and oo, lambda, second method")
    for i, j in ((23, 227), (25, 239), (27, 228)):
        m = channels(q, i, j)
        out, res, _ = value(*m)
        print((i, j), round(m[0].a, 3), crossing(*m), res, out, q.pair(i, j)[1:], flush=True)
    print("supersymmetric pairs: crossing, lambda - q_A.q_B")
    for i, j in ((23, 168), (23, 184), (29, 168), (83, 207), (83, 228), (83, 204)):
        m = channels(q, i, j, Susy)
        print(s[i]["k"], s[j]["k"], (i, j), "q_A.q_B =", round(m[0].a, 3), crossing(*m),
              value(*m)[0] - m[0].a, flush=True)


if __name__ == "__main__":
    main()

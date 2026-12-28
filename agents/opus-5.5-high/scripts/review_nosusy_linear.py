# ruff: noqa: E501
r"""The part of the one-loop scalar masses that is linear in the charge (task review-nosusy, part A; own derivation).

Elements with the right turn.  Two vertices J^a dX^i(zbar) at zero momentum: right side -dbar conj F_u, a total derivative, so only the
corner z -> 0 counts and the result is  i tau2 (p.a) conj(theta1'/theta1(u))  in the units of c of review_nosusy_slope.py.  The part k.psi psi^i
has a 1/k^2 pole and adds minus theta_s'/theta_s(u) (check: the odd spin structure cancels).  Both are linear in p.a, so
    m^2 = smooth(factor of the parent) + T.a ,      one vector T for each parent.
Domains: (1, theta h) and its images (12 up to sign), (1, theta) and its images (4 up to sign).
Control (literature, Atick-Dixon-Sen / Dine-Seiberg-Witten): the supersymmetric elements alone must give T.a = a . sum of the charges of the
massless left-handed chiral fermions, that is g^4 q TrQ M_P^2/(192 pi^2), with 1/alpha' = g^2 M_P^2/4.
Run: python FILE INPUT.pkl V ...
"""
import pickle
import sys

import numpy as np
from review_nosusy_slope import (
    NMAX,
    SIZE,
    TACH,
    D,
    String,
    eta_power,
    factors,
    frac,
    pmul,
    shell,
    slope,
    upsample,
)

PI = np.pi
PER, NT = 6, 1536                                  # period of the right functions and samples


def th(k, z, tau, der=False):
    """theta_k(z | tau) (k = 1..4) with nome exp(i pi tau), or its derivative."""
    n = np.arange(-14, 15)
    h = n + .5 if k in (1, 2) else n
    s = {1: 1j ** 0 * (-1.) ** n * -1j, 2: 1. + 0 * n, 3: 1. + 0 * n, 4: (-1.) ** n}[k]
    e = s * np.exp(1j * PI * tau * h * h + 2j * PI * h * z)
    return (e * (2j * PI * h if der else 1)).sum()


def eta(tau):
    return np.exp(1j * PI * tau / 12) * np.prod(1 - np.exp(2j * PI * tau * np.arange(1, 60)))


def rfun(signs, tau, S):
    """sum over spin structures of theta_s(0) theta_s(u)^2 theta_s(-2u) (theta1'/theta1 - theta_s'/theta_s)(u) / (eta^3 theta1(u)^2 theta1(-2u)), u = 1/3 or tau/3."""
    u = tau / 3 if S else 1 / 3
    t1 = th(1, u, tau, True) / th(1, u, tau)
    t = 0
    for k, s in signs.items():
        t += s * th(k, 0, tau) * th(k, u, tau) ** 2 * th(k, -2 * u, tau) * (t1 - th(k, u, tau, True) / th(k, u, tau))
    return t * np.sqrt(27) / eta(tau) ** 3 / (th(1, u, tau) ** 2 * th(1, -2 * u, tau))


def rseries(signs, S):
    """Coefficients of exp(2 pi i tau n / PER), n from -PER."""
    y = 0.8
    x = np.arange(NT) * PER / NT
    f = np.array([rfun(signs, a + 1j * y, S) for a in x])
    c = np.fft.fft(f) / NT
    n = np.arange(-PER, 8 * PER)
    return c[n % NT] * np.exp(2 * PI * y * n / PER), n / PER


SW = {2: 4, 3: 3, 4: 2}
G = {"h": {3: .5, 4: -.5, 2: .5}, "hs": {3: .5, 4: .5, 2: -.5}, "0": {3: .5, 4: -.5, 2: -.5}}


class Parent:
    """Momentum lattice M of parent c, its dual M*, and its own shift w: scalars of class c are the roots a of M with a.w = 1/3 mod 1.

    M0 = {p in L : p.v integer}, T = M0*.  M = L for c = 0, else M0 + Z x with x in L + j g + v of norm 2.  M* = {p in T : p.x integer}."""

    def __init__(self, S, c, x=None):
        self.S, self.x = S, x
        if c == 0:
            self.w = S.v
            return
        # a vector of T = M0* with x.w = 1/3 mod 1 : small ones of L* + k v
        for k in (0, 1, 2):
            for j in range(3):
                p = S.short([w for w, i in S.star if i == j], 16 * k, 4 / 3 if k == 0 and j else 2.)
                q = np.flatnonzero(np.abs(frac(p @ x + 1e-9) - 1 / 3) < 1e-6)
                if len(q):
                    self.w = 4 * p[q[0]]
                    assert abs(frac(self.w @ S.d + 1e-9)) < 1e-5 and abs(frac(1.5 * self.w @ self.w + 1e-9)) < 1e-5
                    return
        raise ValueError

    def words(self, star):
        """[(word, base vector, projection vector, constant)]: weight (1/3) sum_m e(m (q.projection - constant)) on q in word + base."""
        S = self.S
        zero = np.zeros(S.off[-1])
        if self.x is None:
            return [(w, zero, None, 0.) for w, j in S.star if star or j == 0]
        if star:
            return [(w, k * S.v, self.x, 0.) for w, _ in S.star for k in range(3)]
        return [(w, k * self.x, S.v, k * (self.x @ S.v)) for w, j in S.star if j == 0 for k in range(3)]


def lseries(P, star, shift, phase):
    """eta^-24 sum_p p q^(p^2/2), p in M (or M*) + shift, weight e(p.phase)."""
    N, S = 4096, P.S
    tot = np.zeros((S.off[-1], N), complex)
    memo = {}
    cp, cs = S.cut(phase), S.cut(shift)
    for w, base, proj, const in P.words(star):
        cb = S.cut(base)
        for m3 in range(1 if proj is None else 3):
            cj = None if proj is None else S.cut(m3 * proj)
            fs = []
            for i, g in enumerate(w):
                key = (i, g, tuple(np.round(cb[i], 5)), m3)
                if key not in memo:
                    s, gl = S.comps[S.types[i]]
                    q0 = cb[i] + cs[i]
                    hk = (S.types[i], g, tuple(np.round(q0, 6)))
                    if hk not in S.cache:
                        S.cache[hk] = shell(s, gl[g] + q0, 2 * NMAX)
                    p = S.cache[hk]
                    e = np.round((p * p).sum(1) / 2 * D).astype(int)
                    ph = np.exp(2j * PI * (p @ cp[i] + (0 if cj is None else (p - cs[i]) @ cj[i])) - 5. * e / D)
                    memo[key] = [np.fft.fft(np.bincount(e, (ph * m).real, N)[:N] + 1j * np.bincount(e, (ph * m).imag, N)[:N]) for m in (np.ones(len(p)), *p.T)]
                fs.append(memo[key])
            cf = 1. if proj is None else np.exp(-2j * PI * m3 * const) / 3
            for i in range(len(w)):
                r = np.full(N, cf, complex)
                for j in range(len(w)):
                    if j != i:
                        r = r * fs[j][0]
                for m in range(S.dim[i]):
                    tot[S.off[i] + m] += r * fs[i][m + 1]
    s = np.fft.ifft(tot, axis=1)[:, :SIZE] * np.exp(5. * np.arange(SIZE) / D)
    et = upsample(eta_power(-24, NMAX), D, SIZE)
    return np.array([pmul(x, et, SIZE) for x in s])


_R = {}
LTACH = [0.]


def piece(S, star, shift, phase, signs, Sflag, width, norm, nodes=30):
    """int d2tau/tau2^2 over F and its translates 0..width-1 of  i * norm * left * conj(right)."""
    key = (tuple(signs.items()), Sflag)
    if key not in _R:
        _R[key] = rseries(signs, Sflag)
    c, eR = _R[key]
    L = lseries(S, star, shift, phase) * norm * 1j
    eL = np.arange(SIZE) / D - 1
    out = np.zeros(len(L), complex)
    for n, h in zip(c, eR, strict=True):
        pos = round((h + 1) * D)
        if abs(n) < 1e-7 or not 0 <= pos < SIZE:
            continue
        v = L[:, pos] * np.conj(n) * width
        if np.abs(v).max() < 1e-7:
            continue
        if h < -1e-9:                              # cancels against the elements without the turn when the string has no tachyon
            assert abs(h + .5) < 1e-9
            LTACH[0] = LTACH[0] + v
            continue
        from scipy.special import expn
        out += v * (expn(2, 4 * PI * h) if h > 1e-9 else 1.)
    gx, gw = np.polynomial.legendre.leggauss(nodes)
    for t1, w1 in zip(gx / 2, gw / 2, strict=True):
        lo = np.sqrt(1 - t1 * t1)
        for t2, w2 in zip((1 + lo) / 2 + gx * (1 - lo) / 2, gw * (1 - lo) / 2, strict=True):
            for n in range(width):
                tau = t1 + n + 1j * t2
                out += w1 * w2 / t2 ** 2 * (L @ np.exp(2j * PI * tau * eL)) * np.conj(c @ np.exp(2j * PI * tau * eR))
    return out


def linear(P, susy_only=False):
    """(T without supersymmetry, T of the supersymmetric elements alone with 1/3 instead of 1/6) for the scalars of one parent."""
    k = 3 / (2 * PI ** 2)                          # sign: orientation of the right turn, fixed by the supersymmetric control
    nS = 1j / np.sqrt(3)
    S = P.S
    w, d, z = P.w, S.d, 0 * S.d

    def sw(g):
        return {SW[a]: b for a, b in g.items()}
    LTACH[0] = 0 * z
    susy = piece(P, False, z, w, G["0"], False, 1, 1) + piece(P, True, w, z, sw(G["0"]), True, 3, nS)
    if susy_only:
        return k * 2 / 3 * susy.real
    brk = (piece(P, False, z, w + d, G["h"], False, 1, 1) + piece(P, True, w + d, z, sw(G["h"]), True, 6, nS)
           + piece(P, False, d, w, G["hs"], False, 2, 1) + piece(P, True, w, d, sw(G["hs"]), True, 3, nS))
    T = k * 2 / 6 * (susy + brk)
    assert np.abs(T.imag).max() < 1e-6
    return T.real, k * 2 / 3 * susy.real


def masses(S):
    """For each class: scalar weights a, smooth part, T_c.a."""
    fac = factors(S)
    out = []
    for c, (m0, sc) in enumerate(S.roots()):
        s = sc[np.abs(frac(sc @ S.d + 1e-9)) < 1e-5]
        if not len(s):
            out.append((s, np.zeros(0), np.zeros(0), np.zeros(33)))
            continue
        P = Parent(S, c, None if c == 0 else sc[0])
        T, _ = linear(P)
        tl = (LTACH[0] * (3 / (2 * PI ** 2)) * 2 / 6).real
        sm = np.zeros(len(s))
        whole = np.vstack([m0, sc, -sc])
        ev = whole[np.abs(frac(whole @ S.d + 1e-9)) < 1e-5]
        for x, a, _, _ in fac[c]:
            reach = np.zeros(len(ev), bool)
            reach[np.argmin(((ev - a) ** 2).sum(1))] = True
            while True:
                new = reach | (np.abs(np.round(ev @ ev[reach].T)) > 0).any(1)
                if (new == reach).all():
                    break
                reach = new
            grp = ev[reach]
            hit = (np.round(s @ grp.T) == 2).any(1)
            sm[hit] = slope(S, a, x)
            assert np.abs(np.real(TACH[0]) + s[hit] @ tl).max() < 1e-5, ("tachyon", TACH, s[hit] @ tl)
        out.append((s, sm, s @ T, T))
    return out


if __name__ == "__main__":
    inp = pickle.load(open(sys.argv[1], "rb"))
    for n in sys.argv[2:]:
        S = String(inp, "E6E6E6A2A2", tuple(map(int, n.split(","))))
        P = Parent(S, 0)
        Ts = linear(P, True)
        m0 = S.short([w for w, j in S.star if j == 0], 0)
        lh = np.vstack([m0[np.abs(frac(m0 @ S.v) - 1 / 3) < 1e-6], S.short([w for w, _ in S.star], 16)])
        print(n, "supersymmetric control: largest |T - 3 sum p| =", np.abs(Ts - 3 * lh.sum(0)).max(), " largest |T| =", np.abs(Ts).max())
        for c, (_, sm, ta, _) in enumerate(masses(S)):
            print(" class", c, "m^2:", dict(zip(*[x.tolist() for x in np.unique(np.round(sm + ta, 3), return_counts=True)], strict=True)))

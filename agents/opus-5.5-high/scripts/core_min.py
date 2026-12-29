# ruff: noqa: E501, E741
r"""CORE-41: does the one-loop energy choose the ceiling in the class of M52, turn (7,1,2)/6?  (report core-min.md)

g acts as the turn v/6, v = (7,1,2), on the three planes (both sides, vectors and spinors on the right) and as a shift (V1, V2) of E8 x E8.
Piece (a, b): class of g^a, trace of g^b.  Pieces that generate the whole Z6 turn the three planes; the others keep a supersymmetry each.

  joined    left trace of g (first levels), floors, forces of the 11 tachyon-free left sides: what an untwisted field can never change
  energy    one-loop energy of the 11
  zero      why a left state at -1/3 in the class of g^2 costs no energy
  control   covariance of the pieces, energy of M52 against core-tension, zero of the pieces that keep a supersymmetry, supersymmetric mass against its massless charges
  mass      one-loop masses squared of the untwisted scalars of M52 (and of the other left side at the ceiling)
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python core_min.py joined | energy | zero | control | mass
"""
import itertools
import sys
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from math import gcd

import core_nine as C
import core_rank as R
import core_tension as T
import numpy as np

LD, CD, PI = T.LD, T.CD, T.PI
TURN = (7, 1, 2)
TWO = 2j * PI
M52 = ((0, 0, 0, 0, 1, 0, 0, 0, 0), (0, 0, 0, 1, 0, 0, 0, 0, 1))
RNG = np.arange(-9, 10)


# ---------------------------------------------------------------- pieces (a, b)
MEMO, RIGHT = {}, {}                                                  # one turn per order in this file, so (order, a, b, plane) fixes the right side


def memo(f):
    """keep the values on the integration grid (arrays of GRID are made once)"""
    def g(t, *args):
        if id(t) not in KEEP:
            return f(t, *args)
        k = f.__name__, id(t), *args
        if k not in MEMO:
            MEMO[k] = f(t, *args)
        return MEMO[k]
    return g


KEEP = set()


@memo
def eta(t):
    return T.eta(t)


@memo
def th(t, x, a, b, half, alt, ins=False):
    """sum of q^(p^2/2) exp(2 pi i b x p) (-1)^(alt n), p = n + half + a x; with p inserted if ins"""
    s = LD(half) + a * x
    n = RNG - int(np.round(float(s)))
    p = n + s
    w = np.exp(1j * PI * np.multiply.outer(t, p**2) + TWO * b * x * p) * (-1.)**(alt * n)
    return (w * p).sum(-1) if ins else w.sum(-1)


def product(t, xs, a, b, half, alt, i=None):
    out = np.ones(t.shape, CD)
    for j, x in enumerate(xs):
        out = out * th(t, x, a, b, half, alt, j == i)
    return out


def e8(t, xs, a, b, i=None):
    return sum(product(t, xs, a, b, h, z, i) for h in (0, .5) for z in (0, 1)) / 2


def spin8(t, xs, a, b, i=None):
    """vectors minus one spinor"""
    return (product(t, xs, a, b, 0, 0, i) - product(t, xs, a, b, 0, 1, i) - product(t, xs, a, b, .5, 0, i) - product(t, xs, a, b, .5, 1, i)) / 2


def odd(t, x, a, b, ins=False):
    """theta_1 with the same turn (up to a constant phase); ins: with the charge inserted"""
    return th(t, x, a, b, .5, 1, ins)


class Piece:
    """all the 36 pieces of a string; V in units 1, turn v (integers over n), number of common fixed points through the constant"""
    def __init__(self, n, v, V):
        self.n, self.v, self.V = n, [LD(x) / n for x in v], [[LD(int(x)) / (2 * n) for x in w] for w in V]
        self.d = sum(x * x for w in self.V for x in w) - sum(x * x for x in self.v)
        self.det = {k: np.prod([4 * np.sin(PI * k * x)**2 for x in self.v]) for k in range(1, n) if all(k * x % n for x in v)}

    def bos(self, t, a, b):
        """|bosons of the three planes|^2, real"""
        out = self.det[gcd(gcd(a, b), self.n)] * np.ones(t.shape, LD)
        for x in self.v:
            out = out * np.abs(eta(t) / odd(t, x, a, b))**2
        return out

    def left(self, t, a, b, i=None):
        x, y = self.V
        f = e8(t, x, a, b, i if i is not None and i < 8 else None) * e8(t, y, a, b, i - 8 if i is not None and i >= 8 else None)
        return f / eta(t)**18

    def right(self, t, a, b, plane=None):
        """fermions; with plane = 1, 2, 3: the total turn of that plane, fermions plus bosons, inserted"""
        w = [LD(0), *self.v]
        f = spin8(t, w, a, b)
        if plane is not None:
            x = self.v[plane - 1]
            f = spin8(t, w, a, b, plane) - f * odd(t, x, a, b, True) / odd(t, x, a, b)
        return f / eta(t)**6

    def phase(self, a, b):
        return np.exp(-1j * PI * a * b * self.d)

    def z(self, t, a, b, i=None, plane=None):
        r = np.conj(self.right(t, a, b, plane)) * self.bos(t, a, b) if id(t) not in KEEP else RIGHT.get((id(t), self.n, a, b, plane))
        if r is None:
            r = RIGHT[id(t), self.n, a, b, plane] = np.conj(self.right(t, a, b, plane)) * self.bos(t, a, b)
        return self.phase(a, b) * self.left(t, a, b, i) * r


def whole(n):
    return [(a, b) for a in range(n) for b in range(n) if gcd(gcd(a, b), n) == 1]


X, W = (x.astype(LD) for x in np.polynomial.legendre.leggauss(28))


TOP = 4.2


def grid():
    """points and weights (d^2 tau) of the cap below tau2 = 1 and of the strips above; the strips are averaged over tau1 first"""
    t1 = X / 2
    lo = np.sqrt(1 - t1**2)
    t2 = lo[:, None] + (X[None] + 1) / 2 * (1 - lo[:, None])
    yield t1[:, None] + 1j * t2, W[:, None] / 2 * W[None] / 2 * (1 - lo[:, None])
    line = np.arange(96).astype(LD) / 96
    for u, v in ((1, 2), (2, 3), (3, TOP)):
        y = u + (X + 1) / 2 * (LD(v) - u)
        yield line[:, None] + 1j * y[None], np.ones((96, 1), LD) / 96 * W[None] / 2 * (LD(v) - u)


YS = np.linspace(1.9, TOP, 16).astype(LD)
GRID = [(t.astype(CD), w) for t, w in grid()]
LINE = (np.arange(96).astype(LD)[:, None] / 96 + 1j * YS[None]).astype(CD)
KEEP |= {id(t) for t, _ in GRID} | {id(LINE)}
HALF = [(a, b) for a, b in whole(6) if (a, b) < (-a % 6, -b % 6)]        # (a, b) and (-a, -b) integrate to the same real part


def integral(f, k):
    """int_F d^2tau / tau2^k f, real part.  Above TOP the physical levels are used, in steps of 1/6 on each side: c0 + sum of c_j exp(-4 pi j tau2 / 6), fitted on YS (rounding grows as exp(2 pi tau2), so no direct tail)"""
    out = sum((f(t).real * w / t.imag**k).sum() for t, w in GRID)
    m = f(LINE).real.mean(0).astype(float)
    y = YS.astype(float)
    A = np.exp(-2 * np.pi / 3 * np.outer(y, range(9)))
    scale = A.max(0)
    c = np.linalg.lstsq(A / scale, m, rcond=None)[0] / scale
    x, w = np.polynomial.legendre.leggauss(30)                            # tail with tau2 = TOP / u
    u = (x + 1) / 2
    tail = sum((w / 2 * TOP / u**2 * (u / TOP)**k * c[j] * np.exp(-2 * np.pi / 3 * j * TOP / u)).sum() for j in range(9))
    return out + tail, c[0]


# ---------------------------------------------------------------- the class
@cache
def eleven():
    """tachyon-free left sides of the class: g starts at zero or above (R11467)"""
    out = []
    for a, b in R.pairs(6, TURN):
        fl = {k: T.floor_left(6, TURN, k) + a[2][k] + b[2][k] for k in range(1, 6)}
        if fl[1] >= 0:
            out.append((a[3] + b[3] + 16, a, b, fl))
    return sorted(out, key=lambda x: (min(x[3].values()) < 0, x[0], x[1][0], x[2][0]))


def series(P, b, top=3):
    """left trace of g^b without turned class, planes included: coefficients of q^-1, q^0, ...; from values on a circle"""
    m, y = 64, LD(.35)
    t = (np.arange(m).astype(LD) / m + 1j * y).astype(CD)
    f = P.left(t, 0, b)
    for x in P.v:
        f = f * T.turned(t, b * x)
    c = [(f * np.exp(-TWO * k * t)).mean() for k in range(-1, top)]
    return [complex(z) for z in c]


def below(P, k):
    """net left states with energy below zero in class k, before the projection: energy -> number, per fixed point"""
    m = 6 * 64
    y = LD(1.5)
    t = (np.arange(m).astype(LD) / 64 + 1j * y).astype(CD)
    f = P.left(t, k, 0)
    for x in P.v:
        z = odd(t, x, k, 0)
        f = f * eta(t) / z * 1j
    out = {}
    for j in range(-6, 1):
        e = Q(j, 6)
        out[e] = complex((f * np.exp(-TWO * float(e) * t)).mean())
    return {str(e): round(abs(z), 4) for e, z in out.items() if abs(z) > 1e-5}


def joined():
    print("  first coefficients of the left trace of g, g^2, g^3 (levels -1, 0, 1, 2): an untwisted field cannot change them if the power turns the three planes (g, g^2)")
    groups = Counter()
    for f, a, b, fl in eleven():
        P = Piece(6, TURN, (a[1], b[1]))
        s = {k: [round(z.real, 4) + 0. for z in series(P, k)] for k in (1, 2, 3)}
        assert max(abs(z.imag) for k in (1, 2, 3) for z in series(P, k)) < 1e-6
        groups[tuple(s[1])] += 1
        V = np.array(P.V, float).ravel()
        x = ROOTS @ V
        keep = ROOTS[np.abs(x - np.round(x)) < 1e-9]
        S = C.simple(keep)
        name = " x ".join(sorted(C.group(c, keep)[0] for c in S)) + f" x U(1)^{16 - sum(map(len, S))}"
        print(f"  {a[0]} {b[0]}: {name}, forces {f}; left floors { {k: str(x) for k, x in fl.items() if k < 4} }; traces g {s[1]}, g^2 {s[2]}, g^3 {s[3]}; states at or below zero {({k: below(P, k) for k in (1, 2)})}")
    print("  different traces of g:", len(groups), groups)


def energy():
    rows = []
    for f, a, b, fl in eleven():
        P = Piece(6, TURN, (a[1], b[1]))
        z, end = integral(lambda t, P=P: sum(P.z(t, c, d) for c, d in HALF) / 3, 3)
        s = [round(x.real, 6) for x in series(P, 1)]
        rows.append((float(T.UNIT * z), float(end), f, s, a[0], b[0], fl))
    print("  V in M_s^4; N_b - N_f of the whole string; forces; lowest left energy in g, g^2, g^3")
    for v, end, f, s, a, b, fl in sorted(rows, key=lambda r: r[0]):
        print(f"  {v:+.9f}  {end:12.6f}  {f:4d}  {[str(fl[k]) for k in (1, 2, 3)]}  trace of g {s[:3]}  {a} {b}")


def string(a, b):
    lab = {c[0]: c[1] for c in T.classes(6)}
    return Piece(6, TURN, (lab[a], lab[b]))


ROOTS = np.r_[np.c_[T.ROOT / 2, 0 * T.ROOT], np.c_[0 * T.ROOT, T.ROOT / 2]]


def mass():
    """m^2 (scalar with charge P, plane i) = g^2 M_s^2 / (32 pi^3) x P . int_F d^2tau / tau2^2 Z with (left charge) (turn of plane i) inserted.
    The insertion is invariant under the unbroken forces: it can only point along an abelian one.  Planes 1 and 2 are equal"""
    other = next((a[0], b[0]) for _, a, b, fl in eleven() if min(fl.values()) >= 0 and {a[0], b[0]} != set(M52))
    for name, lab in (("M52", M52), ("the other left side at the ceiling", other)):
        P = string(*lab)
        V = np.array(P.V, float).ravel()
        x = ROOTS @ V
        keep = ROOTS[np.abs(x - np.round(x)) < 1e-9]
        _, s, vt = np.linalg.svd(keep)
        U = vt[(s > 1e-8).sum():]
        y = ROOTS @ (2 * V)
        big = ROOTS[np.abs(y - np.round(y)) < 1e-9]
        print(f"  {name} {lab}: roots kept {len(keep)}, abelian directions {len(U)}; roots kept by g^2 {len(big)}, rank {np.linalg.matrix_rank(big)}")
        t = np.array([.13 + 1.11j, .4 + 1.05j], CD)
        off = 0.
        for pl in (1, 2, 3):
            I = np.array([complex(sum(P.z(t[:1], c, d, i, pl) for c, d in whole(6))[0]).real for i in range(16)])
            off = max(off, np.abs(I - U.T @ (U @ I)).max())
        print(f"    part of the insertion outside the abelian directions: {off:.1e}")
        constant(P, U, t)
        for u in U:
            nz = [i for i in range(16) if abs(u[i]) > 1e-9]
            print("    abelian direction", (np.round(u, 4) + 0.).tolist())
            for pl in (1, 3):
                f = lambda t, pl=pl, nz=nz, u=u, P=P: sum(u[i] * P.z(t, c, d, i, pl) for i in nz for c, d in HALF) / 3  # noqa: E731
                z, end = integral(f, 2)
                two = complex(sum(u[i] * P.z(t, c, d, i, pl)[0] for i in nz for c, d in itertools.product((0, 2, 4), repeat=2) if c or d)).real / 6
                tot = float(z) + two * np.pi / 3
                print(f"      plane {pl}: integral of the pieces of order six {float(z):+.8f} = {float(z) * 3 / np.pi:+.7f} pi/3 (massless part {end:+.6f}); pieces of g^2 {two + 0.:+.6f} pi/3")
                w = (x - TURN[pl - 1] / 6) % 1
                S = ROOTS[(np.abs(w) < 1e-9) | (np.abs(w - 1) < 1e-9)]
                for q, m in sorted(Counter((np.round(S @ u, 9) + 0.).tolist()).items()):
                    r = q * tot / (32 * np.pi**3)
                    print(f"        {m} complex scalars{' in each of the planes 1 and 2' if pl == 1 else ''} with charge {q:+.5f}: m^2 = {r:+.8f} g^2 M_s^2 = {r * 8 * np.pi**2 + 0.:+.5f} / (8 pi^2)")


LEFT0, HELP, RIGHT0 = {2: 2, 3: 3, 1: -1, 6: -6}, {1: 3, 2: -6, 3: -1, 6: 2}, {3: 2, 2: 3, 6: -1, 1: -6}


def constant(P, U, t):
    """at the ceiling the left side with a charge inserted has weight 0 and nothing below zero, so it is a number in every piece; the sum over pieces is then a number too"""
    for u in U:
        f = [sum(u[i] * P.left(t, c, d, i) * np.prod([eta(t) / odd(t, x, c, d) for x in P.v], 0) for i in range(16) if abs(u[i]) > 1e-9) for c, d in whole(6)]
        g = [sum(u[i] * P.z(t, c, d, i, pl) for i in range(16) if abs(u[i]) > 1e-9 for c, d in whole(6)) / 6 for pl in (1, 2, 3)]
        print(f"    left side with the charge {np.round(u, 4).tolist()} inserted: largest change between two tau, every piece {float(max(abs(x[0] - x[1]) for x in f)):.1e} (largest value {float(max(abs(x[0]) for x in f)):.3f}); sum over pieces, planes 1, 2, 3, at the two tau {[[round(complex(y).real, 9) for y in x] for x in g]}")


def zero():
    """why a left state at -1/3 in the class of g^2 costs nothing: left trace of g = (that of the ceiling) - a x h; h and the right trace are exchanged by W2: 1 <-> 2, 3 <-> 6.
    W2 maps the domain of Gamma0(6) to itself, so J = int h conj(R) = s conj(J), J real; s = -1 gives J = 0"""
    t = np.array([.13 + .81j, -.31 + 1.2j, .4 + .75j], CD)
    for f, a, b, _ in eleven():
        P = Piece(6, TURN, (a[1], b[1]))
        L = P.left(t, 0, 1) * np.prod([T.turned(t, x) for x in P.v], 0)
        z = (T.quot(LEFT0, t) - L) / T.quot(HELP, t)
        print(f"  forces {f}: (ceiling - left trace) / h = {np.round(z.astype(complex), 10)}  {a[0]} {b[0]}")
    w = (2 * t - 1) / (6 * t - 2)
    a = T.quot(HELP, w) * np.conj(T.quot(RIGHT0, w)) / w.imag
    b = T.quot(RIGHT0, t) * np.conj(T.quot(HELP, t)) / t.imag
    print("  s =", np.round((a / b).astype(complex), 12))
    w = (3 * t + 1) / (6 * t + 3)
    a = T.quot(HELP, w) * np.conj(T.quot(RIGHT0, w)) / w.imag
    print("  order 2 x 3 exchange, control: h conj(R) under W3 over (ceiling left trace) conj(R under W3) has constant modulus:", np.round(np.abs(a * t.imag / (T.quot(LEFT0, t) * np.conj(T.quot({1: 2, 6: 3, 2: -1, 3: -6}, t)))).astype(float), 10))


def control():
    a, b = ({c[0]: c[1] for c in T.classes(6)}[x] for x in M52)
    P = Piece(6, TURN, (a, b))
    t = np.array([.13 + 1.11j, -.31 + 1.2j, .4 + 1.05j], CD)
    worst = [0, 0]
    for m, k in (((None, None), 0), ((9, 1), 1), ((12, 3), 1), ((10, 2), 1)):
        for c, d in itertools.product(range(6), repeat=2):
            if (c, d) == (0, 0) or (c % 3 == d % 3 == 0):
                continue
            z = P.z(t, c, d, *m)
            worst[0] = max(worst[0], np.abs(P.z(t + 1, c, d, *m) - P.z(t, c, (c + d) % 6, *m)).max() / max(np.abs(z).max(), 1e-12))
            s = P.z(-1 / t, c, d, *m) * np.abs(t)**2                     # weight (-1, -1) for the energy: tau2^-1 Z invariant
            u = P.z(t, d, -c % 6, *m)
            if k:                                                        # one insertion on each side
                s = s / (t * np.conj(t))
            worst[1] = max(worst[1], np.abs(s - u).max() / np.abs(u).max() if np.abs(u).max() > 1e-12 else np.abs(s).max())
    print("  covariance of the pieces: T", float(worst[0]), " S", float(worst[1]))
    z, end = integral(lambda t: sum(P.z(t, c, d) for c, d in HALF) / 3, 3)
    print(f"  M52: V = {float(T.UNIT * z):+.9f} (core-tension +0.013213309), N_b - N_f = {float(end):.6f} (core-nine 48)")
    print("  pieces of g^2: largest value", float(max(np.abs(P.z(t, c, d)).max() for c, d in itertools.product((0, 2, 4), repeat=2) if c or d)))
    print("  pieces of g^3, right side: largest value", float(max(np.abs(spin8(t, [LD(0), *P.v], c, d)).max() for c, d in ((0, 3), (3, 0), (3, 3)))),
          " with one turn inserted (planes 1, 2, 3)", [float(max(np.abs(spin8(t, [LD(0), *P.v], c, d, i)).max() for c, d in ((0, 3), (3, 0), (3, 3)))) for i in (1, 2, 3)])
    susy()


def susy():
    """Z3 with supersymmetry, shift (1,1,0^6; 2,0^7)/3 and others with an abelian force: the insertion must give the number of massless chiral fields weighted with their charge"""
    cl = T.classes(3)
    for a, b in itertools.product(cl, repeat=2):
        lv = Q(int(a[1] @ a[1] + b[1] @ b[1]), 72) - Q(18, 18)
        if (3 * lv).denominator != 1:
            continue
        P = Piece(3, (4, 1, 1), (a[1], b[1]))
        t = np.array([.13 + 1.11j, .4 + 1.05j], CD)
        D = np.array([[sum(P.z(t, c, d, i, pl) for c, d in whole(3)) / 3 for i in range(16)] for pl in (1, 2, 3)])
        if np.abs(D).max() < 1e-9:
            continue
        print(f"  Z3 {a[0]} {b[0]}: insertion constant to {float(np.abs(D[:, :, 0] - D[:, :, 1]).max()):.1e}, equal in the three planes to {float(np.abs(D - D[:1]).max()):.1e}; length {float(np.linalg.norm(D[0, :, 0].real.astype(float))):.6f}, by hand {chiral(a[1], b[1])}")


def chiral(a, b):
    """|sum of the charges| of the massless chiral fields of the Z3 string: 3 x (P.V = 1/3) without turn, 27 x turned, oscillators included"""
    V = np.r_[a, b] / 6
    r = T.ROOT / 2
    big = np.r_[np.c_[r, 0 * r], np.c_[0 * r, r]]
    best = []
    for s in (1, -1):
        x = (big @ V - s / 3) % 1
        un = 3 * big[(np.abs(x) < 1e-6) | (np.abs(x - 1) < 1e-6)].sum(0)
        L = [np.r_[np.zeros((1, 8)), r, R.ROOT4 / 2] + w for w in (a / 6, b / 6)]
        tw = np.zeros(16)
        for n2, mult in ((4 / 3, 27), (2 / 3, 81), (0, 162)):          # p^2/2 + N = 2/3; N = 1/3: three oscillators; N = 2/3: six
            A, B = ((y * y).sum(1) for y in L)
            for i, j in np.argwhere(np.abs(A[:, None] + B - n2) < 1e-6):
                tw += mult * np.r_[L[0][i], L[1][j]]
        best.append((un, tw))
    return float(np.linalg.norm(best[0][0] + best[0][1])), float(np.linalg.norm(best[1][0] + best[1][1]))


if __name__ == "__main__":
    for k in sys.argv[1:] or ["joined", "energy", "zero", "control", "mass"]:
        print("==", k, flush=True)
        globals()[k]()

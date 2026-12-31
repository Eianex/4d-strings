"""Two checks for core_side12.py (report: reports/core-side12.md).

1. Another method.  The same elements at finite eps, not as a series and with no oscillator algebra:
   contour integrals over closed two-point functions of turned fields, summed by Wick.
2. Unequal energy.  Read at time 0 the first order must be
     W(1) D+ - D- W(1) + C3(1) + [W moved from z = 1 to the joint z0 = 1 - eps],
   D+- = sum L_+-n / n, W(1) = sum of all modes, C3(1) = :psi^e G:(1).  Read at the joint each
   element gains exp(-t0 (change of (L_0 - 1/2)/length)), t0 = eps ln eps + ..., nothing else.
"""

import random
from collections import defaultdict
from fractions import Fraction as F
from itertools import count

import numpy as np
from core_side12 import SECTORS, H, Joining, Sector, U, dressed, flight, lop, norm

PTS = 512
SERIAL = count()


# ---------- 1. contours
class Leg:
    def __init__(self, sec, side, fer, i, sg, m, eps, at):
        """The mode m of the field (fer, i, sg) in the string's own coordinate; circle number at."""
        self.key, self.n = (fer, i, sg), next(SERIAL)
        th = 2 * np.pi * np.arange(PTS) / PTS
        rad = 0.5 * 0.8**at if side == "in" else 2.0 * 1.25**at  # nested circles
        self.z = rad * np.exp(1j * th)
        self.lnz = np.log(rad) + 1j * th
        q, wt = m / U, 0.5 if fer else 1.0
        if side == "in":
            s = eps / (1 - eps)
            lnzeta = self.lnz + s * np.log(1 - self.z)
            dz = 1 / self.z - s / (1 - self.z)  # d ln zeta / dz
        else:
            lnzeta = self.lnz + eps * np.log(1 - 1 / self.z)
            dz = 1 / self.z + eps / (self.z**2 * (1 - 1 / self.z))
        # dz (dzeta/dz)^(1-h) zeta^(m+h-1) = dz (z dln)^(1-h) z^(h-1) zeta^m
        self.w = np.exp(q * lnzeta) * (self.z * dz) ** (1 - wt) * np.exp((wt - 1) * self.lnz)
        self.w = self.w * self.z / PTS


class Point:
    def __init__(self, fer, i, sg, x):
        self.key, self.n = (fer, i, sg), next(SERIAL)
        self.z, self.lnz, self.w = np.array([x + 0j]), np.array([np.log(x) + 0j]), np.array([1.0])


def two(sec, x, y):
    """<x y>, x outside."""
    (fer, i, sg), other = x.key, y.key
    if other != (fer, i, -sg):
        return 0.0
    z, w = x.z[:, None], y.z[None, :]
    lz, lw = x.lnz[:, None], y.lnz[None, :]
    if fer:
        r = sec.shift("f", i, sg)
        if r == 0 and sg == 1:
            r = U  # psi+_0 makes, psi-_0 takes
        r /= U
        f = np.exp((-r - 0.5) * lz + (r - 0.5) * lw) / (1 - w / z)
    else:
        m = (sec.shift("b", i, sg) or U) / U
        f = np.exp(m * (lw - lz)) * (m / w / (z - w) + 1 / (z - w) ** 2)
    return complex(x.w @ f @ y.w)


def wick(sec, legs, p, memo):
    if not legs:
        return 1.0
    x, rest = legs[0], legs[1:]
    tot = 0.0
    fer = x.key[0]
    if not fer and x.key[1] == 0:
        tot += complex(np.sum(x.w / x.z)) * p[x.key[2]] * wick(sec, rest, p, memo)
    sign = 1
    for n, y in enumerate(rest):
        if y.key[0] == fer:
            k = (x.n, y.n)
            if k not in memo:
                memo[k] = two(sec, x, y)
            if memo[k]:
                tot += sign * memo[k] * wick(sec, rest[:n] + rest[n + 1 :], p, memo)
            if fer:
                sign = -sign
    return tot


def contour(sec, o, s, p, e, eps):
    def legs(st, side):
        def one(fer, part):
            out = []
            for at, (i, sg, m) in enumerate(part):
                own = (sg, -m) if side == "in" else (-sg, m)
                out.append(Leg(sec, side, fer, i, *own, eps, at))
            return out[::-1] if side == "out" else out  # from the outside in

        return one(False, st[0]), one(True, st[1])

    p = {k: float(v) for k, v in p.items()}
    bo, fo = legs(o, "out")
    bi, fi = legs(s, "in")
    memo, tot = {}, 0.0
    short = Point(True, 0, e, 1.0)
    for j in range(sec.n):
        for sg in (1, -1):
            jf, jb = Point(True, j, sg, 1 - eps), Point(False, j, -sg, 1 - eps)
            f = wick(sec, [*fo, short, jf, *fi], p, memo)
            if f:
                tot += eps * f * wick(sec, [*bo, jb, *bi], p, memo)
    return tot


def first(rng):
    worst, n, big = 0.0, 0, 0
    eps = F(1, 40)
    for turns, cls, top, _ in SECTORS:
        sec = Sector(turns, cls)
        levels = [(lv, st) for lv, st in sec.states(top).items() if lv >= U // 2]
        for _ in range(12):
            lev, sts = rng.choice(levels)
            e, p = rng.choice((1, -1)), flight(sec, lev)
            jo = Joining(sec, 9, lev, p, e)
            for _ in range(40):
                o, s = rng.choice(sts), rng.choice(sts)
                v = jo.element(dressed(sec, jo.r, "out", o, p), dressed(sec, jo.r, "in", s, p))
                if any(v):
                    break
            a = float(sum(c * eps**i for i, c in enumerate(v)))
            b = contour(sec, o, s, p, e, float(eps))
            worst = max(worst, abs(a - b))
            big += abs(a) > 1e-3
            n += 1
    print(f"contours at eps = {eps}: {n} elements, {big} larger than 0.001, worst difference "
          f"{worst:.1e} (the series is cut at eps^9)")
    return worst < 1e-9 and big > n // 2


# ---------- 2. unequal energy
def general(sec, mono, target, p, e):
    """First order at time 0, from level(mono) to target."""
    lev = sum(q[2] for part in mono for q in part)
    cut = max(lev, target) + 2 * U
    out = defaultdict(F)
    st = {mono: F(1)}

    def put(x, c=1):
        for k, v in x.items():
            out[k] += c * v

    for n in range(U, lev + 1, U):
        put(sec.act(("b", 0, e, lev - n - target), lop(sec, n, st, p, cut), p), F(U, n))
    for n in range(U, target + 1, U):
        put(lop(sec, -n, sec.act(("b", 0, e, lev - target + n), st, p), p, cut), -F(U, n))
    put(sec.act(("b", 0, e, lev - target), st, p), F(lev - target, U) + 1)
    for j in range(sec.n):
        for sg in (1, -1):
            for a in sec.modes("f", 0, e, -target, lev):
                for b in sec.modes("f", j, sg, -target, lev):
                    s, ops = sec.order(("f", 0, e, a), ("f", j, sg, b))
                    mid = sec.many(ops, {mono: F(s)}, p)
                    if mid:
                        put(sec.act(("b", j, -sg, lev - target - a - b), mid, p))
    if sec.cls == "R":
        # C3 is ordered on the surface; the order of whole modes differs by e/2
        put(sec.act(("b", 0, e, lev - target), st, p), -F(e, 2))
    return out


def second(rng):
    bad = n = non = 0
    for turns, cls, top, _ in SECTORS:
        sec = Sector(turns, cls)
        by = sec.states(top)
        for _ in range(300):
            l1 = rng.choice([x for x in by])
            l2 = rng.choice([x for x in by if (x - l1) % U == 0 and (x != l1 or len(by) < 3)]
                            or [l1])
            e = rng.choice((1, -1))
            p = {1: F(2), -1: F(3, 7)}
            o, s = rng.choice(by[l2]), rng.choice(by[l1])
            want = general(sec, s, l2, p, e).get(o, F(0)) * norm(o)
            jo = Joining(sec, 2, l2, p, e)
            v = jo.element(dressed(sec, jo.r, "out", o, p), dressed(sec, jo.r, "in", s, p))
            zero = sec.act(("b", 0, e, l1 - l2), {s: F(1)}, p).get(o, F(0)) * norm(o)
            bad += (v[0], v[1]) != (zero, want)
            n += 1
            non += want != 0
    print(f"unequal energy, time 0: {n} elements, {non} with first order, failures {bad}")
    return bad == 0 and non > 100


if __name__ == "__main__":
    assert H == 6
    rng = random.Random(28)
    a, b = first(rng), second(rng)
    print("PASS" if a and b else "FAIL")

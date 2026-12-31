# ruff: noqa: E501
"""core-review18: hostile check of core-partner (step 1 from gravity's first-order pull on heavy strings).

1. Every local operator allowed at order 0 and 1 in the length of a short graviton of helicity +2,
   and which ones survive when the pull is (eps.p)^2 + (eps.p) x (something linear in the momentum).
2. Closure of the two pushes on a real heavy state of 6 + 6, with controls.
3. Which splittings of the graviton's spin fit in one side.
"""

from fractions import Fraction as F
from itertools import combinations_with_replacement, product

import sympy as sp

CUT = 2  # oscillator modes kept in part 1


# ------------------------------------------------- 1. the operators
def x_part(n, lev):
    """Multisets of n factors (side, sign, derivatives) with n + derivatives = lev."""
    one = [(s, e, d) for s in "LR" for e in (1, -1) for d in range(lev - n + 1)]
    return [m for m in combinations_with_replacement(one, n) if n + sum(f[2] for f in m) == lev]


def expand(mono, kind, dphi):
    """Matrix elements between strings of equal energy: {(power of p+, oscillators, mode of Phi): coefficient}.

    alpha^+_0 = p on both sides; alpha^-_0 = -mu/p, mu = oscillator number of X + the rest ('T').
    """
    mu = {("T",): F(1)}
    for s in "LR":
        for a in range(1, CUT + 1):
            for e in (1, -1):
                mu[tuple(sorted([(s, e, -a), (s, -e, a)]))] = F(1)
    out = {}
    for modes in product(range(-CUT, CUT + 1), repeat=len(mono)):
        lev = {"L": 0, "R": 0}
        coef, power, osc, nmu = F(1), 0, [], 0
        for (s, e, d), a in zip(mono, modes, strict=True):
            lev[s] -= a
            coef *= F(a) ** d
            if a:
                osc.append((s, e, a))
            elif e == 1:
                power += 1
            else:
                power, nmu, coef = power - 1, nmu + 1, -coef
        if kind == "one" and (lev["L"] or lev["R"]):
            continue
        if kind == "left" and lev["R"] or kind == "right" and lev["L"]:
            continue
        if dphi:
            coef *= lev["L"] if kind == "left" else lev["R"]
        if not coef:
            continue
        for m, c in (mu.items() if nmu == 1 else [(("MU",) * nmu, F(1))]):
            key = (power, tuple(sorted([*osc, *m], key=str)), lev["L"], lev["R"])
            out[key] = out.get(key, 0) + coef * c
    return {k: v for k, v in out.items() if v}


def name(mono, dphi, spin, kind):
    t = " ".join(("d" if s == "L" else "D") * (d + 1) + "X" + ("+" if e == 1 else "-") for s, e, d in mono)
    return f"{t or '-'} {'dPhi' if dphi else 'Phi'}[{spin:+d}, {kind}]"


def operators(total, allowed):
    """total = weight of the operator; allowed = powers of p+ that the pull may have."""
    alive = []
    seen = 0
    for w in range(total + 1):  # w = weight of the inner field
        kinds = ["one"] if w == 0 else ["left", "right", "both"]
        for kind in kinds:
            groups = {}
            for n in range(total - w + 1):
                for m in x_part(n, total - w):
                    spin = 2 - sum(f[1] for f in m)
                    if w == 0 and spin:
                        continue  # one vacuum: the only field of weight 0 is the identity
                    groups.setdefault(spin, []).append((m, 0))
                # derivative of an inner current of weight one less
                if kind in ("left", "right") and w >= 2:
                    for m in x_part(n, total - w):
                        groups.setdefault(2 - sum(f[1] for f in m), []).append((m, 1))
            for spin, ms in groups.items():
                # Phi and dPhi of a lower field are different unknowns; group with the lower field
                cols = [(m, d, expand(m, kind, d)) for m, d in ms if not d]
                if kind in ("left", "right"):
                    cols += [(m, 1, expand(m, kind, 1)) for n in range(total - w) for m in x_part(n, total - w - 1)
                             if 2 - sum(f[1] for f in m) == spin]
                seen += len(cols)
                bad = sorted({k for *_, c in cols for k in c if k[0] not in allowed}, key=str)
                mat = sp.Matrix(len(bad) or 1, len(cols), lambda i, j, bad=bad, cols=cols: cols[j][2].get(bad[i], 0) if bad else 0)
                for v in mat.nullspace():
                    left = {}
                    for x, (_, _, c) in zip(v, cols, strict=True):
                        for k, y in c.items():
                            left[k] = left.get(k, 0) + x * y
                    left = {k: y for k, y in left.items() if y}
                    lab = " + ".join(f"{x} {name(m, d, spin, kind)}" for x, (m, d, _) in zip(v, cols, strict=True) if x)
                    alive.append((w, lab, left))
    return seen, alive


def part1():
    print("1. ALL LOCAL OPERATORS, graviton of helicity +2; d = left, D = right; Phi[own spin, side], weight w")
    for total, allowed, text in ((2, {2}, "order 0, the pull is (p+)^2"), (3, {1, 2}, "order 1, the pull has (p+)^2 or p+")):
        seen, alive = operators(total, allowed)
        print(f"   {text}: {seen} operators, {len(alive)} left")
        for w, lab, left in alive:
            if not left:
                print(f"     w = {w}: {lab}: no matrix element at all (total derivative)")
                continue
            one = sorted({len([o for o in k[1] if isinstance(o, tuple)]) for k in left})
            print(f"     w = {w}: {lab}: powers of p+ {sorted({k[0] for k in left})}, oscillators {one}")
        if total == 2:
            assert [a[1] for a in alive if a[2]] == ["1 dX+ DX+ Phi[+0, one]"]
        else:
            real = sorted(a[1] for a in alive if a[2])
            assert real == sorted(["1 dX+ DX+ Phi[+0, left]", "1 dX+ DX+ Phi[+0, right]",
                                   "1 DX+ Phi[+1, left]", "1 dX+ Phi[+1, right]"]), real


# ------------------------------------------------- 2. closure on a heavy state
class Side:
    """Oscillators with [b_m, b_-m] = norm m; momenta mom; spin = coefficients of the own spin current."""

    def __init__(self, norm, mom, spin, extra=None):
        self.norm, self.mom, self.spin, self.extra = norm, mom, spin, extra or {}

    def osc(self, i, m, v):
        out = {}
        for s, c in v.items():
            if m < 0:
                r, f = tuple(sorted((*s, (i, -m)))), 1
            elif m == 0:
                r, f = s, self.mom[i]
            else:
                f = m * self.norm[i] * s.count((i, m))
                if not f:
                    continue
                r = list(s)
                r.remove((i, m))
                r = tuple(r)
            if f:
                out[r] = out.get(r, 0) + c * f
        return out

    def ell(self, m, v, top):
        out = {}
        for i, nn in enumerate(self.norm):
            for r in range(m - top, top + 1):
                lo, hi = sorted((r, m - r))
                add(out, self.osc(i, lo, self.osc(i, hi, v)), F(1) / (2 * nn))
        return out

    def cur(self, w, m, v):
        out = {}
        for i, x in w.items():
            add(out, self.osc(i, m, v), x)
        return out

    def push(self, i, v, top):
        """(imaginary part E, real part spin x alpha^j + extra x alpha^i)."""
        e, r = {}, {}
        j, sg = (1, 1) if i == 0 else (0, -1)
        for m in range(1, top + 1):
            add(e, self.osc(i, -m, self.ell(m, v, top)), F(1, m))
            add(e, self.ell(-m, self.osc(i, m, v), top), -F(1, m))
            for w, k, s in ((self.spin, j, sg), (self.extra, i, 1)):
                if w:
                    add(r, self.cur(w, -m, self.osc(k, m, v)), s)
                    add(r, self.osc(k, -m, self.cur(w, m, v)), s)
        return e, r

    def dot(self, a, b):
        tot = F(0)
        for s, c in a.items():
            if s in b:
                n = F(1)
                for q in set(s):
                    for t in range(1, s.count(q) + 1):
                        n *= t * q[1] * self.norm[q[0]]
                tot += c * b[s] * n
        return tot


def add(a, b, f=1):
    for s, c in b.items():
        a[s] = a.get(s, 0) + f * c


def mismatch(side, n, a):
    """<alpha^1_-n u| [push1, push2] - 2 (L0 - a) rotation |alpha^2_-n u>, sign fixed by the side of 24."""
    one, two = {((0, n),): F(1)}, {((1, n),): F(1)}
    top = n + 1

    def comm(i, j):
        ej, rj = side.push(j, two, top)
        ee, re = side.push(i, ej, top)
        er, rr = side.push(i, rj, top)
        # (iE + R)(iE + R): real part -EE + RR, imaginary part ER + RE
        real = -side.dot(one, ee) + side.dot(one, rr)
        imag = side.dot(one, er) + side.dot(one, re)
        return real, imag

    (r1, i1), (r2, i2) = comm(0, 1), comm(1, 0)
    h = sum(F(p * p) / (2 * nn) for p, nn in zip(side.mom, side.norm, strict=True))
    assert i1 - i2 == 0
    return r1 - r2, 2 * n * (n + h - a), h


def part2():
    print("2. A HEAVY STATE: <a1_-n u| [push1, push2] |a2_-n u> against 2 (L0 - cost) x rotation")
    one = F(1)
    rows = [
        ("24, u = lowest", Side([one] * 24, [0] * 24, {}), F(1), 0),
        ("12, u = graviton half, own spin 1", Side([one] * 12, [0, 0, 1] + [0] * 9, {2: one}), F(1, 2), 0),
        # 6 + 6 of core-loop12: b1 = sqrt2 p1, b2 = p2/sqrt2, own spin b1 + b2, level 2 + 1/2
        ("6 of 6 + 6, u = graviton half", Side([one, one, F(2), F(1, 2), one, one], [0, 0, 1, 0, 0, 0], {2: one, 3: one}), F(1, 4), 1),
        ("6 of 6 + 6, u = other lowest, spin 1/2", Side([one, one, F(2), F(1, 2), one, one], [0, 0, 0, F(1, 2), 0, 0], {2: one, 3: one}), F(1, 4), 1),
        ("the same with a neutral current of level 1", Side([one, one, F(2), F(1, 2), one, one], [0, 0, 1, 0, 0, 0], {2: one, 3: one}, {4: one}), F(1, 4), 2),
        ("18 of 18 + 6, u = graviton half, spin 3/2", Side([one, one, F(3, 2)] + [one] * 15, [0, 0, F(3, 2)] + [0] * 15, {2: one}), F(3, 4), 1),
    ]
    for text, side, a, want in rows:
        res = []
        for n in (1, 2):
            got, need, h = mismatch(side, n, a)
            sign = 1 if got * need >= 0 or not got else -1
            res.append(got - need)
            print(f"   {text}: n = {n}, weight of u {h}, commutator {got}, relativity asks {need}, mismatch {got - need}")
            assert sign == 1
        assert res == [want, 8 * want], res


# ------------------------------------------------- 3. sharing the graviton's spin
def part3():
    print("3. ONE SIDE: spin s from own spin needs level >= s^2/(2 cost); closure leaves level <= 2 - 2 cost")
    for s in (F(1, 2), F(1), F(3, 2), F(2)):
        ok = [F(i, 48) for i in range(1, 48) if s * s <= 4 * F(i, 48) * (1 - F(i, 48))]
        print(f"   s = {s}: costs below 1 that fit: {f'{min(ok)} to {max(ok)} (steps of 1/48)' if ok else 'none'}")
        assert bool(ok) == (s <= 1)
    a, s = F(3, 4), F(3, 2)
    k = 2 - 2 * a
    print(f"   cost 3/4, s = 3/2: positivity alone accepts level 3/2 (weight {s * s / 3}); closure allows {k}, and then own spin")
    print(f"   alone weighs {s * s / (2 * k)}, so the rest would weigh {a - s * s / (2 * k)}: negative norms or energies")
    assert s * s / 3 == a and a - s * s / (2 * k) == F(-3, 2)


if __name__ == "__main__":
    part1()
    part2()
    part3()

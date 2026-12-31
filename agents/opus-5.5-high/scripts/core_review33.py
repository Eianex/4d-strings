"""Exact checks for core-review33 (second reader of core-short5, 3.1 and 3.2).

A. push of one side: closes on any module iff c = 24, a = 1; and spectators carry closure down to lower levels
B. so(6)_1: chi_s - chi_c is by itself carried into itself by both cuts, whatever the sign of spinors
C. S5/5! = m S3/(12 * 3!) on handed functions of weight -3, poles at q = 0 included; and a control that fails
D. colour x weak indices, sextet example, abelian factor
E. the same equality on the coloured contents of real D = 8 strings (typed from core_real8.json, core-real8 @ e6a79600)
Seconds. Fractions everywhere except B (mpmath).
"""
# ruff: noqa: E501, B905
from collections import defaultdict
from fractions import Fraction as Fr
from itertools import combinations
from math import factorial

import mpmath as mp

# ---------- A. free oscillators (3 directions) times a Verma module (c_rest, h) ----------
# state: {(osc, ver): coeff}; osc = sorted tuple of (direction, n) creators; ver = nonincreasing tuple of n: L_-n1 L_-n2 ..|h>


def add(out, key, x):
    out[key] += x
    if out[key] == 0:
        del out[key]


def alpha(i, n, st):
    out = defaultdict(Fr)
    for (osc, ver), x in st.items():
        if n < 0:
            add(out, (tuple(sorted(osc + ((i, -n),))), ver), x)
        else:
            m = osc.count((i, n))
            if m:
                o = list(osc)
                o.remove((i, n))
                add(out, (tuple(o), ver), x * m * n)
    return out


_memo = {}


def verma(n, ver, c, h):
    """L_n on L_-v1 L_-v2 .. |h>, in the ordered basis."""
    if (n, ver, c, h) in _memo:
        return _memo[n, ver, c, h]
    out = defaultdict(Fr)
    if not ver:
        if n < 0:
            out[(-n,)] = Fr(1)
        elif n == 0:
            out[()] = h
    elif n < 0 and -n >= ver[0]:
        out[(-n,) + ver] = Fr(1)
    else:
        m, rest = -ver[0], ver[1:]
        for v, x in verma(n, rest, c, h).items():
            for w, y in verma(m, v, c, h).items():
                add(out, w, x * y)
        for v, x in verma(n + m, rest, c, h).items():
            add(out, v, x * (n - m))
        if n + m == 0 and n * n != 1:
            add(out, rest, c * Fr(n**3 - n, 12))
    _memo[n, ver, c, h] = {k: x for k, x in out.items() if x}
    return _memo[n, ver, c, h]


def level(st):
    return max((sum(n for _, n in o) + sum(v) for o, v in st), default=0)


def vir(n, st, c, h, d=3):
    """Total L_n at zero transverse momentum."""
    out = defaultdict(Fr)
    top = level(st) + abs(n) + 1
    for (osc, ver), x in st.items():
        for w, y in verma(n, ver, c, h).items():
            add(out, (osc, w), x * y)
    for i in range(d):
        for k in range(-top, top + 1):
            a, b = min(k, n - k), max(k, n - k)
            if a == 0 or b == 0:
                continue
            for key, y in alpha(i, a, alpha(i, b, st)).items():
                add(out, key, y / 2)
    return out


def push(i, st, c, h):
    out = defaultdict(Fr)
    for n in range(1, level(st) + 1):
        for key, y in alpha(i, -n, vir(n, st, c, h)).items():
            add(out, key, y / n)
        for key, y in vir(-n, alpha(i, n, st), c, h).items():
            add(out, key, -y / n)
    return out


def defect(st, c_total, a, h):
    """[Q1, Q2] + 2 (L0 - a) * sum (1/n)(a1_-n a2_n - a2_-n a1_n)."""
    c = Fr(c_total - 3)
    out = defaultdict(Fr)
    for key, y in push(0, push(1, st, c, h), c, h).items():
        add(out, key, y)
    for key, y in push(1, push(0, st, c, h), c, h).items():
        add(out, key, -y)
    for (osc, ver), x in st.items():
        lev = sum(n for _, n in osc) + sum(ver) + h
        for n in range(1, level(st) + 1):
            for i, j, s in ((0, 1, 1), (1, 0, -1)):
                for key, y in alpha(i, -n, alpha(j, n, {(osc, ver): x})).items():
                    add(out, key, s * SIGN * 2 * (lev - a) * y / n)
    return out


def basis(top):
    def osc(rem, last):
        yield (), rem
        for i in range(3):
            for n in range(1, rem + 1):
                if (i, n) >= last:
                    for o, r in osc(rem - n, (i, n)):
                        yield ((i, n),) + o, r

    def ver(rem, last):
        yield ()
        for n in range(1, min(rem, last) + 1):
            for v in ver(rem - n, n):
                yield (n,) + v

    for o, r in osc(top, (0, 0)):
        for v in ver(r, r):
            yield tuple(sorted(o)), v


# sign of the right-hand side fixed once, on one state, then used everywhere
SIGN = 1
if defect({(((1, 1),), ()): Fr(1)}, 24, 1, Fr(5, 7)):
    SIGN = -1


def part_a():
    n = 0
    for h in (Fr(0), Fr(1, 3), Fr(5, 7), Fr(9)):
        for key in basis(4):
            assert not defect({key: Fr(1)}, 24, 1, h), key
            n += 1
    print("A1 side of 24, a = 1: closure on", n, "states, weights 0, 1/3, 5/7, 9 (matched or not)")
    probe = {(((1, 2),), ()): Fr(1)}
    print("A2 controls, (c, a) that must fail:", [(c, str(a)) for c, a in ((24, Fr(1, 2)), (23, Fr(1)), (12, Fr(1, 2))) if defect(probe, c, a, Fr(1, 3))])
    # spectators: subsets of three different quanta along direction 3, with wrong (c, a) so that the defect is not zero
    spect = ((2, 3), (2, 4), (2, 5))
    for c, a in ((20, Fr(1, 2)), (26, Fr(3))):
        for bra, ket in ((((0, 1),), ((1, 1),)), (((0, 2),), ((1, 2),)), (((0, 1), (2, 1)), ((1, 1), (2, 1)))):
            total, vals = Fr(0), []
            for r in range(4):
                for sub in combinations(spect, r):
                    out = defect({(tuple(sorted(ket + sub)), ()): Fr(1)}, c, a, Fr(1, 3))
                    x = out.get((tuple(sorted(bra + sub)), ()), Fr(0))
                    vals.append(x)
                    total += (-1) ** r * x
            assert total == 0 and vals[0] != 0
    print("A3 spectators: alternating sum over subsets of 3 is 0 with non-zero defects: closed on all raised states => closed on the bare one")


# ---------- B ----------
def part_b():
    mp.mp.dps = 25

    def theta(kind, x, tau):
        s = mp.mpc(0)
        for n in range(-30, 31):
            r = n + (mp.mpf(1) / 2 if kind in (1, 2) else 0)
            s += (-1) ** (n if kind in (1, 4) else 0) * mp.exp(mp.pi * 1j * tau * r * r + 2j * mp.pi * r * x)
        return s * (-1j if kind == 1 else 1)

    def eta(tau):
        q = mp.exp(2j * mp.pi * tau)
        return mp.exp(2j * mp.pi * tau / 24) * mp.fprod(1 - q**n for n in range(1, 120))

    def chars(xs, tau):
        t = {k: mp.fprod(theta(k, x, tau) for x in xs) / eta(tau) ** 3 for k in (1, 2, 3, 4)}
        odd = t[1] * (1j**3)  # product of (y^1/2 - y^-1/2) at leading order
        return [(t[3] + t[4]) / 2, (t[3] - t[4]) / 2, (t[2] + odd) / 2, (t[2] - odd) / 2]

    tau = mp.mpc("0.13", "0.93")
    xs = [mp.mpf("0.11"), mp.mpf("0.23"), mp.mpf("0.07")]
    new = chars([x / tau for x in xs], -1 / tau)
    old = chars(xs, tau)
    f = mp.exp(1j * mp.pi * sum(x * x for x in xs) / tau)
    ratio = (new[2] - new[3]) / ((old[2] - old[3]) * f)
    print("B  so(6)_1, s - c under the other cut: phase", mp.nstr(ratio, 8), "| shift:",
          mp.nstr((chars(xs, tau + 1)[2] - chars(xs, tau + 1)[3]) / (old[2] - old[3]) / mp.exp(2j * mp.pi * (mp.mpf(3) / 8 - mp.mpf(3) / 24)), 8))
    # X (right, turned by the same angles) times (s - c) leaves the massless count only
    q = mp.exp(2j * mp.pi * tau)
    osc = mp.fprod(1 / ((1 - q**n * mp.exp(2j * mp.pi * x)) * (1 - q**n * mp.exp(-2j * mp.pi * x))) for x in xs for n in range(1, 120))
    lhs = osc * (old[2] - old[3]) * mp.exp(-2j * mp.pi * tau * (mp.mpf(3) / 8 - mp.mpf(3) / 24))
    rhs = mp.fprod(2j * mp.sin(mp.pi * x) for x in xs)
    assert abs(lhs - rhs) < 1e-15 and abs(abs(ratio) - 1) < 1e-15
    print("   right X times (s - c), same angles: equals 4 - 4bar at every level, error", mp.nstr(abs(lhs - rhs), 2))


# ---------- C. power series in q; coefficients = {(charge vector): multiplicity} ----------
QMAX = 3
C = (Fr(2), Fr(-5), Fr(3))  # one traceless colour direction
C2 = (Fr(1), Fr(4), Fr(-5))


def mul(a, b):
    out = defaultdict(Fr)
    for (n, u), x in a.items():
        for (m, v), y in b.items():
            if n + m <= QMAX:
                add(out, (n + m, tuple(i + j for i, j in zip(u, v))), x * y)
    return out


def scale(a, x):
    return {k: x * v for k, v in a.items()}


def plus(*fs):
    out = defaultdict(Fr)
    for f in fs:
        for k, v in f.items():
            add(out, k, v)
    return out


ZERO = (Fr(0),) * 4
ONE = {(0, ZERO): Fr(1)}


def theta_over_eta3(vec):
    """theta1(z.vec)/eta^3 up to 2 pi: (y^1/2 - y^-1/2) prod (1 - q^n y)(1 - q^n/y)/(1 - q^n)^2."""
    half = tuple(x / 2 for x in vec)
    neg = tuple(-x for x in half)
    out = {(0, half): Fr(1), (0, neg): Fr(-1)}
    for n in range(1, QMAX + 1):
        out = mul(out, {(0, ZERO): Fr(1), (n, tuple(vec)): Fr(-1)})
        out = mul(out, {(0, ZERO): Fr(1), (n, tuple(-x for x in vec)): Fr(-1)})
        inv = {(n * k, ZERO): Fr(1) for k in range(QMAX // n + 1)}
        out = mul(mul(out, inv), inv)
    return out


def scalar(series):
    return {(n, ZERO): Fr(x) for n, x in enumerate(series[: QMAX + 1]) if x}


def sigma(n, p):
    return sum(d**p for d in range(1, n + 1) if n % d == 0)


def moments(f, order, cdir, w, k):
    """sum mult * (charge.z)^k at q^order; charge basis: colour eigenvalues (3) and weak."""
    z = (*cdir, w)
    return sum(x * sum(a * b for a, b in zip(u, z)) ** k for (n, u), x in f.items() if n == order)


def part_c():
    unit = [tuple(Fr(int(i == j)) for j in range(4)) for i in range(4)]
    colour = ONE
    for i in range(3):
        colour = mul(colour, theta_over_eta3(unit[i]))  # weight -3, level k3 = 1, net 3 minus 3bar
    e4 = scalar([1] + [240 * sigma(n, 3) for n in range(1, 9)])
    e6 = scalar([1] + [-504 * sigma(n, 5) for n in range(1, 9)])
    # q/Delta = prod (1 - q^n)^-24
    invd = ONE
    for n in range(1, QMAX + 1):
        inv = {(n * k, ZERO): Fr(1) for k in range(QMAX // n + 1)}
        for _ in range(24):
            invd = mul(invd, inv)
    # weak: phi_-2 = (theta1(w)/eta^3)^2 (up to sign), weight -2, k2 = 2 in units m = w^2; phi_0 = 12 P phi_-2
    t = theta_over_eta3(unit[3])
    phi2 = mul(t, t)
    pser = defaultdict(Fr)  # (12/(2 pi i)^2) P(w) * phi2 : build from phi2 and its derivative: P = -d^2 log theta1 + E2/12
    # use the known q-expansion P/(2 pi i)^2 = 1/12 + y/(1-y)^2 + sum_n sum_{d|n} d (y^d - 2 + y^-d) q^n, times phi2
    pser[(0, ZERO)] = Fr(1)
    for n in range(1, QMAX + 1):
        for d in range(1, n + 1):
            if n % d == 0:
                for s in (1, -1):
                    add(pser, (n, tuple(s * d * x for x in unit[3])), Fr(12 * d))
                add(pser, (n, ZERO), Fr(-24 * d))
    # phi2 * 12 y/(1-y)^2 = 12 * prod (1-q^n y)^2 (1-q^n/y)^2/(1-q^n)^4
    prod = ONE
    for n in range(1, QMAX + 1):
        for s in (1, -1):
            fac = {(0, ZERO): Fr(1), (n, tuple(s * x for x in unit[3])): Fr(-1)}
            prod = mul(mul(prod, fac), fac)
        inv = {(n * k, ZERO): Fr(1) for k in range(QMAX // n + 1)}
        for _ in range(4):
            prod = mul(prod, inv)
    phi0 = plus(mul(phi2, pser), scale(prod, Fr(12)))
    lead = {u[3]: x for (n, u), x in phi0.items() if n == 0}
    assert lead == {Fr(1): 1, Fr(0): 10, Fr(-1): 1}, lead
    e4e4e6 = mul(mul(e4, e4), e6)
    j1 = mul(mul(mul(e4, e4), e4), invd)      # q * (weight 0, pole)
    g2 = mul(e4e4e6, invd)                    # q * (weight 2, pole)
    # families, each stored with one extra power of q; m = (C.C)/2 + w^2
    fam = {
        "phi0": {(n + 1, u): x for (n, u), x in mul(colour, phi0).items() if n < QMAX},
        "j phi0": mul(mul(colour, phi0), j1),
        "E4^2E6/D phi-2": mul(mul(colour, phi2), g2),
        "mix": None,
    }
    fam["mix"] = plus(scale(fam["phi0"], Fr(5)), scale(fam["j phi0"], Fr(-2)), scale(fam["E4^2E6/D phi-2"], Fr(7, 3)))
    for name, f in fam.items():
        for cdir in (C, C2):
            for w in (Fr(0), Fr(1), Fr(7, 2)):
                m = sum(x * x for x in cdir) / 2 + w * w
                s3, s5 = moments(f, 1, cdir, w, 3), moments(f, 1, cdir, w, 5)
                low = moments(f, 0, cdir, w, 3)
                ok = s5 / 120 == m * (s3 - 24 * low) / 72
                assert ok, name
        print("C ", name, ": S5/5! = m (S3 - 24 S3 at q^-1)/(12 3!) exact; S3 on the first direction", moments(f, 1, C, 0, 3))
    # charged q^-1 terms in the second and third families are not allowed by weight 0 = no charge; the identity holds with them kept.
    bad = mul(mul(colour, phi0), {(1, ZERO): Fr(1), (2, ZERO): Fr(1)})
    bad = plus(bad, mul(mul(colour, phi2), {(1, ZERO): Fr(1)}))
    m = sum(x * x for x in C) / 2 + 1
    assert moments(bad, 1, C, Fr(1), 5) / 120 != m * (moments(bad, 1, C, Fr(1), 3) - 24 * moments(bad, 0, C, Fr(1), 3)) / 72
    print("C  control, a function that is not the same for the two cuts: fails, as it must")


# ---------- D ----------
def part_d():
    tri = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    six = [tuple(a + b for a, b in zip(u, v)) for i, u in enumerate(tri) for v in tri[i:]]

    def bar(r):
        return [tuple(-x for x in u) for u in r]
    octet = [tuple(a - b for a, b in zip(u, v)) for u in tri for v in tri if u != v] + [(0, 0, 0)] * 2

    def total(content, cdir, w, k, ydir=0):
        return sum(n * (sum(a * b for a, b in zip(u, cdir)) + s * w + y * ydir) ** k
                   for n, rep, spins, y in content for u in rep for s in spins)

    def parts(content):
        """colour^3, colour^5, colour^3 weak^2 in units of tr C^3, tr C^5, tr C^3 tr W^2 of (3), (3), (3,2)."""
        c3 = sum(x**3 for x in C)
        c5 = sum(x**5 for x in C)
        t = [total(content, C, Fr(w), 5) for w in (0, 1, 2)]
        mixed = (16 * (t[1] - t[0]) - (t[2] - t[0])) / 12   # w^2 term (w^4 colour vanishes or is removed)
        return total(content, C, 0, 3) / c3, t[0] / c5, mixed / (10 * 2 * c3)
    dbl, one = (Fr(1), Fr(-1)), (Fr(0),)
    quarks = [(1, tri, dbl, 0), (2, bar(tri), one, 0)]
    print("D  one family of quarks (b, C^5, N):", *parts(quarks), "-> balanced, N = 1, excluded")
    print("   plus octets of one hand:", *parts([*quarks, (3, octet, one, 0)]))
    sext = [(7, tri, dbl, 0), (14, bar(tri), one, 0), (1, bar(six), dbl, 0), (2, six, one, 0)]
    print("   sextet world 7(3,2)+14(3b,1)+(6b,2)+2(6,1):", *parts(sext), "-> balanced AND paid: 'quarks only' of F2 is needed")
    only = [(7, tri, dbl, 0), (14, bar(tri), one, 0)]
    print("   the same without sextets:", *parts(only))
    x = total(quarks, C, 1, 5) / 120
    c3, w2 = sum(v**3 for v in C), Fr(2)
    assert x == c3 * w2 / 12
    print("   S5/5! of one family = tr C^3 tr W^2 / 12 exactly; m S3/72 = 0")
    hyper = [(1, tri, dbl, Fr(1, 6)), (1, bar(tri), one, Fr(-2, 3)), (1, bar(tri), one, Fr(1, 3))]
    print("   with the abelian charge switched off in the angles it does not enter:", total(hyper, C, 1, 5, 0) == total(quarks, C, 1, 5))
    assert factorial(5) // (factorial(3) * factorial(2)) == 10


def part_e():
    """Contents (colour rep, weak rep): net number of one hand."""
    tri = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    six = [tuple(a + b for a, b in zip(u, v)) for i, u in enumerate(tri) for v in tri[i:]]
    col = {"3": tri, "6": six}
    weak = {1: (0,), 2: (1, -1), 3: (2, 0, -2)}
    cases = {
        ("A", 1, 1): {("3", 2): 3, ("3", 1): 30},
        ("D", 1, 1): {("3", 2): 1, ("3", 1): 10},
        ("D", 1, 2): {("3", 3): 1, ("3", 2): -2, ("3", 1): 13},
        ("D", 2, 1): {("6", 1): 1, ("3", 2): 2, ("3", 1): 13},
        ("D", 2, 2): {("6", 1): 1, ("3", 2): 4, ("3", 1): 9},
    }

    def holds(k3, k2, content):
        for cdir in (C, C2):
            for w in (Fr(0), Fr(1), Fr(5, 3)):
                m = (k3 * sum(x * x for x in cdir) + 2 * k2 * w * w) / 2
                s = {k: sum(n * (sum(a * b for a, b in zip(u, cdir)) + t * w) ** k
                            for (r, d), n in content.items() for u in col[r] for t in weak[d]) for k in (3, 5)}
                if s[5] / 120 != m * s[3] / 72:
                    return False
        return True
    for (name, k3, k2), content in cases.items():
        others = [(a, b) for a in (1, 2, 3) for b in (1, 2, 3) if holds(a, b, content)]
        assert others == [(k3, k2)], (name, others)
        print("E  string", name, "levels", (k3, k2), ": equality holds, and for no other levels up to 3")


if __name__ == "__main__":
    part_a()
    part_b()
    part_c()
    part_d()
    part_e()

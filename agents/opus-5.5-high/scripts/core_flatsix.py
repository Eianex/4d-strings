"""core-flatsix: one-loop zero term by term -> supercharge -> whole charge -> price 1/6.

A. net count at left energy -1, right energy 0, for strings B, R9591, M50 and a supersymmetric turn.
B. constants of the four-point function of the inner half-spin field.
C. masses and prices: which charges a massless particle can have.
D. 'each term', 'each particle level' and 'the total' are three different conditions (J function).
E. powers of ten of the measured flatness, and times. Orders of magnitude, no new vacuum energy.
"""

import cmath
import itertools
import math
from fractions import Fraction as Fr

import numpy as np


def group(gens):
    out, todo = {}, [np.eye(4, dtype=complex)]
    while todo:
        m = todo.pop()
        big = np.round(m.ravel() * 1000)
        key = tuple(big.real.astype(int)) + tuple(big.imag.astype(int))
        if key not in out:
            out[key] = m
            todo += [m @ g for g in gens]
    return list(out.values())


def spin6():
    """Products of gamma matrices of six directions on one chirality (four components)."""
    s = [np.array(m, dtype=complex) for m in ([[0, 1], [1, 0]], [[0, -1j], [1j, 0]],
                                              [[1, 0], [0, -1]])]
    one = np.eye(2)
    gam = []
    for k in range(3):
        for a in (0, 1):
            m = np.eye(1)
            for j in range(3):
                m = np.kron(m, s[2] if j < k else s[a] if j == k else one)
            gam.append(m)
    chi = np.eye(8)
    for g in gam:
        chi = chi @ g
    val, vec = np.linalg.eig(chi)
    up = np.linalg.qr(vec[:, np.isclose(val, val[0])])[0]

    def even(*idx):
        m = np.eye(8)
        for i in idx:
            m = m @ gam[i - 1]
        return up.conj().T @ m @ up

    return even


def part_a():
    print("A. net number at (left -1, right 0) = 2 + n - 2N; zero is needed for 'each term zero'")
    even, w = spin6(), cmath.exp(2j * math.pi / 3)
    cases = {
        "B": [even(1, 2, 3, 4), even(3, 4, 5, 6), even(2, 4), even(4, 6)],
        "R9591, half turn of three planes": [np.diag([1j**3, 1j**-1, 1j**-1, 1j**-1])],
        "M50, sign x third": [-np.eye(4), np.diag([1, w, w, w])],
        "third alone": [np.diag([1, w, w, w])],
        "no turn": [np.eye(4)],
    }
    want = {"B": (0, 0), "R9591, half turn of three planes": (0, 0), "M50, sign x third": (0, 0),
            "third alone": (1, 0), "no turn": (4, 6)}
    for name, gens in cases.items():
        g = group([np.array(m, dtype=complex) for m in gens])
        four = sum(np.trace(m) for m in g) / len(g)
        six = sum((np.trace(m) ** 2 - np.trace(m @ m)) / 2 for m in g) / len(g)
        big_n, n = round(four.real), round(six.real)
        assert abs(four - big_n) < 1e-9 and abs(six - n) < 1e-9 and (big_n, n) == want[name]
        print(f"  {name:34s} operations on spinors {len(g):3d}  N {big_n}  n {n}"
              f"  net {2 + n - 2 * big_n}")


def part_b():
    print("B. (S S+ S S+) = [x (1-x)]^(-3/4) (1 + r x); r = 0 or -2 from the two equal limits")
    for r in (0, -2):
        square = Fr(3, 4) + r  # coefficient of x: squared charge of S under a unit current
        print(f"  r {r:2d}: value at x = 1 is {1 + r:2d}; squared charge {square}; "
              + ("allowed" if square >= 0 else "negative norm, excluded"))
    square = Fr(3, 4)
    assert square / 2 == Fr(3, 8)
    print(f"  weight carried by the charge {square / 2} = all of 3/8;"
          f" level if S has charge 3/2: {Fr(9, 4) / square}")
    # covariant exponents of (Q Qbar Q Qbar): matter spinor 1/2 for equal hands, ghost -1/4, inner
    near = Fr(0) - Fr(1, 4) - Fr(3, 4)
    far = Fr(-1, 2) - Fr(1, 4) + Fr(3, 4)
    assert (near, far) == (-1, 0)
    print(f"  exponents of the whole current: opposite hands {near}, equal hands {far} (whole)")


def part_c():
    print("C. price q^2/6, out of the 1/2 of a massless particle")
    half = Fr(1, 2)
    spin0 = [q for q in range(-9, 10) if q % 2 and Fr(q * q, 6) <= half]
    spin1 = [q for q in range(-9, 10) if q % 2 == 0 and Fr(q * q, 6) <= 0]
    ramond = [Fr(k, 2) for k in range(-9, 10, 2) if Fr(k * k, 24) <= Fr(3, 8)]
    print(f"  forces: q in {spin1}, price 0;  spin 0: q in {spin0}, price {Fr(1, 6)}")
    for q in ramond:
        print(f"  spin 1/2, inner charge {str(q):>4s}: 1/8 + q^2/6 = {Fr(1, 8) + q * q / 6}"
              + ("  (partner of a force: real)" if abs(q) == Fr(3, 2) else "  (matter)"))
    assert spin0 == [-1, 1] and spin1 == [0] and len(ramond) == 4
    a, b = Fr(1, 24), Fr(1, 48)
    assert 24 * a == 1 and 8 * (a + b) == half and half - Fr(1, 3) == Fr(1, 6)
    print("  24/24 = 1;  8 x (1/24 + 1/48) = 1/2;  1/2 - 1/3 = 1/6")


def part_d():
    print("D. Z = J + c, with J = 1/q + 196884 q + ...: no particle level in J, yet J is not zero")
    t, wt = np.polynomial.legendre.leggauss(80)
    sig = lambda n, k: sum(d**k for d in range(1, n + 1) if n % d == 0)  # noqa: E731

    def jay(tau):
        q = np.exp(2j * np.pi * tau)
        e4 = 1 + 240 * sum(sig(n, 3) * q**n for n in range(1, 40))
        disc = q * np.prod([(1 - q**n) ** 24 for n in range(1, 40)], axis=0)
        return e4**3 / disc - 744

    total = area = 0
    for x, wx in zip(t / 2, wt / 2, strict=True):
        lo = math.sqrt(1 - x * x)
        # below tau_2 = 1 numerically; above it every power of q integrates to zero over tau_1
        y, wy = lo + (1 - lo) * (t + 1) / 2, wt * (1 - lo) / 2
        total += wx * np.sum(wy * jay(x + 1j * y) / y**2)
        area += wx * (np.sum(wy / y**2) + 1)
    print(f"  integral of J {total.real:.9f} = -8 pi {-8 * math.pi:.9f}; of 1: {area:.9f} = pi/3")
    assert abs(total + 8 * math.pi) < 1e-7 and abs(area - math.pi / 3) < 1e-9
    print("  so J: every particle level balanced, total not zero;  J + 24: total zero, terms not")


def part_e():
    print("E. orders of magnitude (GeV)")
    planck, hbar = 2.435e18, 6.582e-25
    string = math.sqrt(4 * math.pi / 25) / 2 * planck  # M_s = g M_P / 2, 1/alpha = 25
    seen = (2.24e-12) ** 4
    full = math.log10(string**4 / seen)
    print(f"  string mass {string:.1e}; measured energy {seen:.1e} GeV^4; powers of ten {full:.0f}")
    for mass, power in itertools.product((3e3, 1.5e8), (4, 2)):
        v = mass**power * string ** (4 - power)
        done = math.log10(string**4 / v)
        print(f"  partners at {mass:.1e}, V = m^{power} M_s^{4 - power}: explained {done:4.0f},"
              f" left {full - done:4.0f}")
    for name, v in (("M50, 0.116 M_s^4", 0.116 * string**4), ("partners 3 TeV, m^4", 3e3**4),
                    ("partners 1.5e8, m^4", 1.5e8**4)):
        print(f"  time 1/H for {name:22s}: {hbar * planck / math.sqrt(v / 3):.0e} s")
    lim = (3 * (hbar / 1e-6 * planck) ** 2) ** 0.25
    print(f"  1/H = one microsecond needs V^(1/4) = {lim:.1f} GeV")
    print(f"  free running of the strength: 1/g^2 grows as t^{2 / math.sqrt(3):.2f} alone,"
          " as t with radiation")


if __name__ == "__main__":
    part_a()
    part_b()
    part_c()
    part_d()
    part_e()

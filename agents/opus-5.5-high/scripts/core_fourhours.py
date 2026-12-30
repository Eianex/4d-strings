# ruff: noqa: E501, E741
"""core-fourhours: does observation choose a clock of three or of four hours? (report core-fourhours.md)

  masses   hours of one family allowed by the quark and lepton masses, with one Higgs, under rules added one at a time
  left     what is left of a clock shared by all matter once Hu and Hd are both on
  anomaly  conditions on the number of fermions for a shared clock of three and of four
  turns    phases of a turn on the four right-moving spinors of one hand: which turns give a clock of the hand
  labels   two-part of the labels N*/N for a turn (1,1,-2)/6 (left shift of order six) and for a shift of order four
Exact arithmetic, a few seconds. Run: python agents/opus-5.5-high/scripts/core_fourhours.py [command...]
"""
import random
import sys
from fractions import Fraction as F
from itertools import product
from math import gcd


def masses():
    """left-handed fields q, u^c, d^c, l, e^c and one doublet h: q+u+h = q+d-h = l+e-h = 0"""
    print("clock | A: every x != -x | B: A and Higgs != 0 | C: B and all matter alike | B and weak instantons, 3(3q+l) = 0 | of those, alike")
    for shape in ((2,), (3,), (4,), (5,), (6,), (8,), (3, 3)):
        G = list(product(*map(range, shape)))

        def comb(*t, m=shape):
            return tuple(sum(c * x[i] for c, x in t) % n for i, n in enumerate(m))
        zero = comb()
        a = []
        for q, l, h in product(G, repeat=3):
            s = (q, comb((-1, q), (-1, h)), comb((-1, q), (1, h)), l, comb((-1, l), (1, h)))
            if all(comb((2, x)) != zero for x in s):
                a.append((s, h))
        b = [t for t in a if t[1] != zero]
        w = [t for t in b if comb((9, t[0][0]), (3, t[0][3])) == zero]
        print(" x ".join(map(str, shape)), "|", len(a), "|", len(b), "|", sum(len(set(s)) == 1 for s, _ in b), "|", len(w), "|", sum(len(set(s)) == 1 for s, _ in w))
        if shape in ((3,), (4,)):
            for s, h in a:
                print("    q,u^c,d^c,l,e^c =", *(x[0] for x in s), " Higgs", h[0])


def left():
    """matter at x = 1 of n hours, Hu = Hd = -2: the element k survives (up to a hypercharge rotation) iff 4k = 0 mod n"""
    for n in range(2, 25):
        k = [k for k in range(n) if 4 * k % n == 0]
        assert len(k) == gcd(4, n)
        if n in (3, 4, 5, 6, 8, 9, 12):
            print(f"clock of {n}: hours left on matter {len(k)}; HuHd allowed {4 % n == 0}, (HuHd)^2 allowed {8 % n == 0}")


def anomaly():
    """arXiv:1808.00009 (4.10) and section 4.3: net number 0 mod 9 for three hours, 0 mod 16 for four hours whose square is the sign"""
    print("three hours, N families of 15 plus k neutral partners in all:")
    for N in range(1, 7):
        ks = [k for k in range(10) if (15 * N + k) % 9 == 0]
        print(f"  N = {N}: colour and weak 4N = 0 mod 3: {4 * N % 3 == 0}; 15N + k = 0 mod 9 for k = {ks}")
    print("four hours, N = 3: 45 + k = 0 mod 16 for k =", [k for k in range(20) if (45 + k) % 16 == 0])


def hand(t):
    """phases (in turns, modulo 1) of the four spinors of one hand under the turn t of the three planes"""
    return [sum((a * b for a, b in zip(s, t, strict=True)), F(0)) / 2 % 1 for s in ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))]


def turns():
    alike = {tuple(x % 1 for x in t) for d in range(1, 13) for t in product([F(a, d) for a in range(d)], repeat=3) if len(set(hand(t))) == 1}
    print("turns with the same phase on the four spinors of one hand (denominators up to 12):", [tuple(map(str, t)) for t in sorted(alike)])
    assert alike == {(F(0),) * 3, (F(1, 2),) * 3}
    h = F(1, 2)
    for name, t in (("half turn of three planes", (h, h, h)), ("(1,1,-2)/6", (F(1, 6), F(1, 6), F(-1, 3))), ("  its cube", (h, h, F(-1))), ("  its square", (F(1, 3), F(1, 3), F(-2, 3))),
                    ("(1,1,-2)/4", (F(1, 4), F(1, 4), -h)), ("half turn and third together", (F(5, 6), F(5, 6), h - F(2, 3)))):
        ph = hand(t)
        n = max(x.denominator for x in ph)
        print(f"{name}: one hand {[str(x) for x in ph]}, other hand {[str(-x % 1) for x in ph]}, order on spinors {n}, keeps a supercharge {F(0) in ph}")
    bad = 0
    for d in range(1, 13):
        for a, b in product(range(d), repeat=2):
            t = (F(a, d), F(b, d), F(-a - b, d))
            bad += any(all((k * x - h).denominator == 1 for x in t) for k in range(1, 2 * d))
    print("supersymmetric turns (denominators up to 12) with a power that is a half turn of the three planes:", bad)
    assert bad == 0
    e = [-F(1, 8) + x / 2 for x in (F(0), h, h, h)]
    print("NS energy with the three planes at a half turn:", " + ".join(map(str, e)), "=", sum(e), "; one plane at 1/2: bosons 2 x 1/48, fermions 2 x 1/24")
    assert e[1] == 2 * F(1, 48) + 2 * F(1, 24)


def e8():
    """simple roots of E8 in the usual coordinates"""
    r = [[F(0)] * 8 for _ in range(8)]
    for i in range(6):
        r[i][i], r[i][i + 1] = F(1), F(-1)
    r[6][5] = r[6][6] = F(1)
    r[7] = [F(-1, 2)] * 8
    return r


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def labels():
    """N0 is unimodular at 2 (|det(1-w)| = 1 x 1 x 3 on the right). E8 stands for it. N = {p : p.V integer}, N* = N0 + Z V: order of V in N*/N"""
    B = e8()
    det_right = {"(1,1,-2)/6": 1 * 1 * 3, "half turn of three planes": 4 ** 3, "(1,1,1)/3": 3 ** 3}
    print("classes before the shift divide", det_right)
    rng = random.Random(1)
    for n in (6, 4):
        orders = {}
        for _ in range(3000):
            v = [F(0)] * 8
            for b in B:
                c = rng.randrange(n)
                v = [x + F(c, n) * y for x, y in zip(v, b, strict=True)]
            k = 1
            while not (all((k * dot(v, b)).denominator == 1 for b in B) and (k * dot(v, v)).denominator == 1):
                k += 1
            orders[k] = orders.get(k, 0) + 1
        two = sorted({k & -k for k in orders})
        print(f"shifts of order {n}, 3000 draws: orders of the class of V {dict(sorted(orders.items()))}; parts of two {two}")
        assert n != 6 or max(two) <= 2
    v = [F(1, 2)] * 3 + [F(0)] * 5
    k = next(k for k in range(1, 40) if all((k * dot(v, b)).denominator == 1 for b in B) and (k * dot(v, v)).denominator == 1)
    print("V = (1,1,1,0,0,0,0,0)/2, SO(10) x SU(4): order of the class of V", k)


if __name__ == "__main__":
    CMDS = {f.__name__: f for f in (masses, left, anomaly, turns, labels)}
    for c in sys.argv[1:] or CMDS:
        print("==", c)
        CMDS[c]()

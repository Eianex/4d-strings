# ruff: noqa: E501, E741
"""core-clocks: is '26 -> 10 -> 4' the smallest new distinction at each step? (report core-clocks.md)

  block   3 k_Y = 12 n - 7 for whole free charges: prime to 2 and to 3, so no clock made of twos and threes lies inside our charges
  hours   conserved hours of one family and the Higgs in a finite clock, under the rules of a string with unturned left side
  half    one half turn of the three right planes with SO(10) x SU(4) in E8: the hours of the 16 right states and of the 248
  halves  two commuting half turns (the known NAHE string, program of R1110): hours of the quark doublets' 16, and the undone string
  ways    ways of closing for each clock, ceiling 24 / ways, and what three turned planes leave
Exact arithmetic. Run: PYTHONPATH=src python agents/opus-5.5-high/scripts/core_clocks.py [command...]
"""
import sys
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd


def block():
    dets = [12 * n - 7 for n in range(1, 2000)]
    assert all(d % 2 and d % 3 for d in dets)
    print("block of colour, weak and Y: determinants", dets[:6], "... all prime to 6")
    for n in (1, 2, 3):
        k = F(12 * n - 7, 3)
        w = {f: c + s + F(y) ** 2 * 2 / k for f, c, s, y in (("Q", F(2, 3), F(1, 2), F(1, 6)), ("u", F(2, 3), 0, F(2, 3)), ("d", F(2, 3), 0, F(1, 3)), ("L", 0, F(1, 2), F(1, 2)), ("e", 0, 0, F(1)))}
        assert max(w.values()) < 2
        print(f"  k_Y = {k}: length squared used by our charges, out of the 2 of a massless state:", {f: str(x) for f, x in w.items()})


def hours():
    """q+u+h = 0, q+d-h = 0, l+e-h = 0 (one Higgs); no class 0; every handed class differs from its opposite"""
    for shape in ((2,), (3,), (4,), (5,), (6,), (2, 2), (2, 2, 2), (7,), (8,), (2, 4), (9,), (3, 3)):
        G = list(product(*map(range, shape)))

        def comb(*t, m=shape):
            return tuple(sum(c * x[i] for c, x in t) % n for i, n in enumerate(m))
        zero = comb()
        own = {x for x in G if comb((2, x)) == zero}
        hand = [x for x in G if x not in own]
        sols, uniform, two = [], 0, 0
        for h in G:
            if h == zero:
                continue
            for q in hand:
                u, d = comb((-1, q), (-1, h)), comb((-1, q), (1, h))
                if u in own or d in own:
                    continue
                for l in hand:
                    e = comb((-1, l), (1, h))
                    if e not in own:
                        sols.append((q, u, d, l, e, h))
                        uniform += len({q, u, d, l, e}) == 1
        for x in hand:                      # all matter in one class x, Hu = Hd = -2x; the hours survive both masses iff Hu + Hd = -4x = 0
            two += comb((4, x)) == zero
        major = sum(comb((2, s[3]), (2, s[5])) == zero for s in sols)
        proton = sum(comb((3, s[0]), (1, s[3])) == zero for s in sols)
        print(f"clock {shape}: hours able to tell a hand {len(hand)} | solutions with one Higgs {len(sols)}, all matter alike {uniform} | uniform clocks that survive up and down masses {two} | LLHH allowed in {major}, QQQL in {proton}")
        if shape in ((4,), (6,)):
            print("    (q,u,d,l,e,h):", [tuple(x[0] for x in s) for s in sols])


def half():
    right = Counter()
    for i in range(4):
        right["boson", 0 if i == 0 else 2] += 2                      # spacetime plane still, inner planes turned by half
    for s in product((1, -1), repeat=4):
        if s.count(-1) % 2 == 0:
            right[f"fermion, hand {s[0]:+d}", sum(s[1:]) % 4] += 1   # phase exp(2 pi i (1/2)(s1+s2+s3)/2) = i^(s1+s2+s3)
    print("16 right states by hour of four:", dict(right))
    left = Counter()
    for i in range(8):                                               # roots of E8, V = (1,1,1,0,0,0,0,0)/2
        for j in range(i):
            for a, b in product((1, -1), repeat=2):
                left[(2 * (a * (i < 3) + b * (j < 3))) % 4] += 1
    for s in product((1, -1), repeat=8):
        if s.count(-1) % 2 == 0:
            left[sum(s[:3]) % 4] += 1
    left[0] += 8
    print("248 of E8 by hour of four:", dict(sorted(left.items())), "= (45 + 15), (16,4), (10,6), (16b,4b)")
    assert [left[k] for k in range(4)] == [60, 64, 60, 64]
    assert all((h % 2 == 1) == k.startswith("fermion") for k, h in right), "the hour is odd exactly for fermions"


def halves():
    from strings4d import front_a2 as a2
    model = a2.nahe_model()
    model.K = a2.complete_K(model, {}, F(0))
    st = a2.massless_spectrum(model)
    roots = a2.gauge_roots(st)
    chir = a2.chiral_weights(st)
    allq = {s.QL for s in st if s.osc == "" and s.QL is not None}
    neg = {tuple(-x for x in q) for q in chir}
    assert not neg & set(chir)
    print("factors", a2.gauge_group(st, 22)["factors"], "| handed weights", sum(chir.values()))
    simple = lattice(roots)

    def inside(p):                          # p in the lattice of the forces? (enough for 'yes')
        return simple(p)

    def dual(p):                            # integer product with every massless state? (if not, p is surely not in class 0)
        return all(a2._ip(p, q).denominator == 1 for q in allq)

    def times(k, p):
        return tuple(k * x for x in p)
    for q in chir:
        assert not dual(q) and not dual(times(2, q)) and inside(times(4, q))
    print("every handed weight p: p and 2p are outside class 0, 4p is in the lattice of the forces: order exactly four")
    p = next(iter(chir))

    def diff(q, k):
        return inside(tuple(x - k * y for x, y in zip(q, p, strict=True)))
    kinds = Counter()
    for s in st:
        if s.osc == "" and s.QL is not None:
            for k in range(4):
                if diff(s.QL, k):
                    kinds[k, "vector" if s.sign > 0 and abs(s.QR[0]) == 1 else "scalar" if s.sign > 0 else f"fermion hand {int(2 * s.QR[0]):+d}"] += 1
    print("hours of the type of one handed state, all states in its four classes:")
    for k, c in sorted(kinds.items()):
        print("   ", k, c)
    more = {q for q in allq if any(diff(q, k) for k in range(4))}
    comps = a2.root_components(sorted(more))
    print("clock undone: the weights of the four classes together are the roots of", [a2.identify(c) for c in comps], "; before", a2.gauge_group(st, 22)["factors"])


def lattice(roots):
    """membership in the lattice of a set of roots: coordinates on simple roots must be integers"""
    import numpy as np
    R = np.array([[float(x) for x in r] for r in roots])
    h = np.pi ** -np.arange(R.shape[1]) * 1.0
    pos = R[R @ h > 1e-12]
    known = {tuple(np.round(2 * r).astype(int)) for r in pos}
    simple = [r for r in pos if not any(tuple(np.round(2 * (r - s)).astype(int)) in known for s in pos)]
    B = np.array(simple)
    P = np.linalg.pinv(B)
    assert np.linalg.matrix_rank(B) == len(B)

    def member(p):
        v = np.array([float(x) for x in p])
        c = v @ P
        return bool(abs(c - np.round(c)).max() < 1e-6 and abs(np.round(c) @ B - v).max() < 1e-6)
    return member


def ways():
    def psi(n):
        return sum(1 for a in range(n) for b in range(n) if gcd(gcd(a, b), n) == 1) // sum(1 for a in range(n) if gcd(a, n) == 1)
    for name, n in (("nothing", 1), ("sign", 2), ("third alone", 3), ("four hours, whose square is the sign", 4), ("sign and third", 6)):
        print(f"{name}: hours {n}, ways of closing {psi(n)}, ceiling of still directions 24 / {psi(n)} = {F(24, psi(n))}")
    print("three turned planes leave 8 - 6 = 2, whatever the hours")


if __name__ == "__main__":
    CMDS = {f.__name__: f for f in (block, hours, half, halves, ways)}
    for c in sys.argv[1:] or CMDS:
        print("==", c)
        CMDS[c]()

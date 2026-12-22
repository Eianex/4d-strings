"""Unique local picture-change right momentum for the remaining quartic."""

import argparse
import pickle
from collections import Counter
from fractions import Fraction as F
from itertools import permutations

import sympy as sp
from strings4d.e6_three_three_one import _a2_frame, _d4_frame

fd = _d4_frame()
fa = _a2_frame()
# selected (57,74,51,80): A2 (1,0,2), D4 (00,00,10)
p = argparse.ArgumentParser()
p.add_argument("classes", help="trusted right classes output")
with open(p.parse_args().classes, "rb") as f:
    c, u, v, h, ls = pickle.load(f)
dd = {q: (a, 2 * b + c) for q, a, b, c, n in ls}
q3 = (
    sp.Matrix(
        [
            [0, 1, 1, 0, -1, 1, 0, 1, 1, 1, -2, 0, 1, -1],
            [0, -2, 1, 0, 2, 1, 3, 1, 1, -2, 1, 0, 1, 2],
            [0, -2, 1, 0, 2, 1, 0, 1, -2, 1, 1, 0, -2, -1],
        ]
    )
    / 3
)
A, D = zip(*(dd[tuple(q3.row(i))] for i in range(3)))
assert A == (1, 0, 2) and D == (0, 0, 2)
h1 = (F(1, 3), F(1, 6), 0)
h3 = (F(-1, 6), F(-1, 3), F(-1, 2))
h4 = (F(-1, 2), 0, F(1, 2))
Hs = [h1, h1, h3, h4]
ga = sp.Matrix([[2, -1], [-1, 2]])


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


allgram = Counter()
maps = Counter()
sols = []
for aa in [(0, 1, 2), (0, 2, 1)]:
    for bb in permutations("0vsc"):
        d = [fd["theta1"][bb[k]][1][0] for k in D]
        a = [fa["theta1"][aa[k]] for k in A]
        sumd = tuple(sum(x) for x in zip(*d))
        suma = tuple(sum(x) for x in zip(*a))
        assert not any(suma)
        N = 0
        for cl, (_, ps) in fd["theta3"].items():
            for p in ps:
                for root in fd["height"][3]:
                    if any(x + y + z for x, y, z in zip(sumd, p, root)):
                        continue
                    if dot(p, root) != -F(1, 2):
                        continue
                    D0 = d + [tuple(x + y for x, y in zip(p, root))]
                    A0 = a + [(0, 0)]
                    gram = sp.Matrix(
                        4,
                        4,
                        lambda i, j: (
                            dot(D0[i], D0[j])
                            + (sp.Matrix([A0[i]]) * ga * sp.Matrix(A0[j]))[0]
                            + dot(Hs[i], Hs[j])
                        ),
                    )
                    N += 1
                    allgram[tuple(gram)] += 1
                    sols.append((aa, bb, cl, p, root, gram))
        maps[N] += 1
print("PC at theta3 maps", maps, "gram distribution", allgram, flush=True)
for g, n in allgram.items():
    print(n, sp.Matrix(4, 4, g), flush=True)

assert maps == {1: 48}
assert allgram == {
    tuple(
        sp.Matrix(
            [
                [sp.Rational(3, 4), sp.Rational(5, 12), -sp.Rational(1, 3), -sp.Rational(5, 6)],
                [sp.Rational(5, 12), sp.Rational(3, 4), -sp.Rational(1, 3), -sp.Rational(5, 6)],
                [-sp.Rational(1, 3), -sp.Rational(1, 3), 1, -sp.Rational(1, 3)],
                [-sp.Rational(5, 6), -sp.Rational(5, 6), -sp.Rational(1, 3), 2],
            ]
        )
    ): 48
}

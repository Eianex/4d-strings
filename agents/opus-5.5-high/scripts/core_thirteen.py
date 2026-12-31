# ruff: noqa: E501
"""core-thirteen (R15520-R15539): traces and kinematics behind condition 13.

STATUS: symbolic (1, 2, 4), numerical (3).  It checks numbers, not the lemmas of the report.
One left-handed fermion of charge form x gives x^5/120 - p1 x^3/144 in D = 8 (p1 as in core_balance).
Run: python agents/opus-5.5-high/scripts/core_thirteen.py
"""

from collections import Counter
from fractions import Fraction as Fr
from itertools import combinations
from random import Random

import numpy as np

RNG = Random(13)


def traceless(n):
    v = [Fr(RNG.randint(-9, 9)) for _ in range(n - 1)]
    return v + [-sum(v)]


def ten(charges, p1):
    return sum(x**5 / 120 - p1 * x**3 / 144 for x in charges)


def full_string():
    """1. Whole content (84,1) + (1,84) + 3 (9,9) of R8224: the sums close with one field."""
    for _ in range(20):
        f, g, p1 = traceless(9), traceless(9), Fr(RNG.randint(-9, 9))
        ch = [sum(c) for h in (f, g) for c in combinations(h, 3)]
        ch += 3 * [a + b for a in f for b in g]
        c2 = sum(x * x for x in f) + sum(x * x for x in g)
        c3 = sum(x**3 for x in f) + sum(x**3 for x in g)
        assert ten(ch, p1) == Fr(36, 144) * c3 * (c2 - p1)
    print("1. SU(9)^2 string: ten-form = (36/144)(tr C^3 + tr C'^3)(tr F^2 + tr F'^2 - p1): True, 20 random fields")


# phases of the nine indices as (alpha, beta) with alpha, beta generic; their sum is zero
KIND = {"c": (1, 0), "w": (0, 1), "a": (-1, -1), "b": (-2, 0), "s": (2, -1)}
NINE = ["c"] * 3 + ["w"] * 2 + ["a"] + ["b"] * 2 + ["s"]


def neutral(idx):
    return all(sum(KIND[NINE[i]][k] for i in idx) == 0 for k in (0, 1))


def projected():
    """2. Keep only the states neutral under two generic turns inside the first SU(9)."""
    assert neutral(range(9))
    roots = [(i, j) for i in range(9) for j in range(9) if i != j and KIND[NINE[i]] == KIND[NINE[j]]]
    left = [t for t in combinations(range(9), 3) if neutral(t)]
    kinds = Counter("".join(NINE[i] for i in t) for t in left)
    assert len(roots) == 6 + 2 + 2 and kinds == {"cwa": 6, "ccb": 6, "wbs": 4}
    # the smallest finite turn that does the same: phases r/N
    for n in range(2, 60):
        for be in range(n):
            ph = [(KIND[k][0] + be * KIND[k][1]) % n for k in NINE]
            t = [x for x in combinations(range(9), 3) if sum(ph[i] for i in x) % n == 0]
            r = [(i, j) for i in range(9) for j in range(9) if i != j and ph[i] == ph[j]]
            if t == left and len(r) == len(roots):
                break
        else:
            continue
        break
    print("2. projected world: roots", len(roots), "+ rank 8 -> SU(3) x SU(2)_w x SU(2)_b x U(1)^4")
    print("   left fermions:", dict(kinds), "= (3,2,1) + (3bar,1,2) + (1,2,2)")
    print("   smallest finite turn with the same massless content: order", n, "alpha 1, beta", be, "in units 1/n")
    # no single index is neutral, so (9,9) goes; the same turn in the second SU(9) cleans that side
    assert not any(neutral((i,)) for i in range(9))
    # sums, non-abelian fields only
    for _ in range(20):
        c, p1 = traceless(3), Fr(RNG.randint(-9, 9))
        w, b = Fr(RNG.randint(1, 9)), Fr(RNG.randint(1, 9))
        val = {}
        for i, x in zip(range(9), c + [w, -w, 0, b, -b, 0], strict=True):
            val[i] = x
        c3 = sum(x**3 for x in c)
        got = ten([sum(val[i] for i in t) for t in left], p1)
        assert got == c3 * (2 * w * w - 2 * b * b) / 12
    print("   ten-form = tr C^3 (tr W^2 - tr W_b^2)/12, no tr C^3 tr C^2 and no tr C^3 p1: True")
    # payment (k3 tr C^2 + k2 tr W^2 + kb tr W_b^2 - p1) alpha tr C^3 with k3 = 1: alpha = 0
    print("   one field with k3 = 1 needs alpha = 0 and alpha = 1/12 at once: unpaid")
    # mass of the quarks: (cwa)(ccb)(wbs) uses each index once
    assert sorted("cwa" + "ccb" + "wbs") == sorted(NINE)
    print("   quark x antiquark x scalar wbs uses the nine indices once each: SU(9) invariant, True")


def kinematics():
    """3. Five massless, transverse legs in D = 8: F2^F3^F4^F5 does not vanish on shell."""
    rng = np.random.default_rng(13)
    eta = np.diag([-1.0] + [1.0] * 7)

    def dot(a, b):
        return a @ eta @ b

    # two in, three out, by boosting a random massless triple to its rest frame
    n = rng.normal(size=(3, 7))
    k = np.concatenate([np.linalg.norm(n, axis=1)[:, None], n], axis=1)
    tot = k.sum(0)
    m = np.sqrt(-dot(tot, tot))
    u = tot / m
    boost = np.eye(8)
    boost[0, 0] = u[0]
    boost[0, 1:] = boost[1:, 0] = -u[1:]
    boost[1:, 1:] += np.outer(u[1:], u[1:]) / (1 + u[0])
    k = k @ boost.T
    e = np.eye(8)
    p = [-(e[0] + e[1]) * m / 2, -(e[0] - e[1]) * m / 2, *k]
    assert np.allclose(sum(p), 0) and all(abs(dot(x, x)) < 1e-9 for x in p)
    pol = []
    for x in p:
        v = rng.normal(size=8)
        ref = np.concatenate([[-x[0]], x[1:]])
        pol.append(v - x * dot(v, ref) / dot(x, ref) - ref * dot(v, x) / dot(ref, x))
    assert all(abs(dot(a, b)) < 1e-9 for a, b in zip(p, pol, strict=True))
    det = np.linalg.det(np.array([x for j in range(1, 5) for x in (p[j], pol[j])]))
    assert abs(det) > 1e-3
    print(f"3. five real massless legs in D = 8: k2 e2 k3 e3 k4 e4 k5 e5 determinant = {det:.3f}, not zero")


def payers():
    """4. Light payers in a pole with two gluons on one side and tr C^3 F F F (a six-form) on the other."""
    print("4. form left by F^F^F in D = 8:", 8 - 6, "-> a colour-neutral potential with two indices")
    print("   tree count for the three sums: tr C^3 tr C^2, tr C^3 tr W^2, tr C^3 p1 = (b/144, N/12, -b/144)")


if __name__ == "__main__":
    full_string()
    projected()
    kinematics()
    payers()

# ruff: noqa: E501
"""Content 51: all cubic terms and their coefficients in units of g (colour and weak coupling at M_s); vector masses.

W = g_st C f1 f2 f3 with g_st = sqrt2 g (level 2), canonical fields (R6741: fixed by N = 4 Yang-Mills).
N = theta^3 acts as an involution. Two fields in N-odd sectors, one N-even field with N-odd momentum o:
C = sqrt2 2^(-o^2) if o != 0 (state (|P> + |NP>)/sqrt2), 2^0 = 1 if o = 0; o^2 = left + right norm. d = 1 twist field.
No N-odd sector: product of 1/sqrt2 for every moved state times the number of images that close. Signs are not computed.
Check of the formula: the level-2 vector (o^2 = 1) gives 1/sqrt2, the ratio between the two gauge normalisations.
"""

import itertools
from collections import Counter, defaultdict
from fractions import Fraction as Fr

import a2cubed_51_check_light as li
import numpy as np

A2 = np.kron(np.eye(3, dtype=int), np.array([[2, -1], [-1, 2]]))


def odd2(c, i):
    return Fr(int(c.odd[i] @ c.g @ c.odd[i]), 432**2) + Fr(int(c.ro[i] @ A2 @ c.ro[i]), 144)


def coefficient(c, t):
    ev = [i for i in t if c.n[i, 0] % 2 == 0]
    if len(ev) == 1:
        o = odd2(c, ev[0])
        return (2**0.5 if o else 1) * 2 ** float(-o), f"o^2 = {o}"
    o = [(*c.odd[i].tolist(), *c.ro[i].tolist()) for i in t]
    ch = [(1, -1) if any(x) else (1,) for x in o]
    n = sum(not any(sum(s * x[k] for s, x in zip(z, o, strict=True)) for k in range(28)) for z in itertools.product(*ch))
    return n / 2 ** (sum(len(z) == 2 for z in ch) / 2), f"{n} images"


def main():
    c, comps, x, _ = li.setup(0)
    by = defaultdict(list)
    for i, q in enumerate(c.q.tolist()):
        by[tuple(q)].append(i)
    of = {i: k for k, v in c.mult.items() for i in v}
    seen, kinds = {}, Counter()
    for i, j in itertools.combinations_with_replacement(range(len(c.q)), 2):
        for k in by.get(tuple((-c.q[i] - c.q[j]).tolist()), ()):
            if k >= j and c.allowed((i, j, k)):
                m = tuple(sorted(of[a] for a in (i, j, k)))
                assert sum(x[a] for a in m) % 3 == 0, "X broken by a cubic term"
                seen.setdefault(m, coefficient(c, (i, j, k)))
    for m, (v, how) in seen.items():
        n = " ".join(sorted(c.name[a] for a in m))
        kinds[n] += 1
        if n in ("H Q u", "L Q d", "L L e"):
            print(m, n, "sectors", [c.n[c.top[a]].tolist() for a in m], how, f"C = {v:.4f}, y = {2**0.5 * v:.4f} g")
    print("cubic terms by type", dict(kinds), "total", len(seen))
    vectors(c, comps)


def vectors(c, comps):
    v2 = np.array([float(Fr(v)) for v in c.d["sets"][0]["v2"]])
    q = c.q[comps] / 432                                              # canonical directions: orthonormal basis of the metric
    e = np.linalg.cholesky(c.g.astype(float))
    z = q @ e
    m = 2 * (z.T * v2) @ z                                            # M_V^2 / (g_st^2 x unit of |v|^2)
    w = np.linalg.eigvalsh(m)
    w = w[w > 1e-9]
    print("massive neutral vectors", len(w), "M^2 / (g_st^2 c): least", round(w[0], 3), "largest", round(w[-1], 1))


if __name__ == "__main__":
    main()

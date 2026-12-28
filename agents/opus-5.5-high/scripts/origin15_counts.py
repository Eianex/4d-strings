# ruff: noqa: E501, E741
r"""Copies with equal left charges when the left weight is p^2/2 + h_L, h_L > 0 (task origin-15).

1. exponents(): the bound N <= 1, 1, 2, 4 again, from integer exponents only.
2. eight(): D = 8, E8 x E8 on a generic T^2/Z3, both shifts with SU(9). THREE copies of (9,9), no tachyon at any radius; the anomaly fixes N = 3.
3. six(): D = 6 with supersymmetry, T^4/Z3 without and with one Wilson line, and SO(32) on T^4/Z2 with U(16): 9, 3 and 16 copies, n_H - n_V = 244.
4. ring(): D = 4, monomials of degree 84 in P(1,1,12,28,42)[84]: 491 copies of one 27.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE
"""
import itertools
from collections import Counter
from fractions import Fraction as F

import numpy as np
import origin2_weights as ow

E8 = ow.e8_vectors(8) / 2
near = lambda x, y: np.abs(x - y) < 1e-7  # noqa: E731


def exponents(d):
    """Allowed a = exponent of Sigma_1 Sigma_j, given that Sigma_1 is a pure exponential (so Sigma_1^* Sigma_j has -a).

    Transverse weight 1/2 = n/8 + h, n = (D-2)/2.  chi_1 chi_j has integer exponent e >= 0 (no pole: spin 2s), chi_1^* chi_j has e' >= -1.
    e = n/4 + a, e' = -n/4 - a, so e' = -e: only (0, 0) and (1, -1).  Second case: chi_j = chi_1.  First: a = -n/4 and h(Sigma_1 Sigma_j) = 2h - n/4 >= 0."""
    n, h = F(d - 2, 2), F(10 - d, 16)
    second = 2 * h - n / 4 >= 0
    return {"spin budget": F(8, d - 2), "N max": 8 // (d - 2), "second copy fits": second, "weight of the product": 2 * h - n / 4}


def coset(v, cap, lat=E8):
    p = lat + v
    return p[(p**2).sum(1) < cap + 1e-7]


def pairs(a, b, n):
    i, j = np.nonzero(near((a**2).sum(1)[:, None] + (b**2).sum(1)[None], n))
    return np.hstack([a[i], b[j]])


def eight():
    # a vector of norm 8 that is the shortest of its class modulo 3 E8 leaves SU(9): 72 roots
    roots = E8[near((E8**2).sum(1), 2)]
    v = next(w / 3 for w in E8[near((E8**2).sum(1), 8)] if near(roots @ w / 3 % 1 % 1, 0).sum() + near(roots @ w / 3 % 1, 1).sum() == 72)
    c = coset(v, 2)
    norms = Counter(np.round((c**2).sum(1) * 9).astype(int))        # 9 (P + v)^2
    lowest = min(norms)
    tw = pairs(c, c, 16 / 9)
    # charges in one E8: untwisted fermions of one hand have p.v = 1/3 or 2/3; the hand relative to the twisted ones is fixed by the anomaly
    z = np.array([0.31, -0.72, 0.55, 0.13, -0.41, 0.97, 0.23, -0.18, 0.62, 0.35, -0.27, 0.81, -0.56, 0.44, 0.09, -0.33])
    ph = np.round(3 * roots @ v).astype(int) % 3
    good = {}
    for k in (1, 2):
        u = roots[ph == k]
        qu = np.r_[u @ z[:8], u @ z[8:]]
        qt = tw @ z
        good[k] = [n for n in range(1, 10) if abs((qu**5).sum() + n * (qt**5).sum() - 5 / 6 * (z @ z) * ((qu**3).sum() + n * (qt**3).sum())) < 1e-8 and abs(qu.sum() + n * qt.sum()) < 1e-8]
    return {"shortest 9 (P+v)^2 in one E8": lowest, "(9,9) states per point": len(tw), "84 per E8": int((ph == 1).sum()), "copies allowed by the anomaly": good,
            "lowest left level of the twisted sector": F(-1) + F(1, 9) + F(int(2 * lowest), 18), "h_L": F(1, 9), "right level of the twisted NS ground state": F(-1, 3)}


def six(A):
    """E8 x E8 on T^4/Z3 with V = (1,-1,0^6)/3 and one Wilson line A of order 3 in the first plane."""
    V = np.r_[[1, -1], np.zeros(14)] / 3
    A = np.asarray(A, float)
    roots = np.vstack([np.hstack([x, y]) for x, y in ((E8[near((E8**2).sum(1), 2)], np.zeros((240, 8))), (np.zeros((240, 8)), E8[near((E8**2).sum(1), 2)]))])
    inv = near(roots @ A, np.round(roots @ A))
    k = roots @ V
    nv = 16 + int((inv & near(k, np.round(k))).sum())
    nh = int((inv & near((k - 1 / 3) % 1, 0)).sum() + (inv & near((k - 1 / 3) % 1, 1)).sum()) + 2
    osc = {14: 1, 8: 2, 2: 5}                    # left oscillator states for 9 p^2
    sect, charges = [], Counter()
    for n in range(3):
        w = V + n * A
        w = np.hstack([x - E8[((E8 - x) ** 2).sum(1).argmin()] for x in (w[:8], w[8:])])
        assert near((9 * w @ w - 2) % 6, 0) or near((9 * w @ w - 2) % 6, 6)
        a, b = coset(w[:8], 14 / 9), coset(w[8:], 14 / 9)
        cnt = 0
        for nine, mult in osc.items():
            p = pairs(a, b, nine / 9)
            cnt += mult * len(p)
            if nine == 14:
                for q in np.round(p, 6) + 0.0:
                    charges[tuple(q)] += 3        # the three points of the plane without line
        sect.append(cnt)
    nh += 3 * sum(sect)
    return {"n_V": nv, "n_H": nh, "n_H - n_V": nh - nv, "hypers per point": sect, "copies of one charge, p^2/2 = 7/9": sorted(set(charges.values()))}


def u16():
    """SO(32) on T^4/Z2, V = (1/4)^16: U(16); untwisted 2 x 120, twisted one 16 per point."""
    nv, u = 16 + 16 * 15, 2 * (16 * 15 // 2) + 4
    tw = [s for s in itertools.combinations(range(16), 1)]      # (1/4)^15, -3/4: p^2 = 24/16 = 3/2
    assert F(15, 16) + F(9, 16) == F(3, 2) and F(3, 4) + F(1, 4) == 1
    return {"n_V": nv, "n_H": u + 16 * len(tw), "n_H - n_V": u + 16 * len(tw) - nv, "copies of 120, p^2 = 2": 2, "copies of 16, p^2 = 3/2, h_L = 1/4": 16}


def ring(weights=(1, 1, 12, 28, 42), d=84):
    top = [d // w - 2 for w in weights]
    return sum(1 for m in itertools.product(*(range(t + 1) for t in top[1:])) if 0 <= d - sum(a * w for a, w in zip(m, weights[1:], strict=True)) <= top[0])


def heisenberg():
    """T^4/Z3: translations by fixed points and the point rule act on the nine fields; size of the group and dimension of what commutes with it."""
    w = np.exp(2j * np.pi / 3)
    x, z, one = np.roll(np.eye(3), 1, 0), np.diag([1, w, w * w]), np.eye(3)
    g = [np.kron(x, one), np.kron(one, x), np.kron(z, one), np.kron(one, z)]
    rows = np.vstack([np.kron(m, np.eye(9)) - np.kron(np.eye(9), m.T) for m in g])
    return {"group": 3**5, "commutant": 81 - np.linalg.matrix_rank(rows)}


if __name__ == "__main__":
    for d in (10, 8, 6, 4):
        print("D =", d, exponents(d))
    print("D = 8:", eight())
    print("D = 6, no line:", six(np.zeros(16)))
    print("D = 6, one line:", six(np.r_[[0, 0], np.ones(6), np.zeros(8)] / 3))
    print("D = 6, U(16):", u16())
    print("T^4/Z3 flavour:", heisenberg())
    print("D = 4, 27 of E6:", ring(), " quintic:", ring((1, 1, 1, 1, 1), 5))

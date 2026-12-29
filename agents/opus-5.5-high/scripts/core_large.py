# ruff: noqa: E501
"""CORE-9: why the unturned directions are the ones that can be large (report core-large.md, R10860-R10879).

Exact fractions and integers, except check 5 (floats, error < 1e-10) and the orders of magnitude of check 8.
Angles in turns. Left side: 24 transverse bosons = 2 of the space plane + 22 inner. Right side: 8 = 2 + 6.
Run: python core_large.py  (a few seconds).
"""
from __future__ import annotations

import cmath
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import pi, sqrt

import numpy as np
import sympy as sp

TURN = (F(0), F(1, 6), F(1, 6), F(-1, 3))


def phases(planes, rest=0):
    """(name, phase) of the real directions, two by two; `rest` unturned directions are added."""
    out = [(f"plane{i}", s * t) for i, t in enumerate(planes) for s in (1, -1)]
    return out + [("rest", F(0))] * rest


def left_times_right(left, right, rest):
    """1. Neutral massless states = (left direction) x (right direction) kept by the turn.
    They are also the constant fields that deform a torus made with those directions."""
    kept, total, h2 = Counter(), Counter(), 0
    for (a, x), (b, y) in product(phases(left, rest), phases(right)):
        k = ("space" if a == "plane0" else "inner", "space" if b == "plane0" else "inner")
        total[k] += 1
        if (x + y) % 1 == 0:
            kept[k] += 1
            h2 += k == ("space", "space")
    return dict(total), dict(kept), sum(kept.values())


def commutant(left, right, rest):
    """2. Free sizes = maps from right to left directions that commute with the turn (linear algebra, no phases)."""
    def rot(planes, extra):
        m = [sp.Matrix([[sp.cos(2 * sp.pi * t), -sp.sin(2 * sp.pi * t)], [sp.sin(2 * sp.pi * t), sp.cos(2 * sp.pi * t)]]) for t in planes]
        return sp.diag(*m, sp.eye(extra)) if extra else sp.diag(*m)
    gl, gr = (np.array(rot(p, r).evalf(), float) for p, r in ((left, rest), (right, 0)))
    eq = np.kron(gl, np.eye(len(gr))) - np.kron(np.eye(len(gl)), gr.T)
    return eq.shape[0] - np.linalg.matrix_rank(eq, 1e-9)


def e6():
    c = 2 * np.eye(6, dtype=int)
    for i, j in ((0, 1), (1, 2), (2, 3), (3, 4), (2, 5)):
        c[i, j] = c[j, i] = -1
    return c


def momentum_gap():
    """3. Every momentum q in the turned directions lies in E6*: shortest norms, and the bound q^2 >= 2 / 3 from (1 - g) q."""
    c = sp.Matrix(e6().tolist())
    inv = np.array((3 * c.inv()).tolist(), dtype=int)                        # 3 x Gram of E6*
    n = Counter()
    for w in product(range(-2, 3), repeat=6):
        v = np.array(w)
        n[F(int(v @ inv @ v), 3)] += 1
    low = sorted(k for k in n if k <= 2)
    bound = F(2) / F(int(round(max(abs(1 - cmath.exp(2j * pi * float(t)))**2 for t in TURN))))
    assert low == [0, F(4, 3), 2] and n[F(4, 3)] == 54 and n[F(2)] == 72 and bound == F(2, 3)
    return {str(k): n[k] for k in low}, str(bound)


def null_vectors(trials=4000):
    """4. In E6(-1) + II(2,2) with the turn on E6: a vector of zero norm whose images are all orthogonal to it is still.
    v - g v is purely right, so if it also has zero norm it is zero."""
    c = e6()
    rng, x = np.random.default_rng(2), sp.symbols("x")
    goal = tuple(int(k) for k in sp.Poly(sp.expand((x**2 - x + 1)**2 * (x**2 + x + 1)), x).all_coeffs())
    m = np.eye(6, dtype=int)
    while tuple(int(round(k)) for k in np.poly(m)) != goal:
        r, i = np.eye(6, dtype=int), rng.integers(6)
        r[i] -= c[i]
        m = r @ m
    assert (m.T @ c @ m == c).all() and round(np.linalg.det(np.eye(6) - m)) == 3
    turned = still = 0
    for k in range(trials):
        a, h = rng.integers(-2, 3, 6) * (k % 2), rng.integers(-3, 4, 4)
        d = a - m @ a
        assert (d @ c @ d == 0) == (not a.any())                              # moving under g costs norm >= 2
        assert not a.any() or d @ c @ d >= 2
        nul = 2 * (h[0] * h[1] + h[2] * h[3]) - a @ c @ a == 0
        if nul and a.any():                                                   # null but turned: its orbit is not a null set
            assert (2 * (h[0] * h[1] + h[2] * h[3]) - a @ c @ (m @ a)) != 0
            turned += 1
        still += bool(nul and not a.any())
    return {"null and turned (none spans a null set)": turned, "null and still": still}


def torus(area, tau, b=0.0, shape=1j, cut=None):
    """tau_2 x sum over momenta and windings of a still plane closed on a torus (area = Im T, in units of (2 pi)^2 alpha').
    p^2/2 left - right = m n; |p_R|^2 = |m1 U - m2 + conj(T) (n1 + n2 U)|^2 / (2 T2 U2)."""
    big_t, u = complex(b, area), shape
    cut = cut or int(6 * sqrt(max(area, 1 / area))) + 6
    q = np.arange(-cut, cut + 1)
    m1, m2, n1, n2 = np.meshgrid(q, q, q, q, indexing="ij", sparse=True)
    pr = np.abs(m1 * u - m2 + big_t.conjugate() * (n1 + n2 * u))**2 / (2 * big_t.imag * u.imag)
    s = np.exp(2j * pi * tau.real * (m1 * n1 + m2 * n2) - 2 * pi * tau.imag * (pr + m1 * n1 + m2 * n2)).sum()
    return tau.imag * s


def one_loop():
    """5. The closed still plane is modular invariant at every size tried."""
    out = {}
    for area, b, shape in ((1.0, 0, 1j), (1.7, 0.3, 0.2 + 1.1j), (3.0, 0.1, 0.4 + 0.9j)):
        t = 0.17 + 1.05j
        z = torus(area, t, b, shape)
        err = max(abs(torus(area, t + 1, b, shape) - z), abs(torus(area, -1 / t, b, shape) - z))
        assert err < 1e-10 * abs(z)
        out[area] = f"{err:.0e}"
    return out


def index():
    """6. One-loop supersymmetric index: product of 4 sin^2(pi k t) over planes. A still plane makes it zero at every size."""
    return {k: round(float(np.prod([4 * np.sin(pi * k * float(t))**2 for t in TURN])), 9) for k in range(6)}


def modular_orbits(n=6):
    """7. Orbits of the pairs (sector, inserted power): the pair (0, 0) is alone, so free motion there forces nothing elsewhere."""
    left, orb = set(product(range(n), repeat=2)), []
    while left:
        todo, seen = [min(left)], set()
        while todo:
            a, b = todo.pop()
            if (a, b) not in seen:
                seen.add((a, b))
                todo += [(a, (a + b) % n), (b, -a % n)]
        orb.append(sorted(seen))
        left -= seen
    assert orb[0] == [(0, 0)] and [len(o) for o in orb] == [1, 24, 8, 3]
    # what the turn leaves still on both sides in each orbit: two-sided turn (cone allowed) and unturned part
    return {str(o[0]): (len(o), sum(2 for t in TURN if all(a * t % 1 == 0 == b * t % 1 for a, b in o))) for o in orb}


def meeting():
    """8. Steps: directions that can be large (D - 1) against the 3 of the meeting count (2 + 2 sheets fill at most 4).
    Isotropic gas of wound strings in d directions, dilaton fixed: p = -rho/d, acceleration ~ -[(d - 2) rho + d p]."""
    rows = [(s, 2 + 24 // k, 1 + 24 // k, min(3, 1 + 24 // k)) for s, k in ((1, 1), (2, 3), (3, 12))]
    assert [r[1] for r in rows] == [26, 10, 4]
    d = sp.symbols("d")
    acc = sp.factor(-((d - 2) + d * (-1 / d)))
    return rows, acc


def scales(alpha=1 / 25):
    """9. Orders of magnitude, heterotic tree level: g^2 = 4 kappa^2 / alpha', so 2/sqrt(alpha') = g M_red."""
    g, mred, hbarc = sqrt(4 * pi * alpha), 2.435e18, 1.973e-16                # GeV, GeV m
    first = g * mred
    length = 2 / first * hbarc                                               # sqrt(alpha') in m
    hubble = 2.998e8 / (67.2e3 / 3.086e22)                                   # c / H0 in m
    return {"first string level, GeV": f"{first:.2g}", "lightest motion in a turned direction, GeV": f"{first * sqrt(2 / 3):.2g}",
            "same as a circle of radius (sqrt alpha')": round(sqrt(3 / 8), 3), "sqrt(alpha'), m": f"{length:.1e}",
            "smallest cubic torus allowed by Planck (6.0 c/H0), m": f"{6 * hubble:.1e}", "ratio": f"{6 * hubble / length:.0e}",
            "meeting probability x v = g^2/(16 pi)": round(g * g / 16 / pi, 4)}


if __name__ == "__main__":
    still = (F(0),) * 4
    print("1 states kept (total by box, kept by box, sum)")
    for name, left in (("right side only", still), ("both sides alike", tuple(-t for t in TURN)), ("left turns the space plane", (F(1, 6), F(0), F(0), F(0)))):
        tot, kept, s = left_times_right(left, TURN, 16)
        n = commutant(left, tuple(-t for t in TURN), 16)
        assert n == s
        print("  ", name, tot, kept, s, "| free maps:", n)
    assert left_times_right(still, TURN, 16)[1:] == ({("space", "space"): 4, ("inner", "space"): 44}, 48)
    assert ("space", "space") in left_times_right(still, TURN, 16)[1] and left_times_right((F(1, 6), F(0), F(0), F(0)), TURN, 16)[1].get(("space", "space"), 0) == 0
    print("   by steps (no turn, no turn, turn):", [24 * 24, left_times_right(still, still, 16)[2], 48])
    print("3 norms in E6* (count), bound:", momentum_gap())
    print("4", null_vectors())
    print("5 error of tau -> tau + 1, -1/tau by size:", one_loop())
    print("6 index by sector power:", index())
    print("7 orbit: (pairs, still directions in it):", modular_orbits())
    print("8 (step, D, can be large, meeting count allows), acceleration:", meeting())
    print("9", scales())

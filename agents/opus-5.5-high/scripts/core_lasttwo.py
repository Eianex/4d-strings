# ruff: noqa: E501
"""core-lasttwo: a second conserved tensor charge, and the weight carried by the joining point.

1. A tensor charge that commutes with the momenta: exact covariance, and one worked example.
2. Weight at the joining, counted by the boost along the flight: exact table.
3. Independent check: overlap of three closed chains of balls and springs (no surface geometry used).
"""

from fractions import Fraction as F

import numpy as np
import sympy as sp


def lemma():
    print("1. SECOND CONSERVED TENSOR T' (commutes with momentum)")
    al, be, m, k, th = sp.symbols("alpha beta M k theta", real=True)
    eta = sp.diag(-1, 1, 1, 1)

    def trace2(mu, nu, p):
        """trace of T'^{mu nu} squared over one mass level: the only covariant form without two epsilons."""
        u = [eta[i, i] * p[i] for i in range(4)]
        g = eta[mu, mu] * eta[nu, nu]
        # (eta eta - eta eta) and (eta p p) with the antisymmetry of both pairs, indices up
        pu = [eta[i, i] * u[i] for i in range(4)]
        return al * g + be * (eta[mu, mu] * pu[nu] ** 2 + eta[nu, nu] * pu[mu] ** 2)

    e = sp.sqrt(m**2 + k**2)
    p = [e, k * sp.sin(th), 0, k * sp.cos(th)]
    q = [e, -k * sp.sin(th), 0, -k * sp.cos(th)]
    total = sp.simplify(trace2(1, 2, p) + trace2(1, 2, q))
    print("   head-on collision, trace of (T'^12)^2 for the pair:", total)
    assert sp.simplify(sp.diff(total, th) - 4 * be * k**2 * sp.sin(th) * sp.cos(th)) == 0
    print("   it cannot depend on the angle, so beta = 0")
    a, b = (trace2(i, j, p).subs(be, 0) for i, j in ((1, 2), (0, 1)))
    print("   then trace (T'^12)^2 =", a, " and trace (T'^01)^2 =", b, ": both >= 0 only if alpha = 0")
    assert a == -b

    # the example of core-review18: a spinless heavy string and a two-index one of equal mass
    print("   example: spinless string <-> two-index string of equal mass, T'^{mn}(p) = |0><B^{mn}(p)| + h.c.")
    # projected norm of the plane 12 on the states transverse to p; exact
    pr = sp.eye(4)
    for i in range(4):
        for j in range(4):
            pr[i, j] = eta[i, j] + p[i] * p[j] / m**2
    n = sp.simplify(pr[1, 1] * pr[2, 2] - pr[1, 2] ** 2)
    assert sp.simplify(n - (1 + k**2 * sp.sin(th) ** 2 / m**2)) == 0
    n01 = sp.simplify(pr[0, 0] * pr[1, 1] - pr[0, 1] ** 2)
    print("   largest value squared of T'^12:", n)
    print("   and of T'^01:", n01.subs(th, 0).simplify(), "along axis 3")
    lo, hi = (sp.sqrt(n.subs({k: m, th: t})).subs(m, 1) for t in (0, sp.pi / 2))
    print(f"   pair with k = M: total goes from {2 * lo} (along axis 3) to {2 * hi} (along axis 1): not conserved")
    assert (lo, hi) == (1, sp.sqrt(2))


def weights():
    print("\n2. WEIGHT AT THE JOINING, from the boost along the flight only")
    print("   counting: matrix element = sqrt(l1 l2 l3) x (local operator) must scale as 1/sqrt(l1 l2 l3): degree -3")
    print("   an operator that exchanges two pieces of content c weighs c/24 (2 - 1/2) = c/16; an extra operator of")
    print("   weight h on the smooth surface counts h/2.  C/16 + H/2 = 3  =>  H = 6 - C/8; with C = 24 A, H = 6 - 3A")
    for cl, cr in ((24, 24), (24, 12), (12, 12), (18, 6), (6, 6), (8, 8)):
        c = cl + cr
        h = 2 * (3 - F(c, 16))
        assert F(c, 24) * (2 - F(1, 2)) == F(c, 16) and h == 6 - 3 * F(c, 24)
        print(f"   {cl:>2} + {cr:<2}  exchange {str(F(c, 16)):>4}   H = {h}")


def logdet(a):
    return np.linalg.slogdet(a)[1]


def omega(n):
    j = np.arange(n)
    w = 2 * np.abs(np.sin(np.pi * j / n))
    row = np.fft.ifft(w).real
    return row[(j[:, None] - j[None, :]) % n], float(np.sum(np.log(w[1:] / np.pi)))


def overlap(n1, n2):
    """log of <ground of n1+n2 | ground of n1, ground of n2>, one position, momenta 0 with delta norm."""
    n3 = n1 + n2
    (w1, d1), (w2, d2), (w3, d3) = omega(n1), omega(n2), omega(n3)
    s = w3.copy()
    s[:n1, :n1] += w1
    s[n1:, n1:] += w2
    # integrate out all but the common translation, along which s vanishes
    s += np.full((n3, n3), 2 * np.pi / n3)
    gauss = -0.5 * (logdet(s / (2 * np.pi)))
    return gauss + 0.25 * (d1 + d2 + d3) - 0.25 * np.log(n1 * n2 * n3) + 0.5 * np.log(n3)


def chains():
    print("\n3. INDEPENDENT CHECK: three closed chains of balls and springs, one position (both sides, content 1 + 1)")
    print("   expected degree when all lengths double: -1/8 = -0.125")
    prev = None
    for n in (24, 48, 96, 192, 384):
        v = overlap(n, 2 * n)
        if prev is not None:
            print(f"   {n:>4} + {2 * n:<4} degree {(v - prev) / np.log(2):.6f}")
        last, prev = v if prev is None else (v - prev) / np.log(2), v
    assert abs(last + 0.125) < 1e-4
    print(f"   24 positions: {24 * last:.4f}; asked: -3.  Nothing left for the joining point: H = 0")
    n3, rows, rhs = 720, [], []
    for n1 in (90, 120, 180, 240, 300, 360):
        b = np.array([n1, n3 - n1, -n3]) / n3
        rows.append([1, np.log(abs(np.prod(b))), np.sum(b * np.log(np.abs(b))) * np.sum(1 / b)])
        rhs.append(overlap(n1, n3 - n1))
    sol, *_ = np.linalg.lstsq(np.array(rows), np.array(rhs), rcond=None)
    err = np.abs(np.array(rows) @ sol - rhs).max()
    print(f"   fixed total length: power of l1 l2 l3 = {sol[1]:.5f} (-1/24 = {-1 / 24:.5f}), coefficient of the energy term {sol[2]:.5f}, misfit {err:.1e}")
    assert abs(sol[1] + 1 / 24) < 2e-3


if __name__ == "__main__":
    lemma()
    weights()
    chains()

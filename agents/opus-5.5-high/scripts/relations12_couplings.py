# ruff: noqa: E501, E741
r"""Tree-level y_top = c1 g and lambda = c2 g^2 for strings with the right turn (1/3,1/3,1/3), E6 point, level 1  (task relations-12, part 1).

1. Untwisted fields: the N = 4 theory cut by the turn.  Explicit SU(6) matrices give W = g eps_ijk Q_i u_j H_k and V = (g^2/2)(|a|^4 - |a.a|^2)|phi|^4.
2. Twisted fields: the right-moving vectors r_a = ((1,1,1)/3, u_a) of the three copies are orthonormal, as those of the planes e_i.  So the lattice exponentials have the same products and every cubic
   coupling has modulus g.  Control by an independent route: one plane of the symmetric Z3 torus at the SU(3) point.  Lattice exponentials give C(f,f,f) : C(0,1,2) = 2 : 1, the instanton sum over triangles the same.
3. Pure H (one weight w, w^2 = 2):  c2 = (1/8)(1 + 1/k_Y) + r/4,  0 <= r <= 3/2 - 1/(2 k_Y).
Run: python FILE
"""
import itertools

import numpy as np


def quartic(a, n=6):
    """V / g^2 for phi = one raising matrix times the complex direction a in C^6, |phi| = 1; hermitian X_I with kinetic term tr (dX)^2."""
    e = np.zeros((n, n))
    e[0, 1] = 1
    a = np.asarray(a, complex)
    a = a / np.linalg.norm(a)
    X = [(z * e + np.conj(z) * e.T) / np.sqrt(2) for z in a]     # tr X^2 summed = |a|^2 = kinetic term of one complex field
    return float(-sum(np.trace((x @ y - y @ x) @ (x @ y - y @ x)) for x in X for y in X).real / 2)


def cubic(n=6):
    """|W| / g of Q_1 u_2 H_3 for three raising matrices whose roots add up to zero: 2 sqrt 2 tr(A[B, C]) with fields A = phi E / sqrt 2."""
    E = np.eye(n)
    q, u, h = np.outer(E[0], E[3]), np.outer(E[4], E[0]), np.outer(E[3], E[4])   # colour 0, weak 3, a third index 4
    return abs(2 * np.sqrt(2) * np.trace(q @ (h @ u - u @ h)) / 2**1.5)


def twisted():
    """Products of the right vectors of the three twisted copies."""
    w = np.array([[2, -1, -1], [-1, 2, -1], [-1, -1, 2]]) / 3
    r = np.hstack([np.full((3, 3), 1 / 3), w])
    return r @ r.T


def triangle_ratio(N=12):
    """|sum over triangles| for three equal fixed points over three different ones at T = exp(2 pi i / 3)."""
    q = lambda n: np.exp(2j * np.pi * np.exp(2j * np.pi / 3) * n)  # noqa: E731
    k = [(i, j) for i in range(-N, N + 1) for j in range(-N, N + 1)]
    same = sum(q(i * i - i * j + j * j) for i, j in k)
    diff = sum(q((i + 2 / 3)**2 - (i + 2 / 3) * (j + 1 / 3) + (j + 1 / 3)**2) for i, j in k)
    return abs(same / diff)


def exponential_ratio():
    """The same from the three exponentials e_0, e_1, e_2 (only the product of all three is not zero), in the basis of the fixed points."""
    w = np.exp(2j * np.pi / 3)
    F = np.array([[w**(f * j) for j in range(3)] for f in range(3)]) / np.sqrt(3)
    c = lambda f: sum(F[f[0], p[0]] * F[f[1], p[1]] * F[f[2], p[2]] for p in itertools.permutations(range(3)))  # noqa: E731
    return abs(c((0, 0, 0)) / c((0, 1, 2)))


def c2(kY, r=0.):
    return (1 + 1 / kY) / 8 + r / 4


if __name__ == "__main__":
    print("W / g for three untwisted fields:", cubic())
    print("V / g^2: holomorphic direction (turn of 1/3)", quartic([1, 1j, 0, 0, 0, 0]), " real direction", quartic([1, 0, 0, 0, 0, 0]), " a = (2, i)", quartic([2, 1j, 0, 0, 0, 0]), "formula", .5 * (1 - (3 / 5)**2))
    print("products of the right vectors of the twisted copies:\n", twisted().round(12))
    print("C(fff) / C(012): triangles", triangle_ratio(), " exponentials", exponential_ratio())
    for k in (5 / 3, 8 / 3, 11 / 3, 14 / 3, 17 / 3):
        print("k_Y", round(k, 3), "c2 with only the Standard Model forces", round(c2(k), 4), " with all", c2(k, 1.5 - .5 / k))

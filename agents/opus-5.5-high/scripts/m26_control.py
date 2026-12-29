"""Positive control of the right-moving rule of m26_labels.py, with the sums over world-sheet instantons.

A plane A2|A2 with both sides turned (the symmetric Z3 orbifold at the radius of SU(3)): three twist
fields s_f at the fixed points f.  Known couplings: a = Y(f,f,f) = sum over A2 of q^(x^2/2),
b = Y(three different points) = the same sum over a shifted lattice, q = exp(2 pi i T).
Fields of definite class c are the Fourier transforms, so (0,0,0) = 3 (a + 2b), (0,1,2) = 3 (a - b).
The rule says: at the radius of SU(3), T = 3/2 + i sqrt(3)/2, the first is zero and the second is not.
Second control: turn (1,1,1)/3 of the lattice E6: three ground states in the trivial class; the rule
must give the known W proportional to epsilon_ijk (one state of each kind, never two equal).
"""

import itertools

import numpy as np
from four_planes_engine import A2, E6, INV2, short


def instantons(t):
    def s(w):
        y = short(A2, np.array(w), 60.0)
        return np.exp(1j * np.pi * t * np.einsum("ij,jk,ik->i", y, A2, y)).sum()

    return s((0.0, 0.0)), s(INV2[0])


def e6_ground():
    """Shift conjugate to the turn (1,1,1)/3 of E6: roots split into 24 of charge 0 and 24 + 24."""
    roots = short(E6, np.zeros(6), 2.01)
    roots = roots[np.einsum("ij,jk,ik->i", roots, E6, roots) > 1]
    best = None
    for n in itertools.product(range(3), repeat=6):
        v = np.array(n) @ np.linalg.inv(E6) / 3
        q = np.round(3 * roots @ E6 @ v).astype(int) % 3
        if (q == 0).sum() != 18:
            continue
        g = short(E6, v, 2 / 3 + 0.01)
        norms = np.einsum("ij,jk,ik->i", g, E6, g)
        if abs(norms.min() - 2 / 3) < 1e-6:
            best = v, g
            break
    return best


def main():
    for t in (1.5 + 0.75**0.5 * 1j, 1.5 + 1.2j, 0.3 + 0.75**0.5 * 1j):
        a, b = instantons(t)
        print(f"T = {t:.4f}: |a + 2b| = {abs(a + 2 * b):.2e}, |a - b| = {abs(a - b):.4f}")
    v, g = e6_ground()
    print("E6, turn (1,1,1)/3:", len(g), "ground states in the trivial class")
    for t in itertools.combinations_with_replacement(range(len(g)), 3):
        total = sum(g[i] for i in t)
        if abs(total).max() < 1e-6:
            print("  allowed product:", t)
    shift = [np.array(x) for x in ((0, 1, 2), (0, 0, 0), (0, 0, 1))]
    root = [np.array([1.0, 1.0]) / 3, np.array([-2.0, 1.0]) / 3, np.array([1.0, -2.0]) / 3]
    for c in shift:
        print("A2 classes", c, "total right momentum", np.round(sum(root[i] for i in c), 3))


if __name__ == "__main__":
    main()

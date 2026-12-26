# ruff: noqa: E501
"""Third exact toy for the rotation conjecture: SU(3) x U(1)_A with triplets and a Fayet-Iliopoulos term.

Fields: triplets a1, a2, a3 and antitriplets b1, b2, b3, neutral under U(1)_A; a triplet c of charge +1.
Discrete rule: Z_12 with a -> z a, b -> z^-1 b, c -> c (z = exp(2 pi i / 12)); W has weight z^6 = -1.
By the classical description of the invariants of SL(3) on vectors and covectors (determinants and
contractions; not recomputed here), the invariants of W type are B^k Bt^l (contractions) with
k - l = 2 mod 4, where B = det(a1 a2 a3), Bt = det(b1 b2 b3).  All lie in the square of the ideal
(B, Bt), so W = dW = 0 wherever B = Bt = 0, for every choice of coefficients.  Lowest terms: B^2, Bt^2.

    python rotation_conjecture_toy3.py
"""
import itertools

import numpy as np
import sympy as sp
from scipy.linalg import expm
from scipy.optimize import minimize

R = sp.Rational
a = [sp.Matrix([1, 1, 0]), sp.Matrix([1, -1, 0]), sp.Matrix([R(13, 10), 0, 0])]
f = sp.Matrix([0, R(4, 5), R(-3, 5)])
e1 = sp.Matrix([1, 0, 0])
bb = [e1 + f, e1 - f, R(7, 10) * e1]  # complex conjugates of the antitriplets, as columns
c = 2 * sp.sqrt(3) / 5 * sp.Matrix([0, 1, -2])
n = sp.Matrix([0, R(3, 5), R(4, 5)])  # the vector killed by the three antitriplets
nu = sp.Matrix([0, 0, 1])  # the normal of the plane of the three triplets


def main():
    A = sp.Matrix.hstack(*a)
    Bm = sp.Matrix.hstack(*bb)
    print("B = det(a1 a2 a3) =", A.det(), "  Bt = det(b1 b2 b3) =", Bm.det())
    print("b_j . n =", [(v.T * n)[0] for v in bb], "  nu . a_i =", [(nu.T * v)[0] for v in a])
    D = sum((v * v.H for v in a), sp.zeros(3)) - sum((v * v.H for v in bb), sp.zeros(3)) + c * c.H
    print("SU(3) D term, traceless part:", sp.simplify(D - D.trace() / 3 * sp.eye(3)).tolist())
    print("U(1)_A D term zero with xi = -|c|^2 =", -sp.simplify((c.H * c)[0]))
    print("ranks: a's", A.rank(), " b's", Bm.rank(), " pairwise independent a's:",
          all(sp.Matrix.hstack(a[i], a[j]).rank() == 2 for i, j in itertools.combinations(range(3), 2)),
          " b's:", all(sp.Matrix.hstack(bb[i], bb[j]).rank() == 2 for i, j in itertools.combinations(range(3), 2)))
    print("monomials of B^2 off in a frame <=> the six products a1_i a2_j a3_k (i, j, k distinct) vanish")
    print("  <=> (Frobenius-Koenig, columns pairwise independent) one row of the matrix (a1 a2 a3) is zero")
    print("  <=> the normal nu of their plane is a coordinate axis; same for Bt and the vector n.")
    print("  A unitary frame does both only if nu and n are parallel or orthogonal:  <nu, n> =", (nu.H * n)[0], ", |nu| |n| =", sp.sqrt((nu.H * nu)[0] * (n.H * n)[0]))
    # complex frame: g fixes e1, e2 and sends n to e3
    g = sp.Matrix.hstack(sp.Matrix([1, 0, 0]), sp.Matrix([0, 1, 0]), n).inv()
    ga = [g * v for v in a]
    gb = [(v.T * g.inv()).T for v in bb]  # covectors transform with the inverse
    onB = [p for p in itertools.permutations(range(3)) if all(ga[i][p[i]] != 0 for i in range(3))]
    onBt = [p for p in itertools.permutations(range(3)) if all(gb[i][p[i]] != 0 for i in range(3))]
    print("complex frame g (g e1 = e1, g e2 = e2, g n = e3): monomials of B on:", len(onB), " of Bt on:", len(onBt))
    # numerical sanity only: smallest sum of |monomials of B|^2 + |monomials of Bt|^2 over unitary frames
    An = np.array(A.tolist(), float)
    Bn = np.array(Bm.tolist(), float)
    lam = []
    for i in range(3):
        for j in range(3):
            m = np.zeros((3, 3), complex)
            if i < j:
                m[i, j], m[j, i] = 1, -1
            elif i > j:
                m[i, j] = m[j, i] = 1j
            else:
                m[i, i] = 1j
            lam.append(m)

    def cost(th):
        u = expm(sum(t * m for t, m in zip(th, lam, strict=True)))
        x, yv = u @ An, u.conj() @ Bn
        return sum(abs(np.prod([m[p[i], i] for i in range(3)])) ** 2 for m in (x, yv) for p in itertools.permutations(range(3)))

    rng = np.random.default_rng(1)
    best = min(minimize(cost, rng.normal(size=9) * 2, method="BFGS").fun for _ in range(40))
    print(f"numerical sanity: smallest value over unitary frames from 40 starts: {best:.3e} (as stored: {cost(np.zeros(9)):.3e})")


if __name__ == "__main__":
    main()

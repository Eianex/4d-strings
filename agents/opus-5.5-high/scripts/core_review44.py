"""core-review44: exact signs of the second derivation of Lemma 5 (first order in Q).

Conserved leg tensor T'(theta), theta in Lambda^2 C^D, on a heavy string x at p1, seen through
the exchange of one graviton (Q null, Q.p1 = Q.p2 = 0) with a heavy string y at p2.
Identity tested, traced over y:   -T'_[w,theta] C(s) + [T'_theta, dV] = 0,
  w = p1^Q / M1^2,  C = s^2 - M1^2 M2^2/(D-2),
  dV = i s (Q^p2).Sigma + i M2^2/(D-2) (Q^p1).Sigma,  Sigma = J + T'.
All numbers are Gaussian rationals (sympy); nothing is rounded.
"""
import itertools

import sympy as sp

I = sp.I


def wedge(a, b, eta):
    """(a^b) v = a (b.v) - b (a.v)."""
    return a * (b.T * eta) - b * (a.T * eta)


def comm(a, b):
    return a * b - b * a


def zero(m):
    return sp.simplify(m) == sp.zeros(*m.shape)


def kron(a, b):
    return sp.kronecker_product(a, b)


def test(D, coef):
    """x carries (spin one) x (a vector index of Lorentz); T' = coef * S.

    With i G_theta = theta: S_theta = -i theta on the index, J = S + s1 at rest (rotations only).
    """
    eta = sp.diag(-1, *[1] * (D - 1))
    one = sp.eye(D)
    M1, M2 = sp.Integer(1), sp.Integer(3)
    p1 = sp.Matrix([M1] + [0] * (D - 1))
    # Q = (0,1,i,0..), k = (0,a,ia,b,..) is orthogonal to Q
    Q = sp.Matrix([0, 1, I] + [0] * (D - 3))
    k = sp.Matrix([0, 2, 2 * I, 4] + [0] * (D - 4))
    p2 = k + sp.Matrix([5] + [0] * (D - 1))  # E^2 - 16 = 9
    dot = lambda a, b: (a.T * eta * b)[0]
    assert dot(p2, p2) == -M2**2 and dot(Q, p1) == dot(Q, p2) == dot(Q, Q) == 0
    s = dot(p1, p2)
    w = wedge(p1, Q, eta) / M1**2
    assert w * p1 == Q and (w * Q).is_zero_matrix
    P = one + p1 * (p1.T * eta) / M1**2  # projector on the rest space of p1

    def S(th):
        return kron(one, -I * th)

    def J(th):  # total spin at rest: it reads only the part of theta orthogonal to p1
        r = P * th * P
        return kron(-I * r, one) + kron(one, -I * r)

    def T(th):
        return coef * S(th)

    def Sig(th):
        return J(th) + T(th)

    C = s**2 - M1**2 * M2**2 / sp.Integer(D - 2)
    dV = I * s * Sig(wedge(Q, p2, eta)) + I * M2**2 / sp.Integer(D - 2) * Sig(wedge(Q, p1, eta))
    ok = True
    for a, b in itertools.combinations(range(D), 2):
        th = wedge(one[:, a], one[:, b], eta)
        r = P * th * P
        # covariance: i [J_phi, T_theta] = T_[phi,theta] for rotations phi
        f = wedge(one[:, 1], one[:, 2], eta)
        assert zero(I * comm(J(f), T(th)) - T(comm(f, th))), r
        ok &= zero(-C * T(comm(w, th)) + comm(T(th), dV))
    return ok


if __name__ == "__main__":
    for D in (4, 5):
        for c in (0, -1, 1, sp.Rational(1, 2), -2):
            print("D =", D, " T' =", c, "x S :", "allowed" if test(D, c) else "excluded")
        # the only survivor, T' = -S, is a finite representation of Lorentz: not hermitian
        eta = sp.diag(-1, *[1] * (D - 1))
        b = -I * wedge(sp.eye(D)[:, 0], sp.eye(D)[:, 1], eta)
        r = -I * wedge(sp.eye(D)[:, 1], sp.eye(D)[:, 2], eta)
        print("   S hermitian: rotation", r == r.H, " boost", b == b.H)
        n = -I * wedge(sp.eye(D)[:, 1] + I * sp.eye(D)[:, 2], sp.eye(D)[:, 0] + sp.eye(D)[:, 3], eta)
        print("   S on a null pair: nilpotent", (n**D).is_zero_matrix, " normal", zero(comm(n, n.H)))

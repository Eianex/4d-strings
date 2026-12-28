# ruff: noqa: E501, E741
r"""One-loop mass of the twisted scalars of the D = 8, order 3 string at ANY point of its nine-dimensional space  (task origin-19, point 2).

Twisted scalars (243, by the Heisenberg group of translations they have one common mass at every point).  On the torus with two twist fields the momentum of the lattice N (signature (18, 2))
runs with a new modulus T(z), the period of the triple cover:
    F(z) = (1/3) sum_{a,b mod 3} G(z + a tau + b),   G = U(z) sum_{p in N} q_T^{p_L^2/2} conj( q_T^{p_R^2/2} (al + be p_R^2) ).
U, al, be do not know the point of the space.  They follow from the letters at SU(9)^2 x U(1)^2, where N = E8 + E8 + (A2 + A2(-1)); then the point SU(3)^9 is a prediction (control).
T: c(T)/a(T) = Theta_{A2+1}(z p)/Theta_{A2}(z p), a and c the cubic theta functions.
Run: python FILE check
"""
import sys

import e6_vacuum_energy as ve
import numpy as np
from nosusy_z3_masses import plane, theta1
from nosusy_z3_model import AL, WL
from origin18_masses import A8, Golay, func, right
from scipy.special import hyp2f1

PI = np.pi
RHO = (AL[0] + AL[1]) / 3                                              # turn of a plane as a shift: norm 2/9
Z3 = np.zeros(3)


def cubic(T):
    """[Theta_{A2 + k w}(T)], k = 0, 1 (1 and 2 are equal), and the same with x^2 inserted."""
    m = np.arange(-14, 15)
    a, b = (x.ravel() for x in np.meshgrid(m, m, indexing="ij"))
    out = []
    for k in (0, 1):
        x = a[:, None] * AL[0] + b[:, None] * AL[1] + k * WL
        n = np.round(3 * (x * x).sum(1)) / 3
        u, c = np.unique(n[n < 40], return_counts=True)
        q = np.exp(1j * PI * np.asarray(T)[..., None] * u)
        out.append(((q * c).sum(-1), (q * c * u).sum(-1)))
    return out


def modulus(s):
    """T from s = c(T)/a(T) (c with 3 q^(1/3) + ...), modulo Gamma(3)."""
    x = s**3
    T = 1j / np.sqrt(3) * hyp2f1(1 / 3, 2 / 3, 1, 1 - x) / hyp2f1(1 / 3, 2 / 3, 1, x)
    # cube root: T -> T + n; the series is safe after T -> -1/T for small Im T, so compare there
    best, err = T, np.full(T.shape, np.inf)
    for n in (-1, 0, 1):
        e = np.abs(ratio(T + n) - s)
        best, err = np.where(e < err, T + n, best), np.minimum(e, err)
    return best, err


def ratio(T):
    T = np.asarray(T, complex)
    lo = T.imag < .6
    out = np.empty(T.shape, complex)
    if (~lo).any():
        c = cubic(T[~lo])
        out[~lo] = c[1][0] / c[0][0]
    if lo.any():                                                       # Weil representation of A2: S = (1/sqrt3) (1, 2; 1, -1) on (0, 1)
        c = cubic(-1 / T[lo])
        out[lo] = (c[0][0] - c[1][0]) / (c[0][0] + 2 * c[1][0])
    return out


S3 = np.array([[1, 2], [1, -1]]) / np.sqrt(3)                         # Weil representation on the classes 0 and +-1


def blocks(z, tau):
    """At the points z (not reduced): T, U = [Theta_A2(z rho)/Theta_A2(T)]^9 / (theta_1(z)/theta_1')^2 / eta^24, and al, be of the right side (before the conjugation, divided by the same theta_1^2 and eta^12)."""
    z = np.asarray(z, complex).ravel()
    pl = plane(AL, WL, z[:, None] * RHO, tau, Z3, Z3)
    T, err = modulus(pl[1] / pl[0])
    assert err.max() < 1e-5, err.max()
    th = thetas(T)
    R = right((1, 1, -1), z, tau)
    r = [sum(R[tuple((x + j) % 3 for x in (0, k, 2 * k))] for j in range(3)) for k in (0, 1)]
    det = th[0][0] * th[1][1] - th[1][0] * th[0][1]
    t2 = theta1(z, tau)**2
    e = complex(np.asarray(ve.eta(tau)).ravel()[0])
    al, be = (r[0] * th[1][1] - r[1] * th[0][1]) / det, (r[1] * th[0][0] - r[0] * th[1][0]) / det
    return T, (pl[0] / th[0][0])**9 / t2 / e**24, al / t2 / e**12, be / t2 / e**12


def thetas(T):
    """[(Theta_k, sum x^2 q^(x^2/2))] of the classes k = 0, 1 of A2, also for small Im T."""
    T = np.asarray(T, complex)
    lo = T.imag < .6
    x = np.where(lo, -1 / T, T)
    c = np.array(cubic(x))                                             # (class, insertion, points)
    out = c.copy()
    # Theta_k(T) = (i/T) S Theta(-1/T);  sum x^2 q^(x^2/2) = Theta'/(pi i)
    f = 1j / T
    v0, v1 = np.tensordot(S3, c[:, 0], 1), np.tensordot(S3, c[:, 1], 1)
    out[:, 0] = np.where(lo, f * v0, c[:, 0])
    out[:, 1] = np.where(lo, f * (v1 / T**2) - f * v0 / T / (1j * PI), c[:, 1])
    return out


def words():
    """Lattice N at the point SU(3)^9: words (right class k; nine left classes)."""
    return [((w[1] - w[0]) % 3, w[3:]) for w in Golay().W if w[:3].sum() % 3 == 0 and w[0] == 0]


def check(tau=.13 + 1.07j):
    z = np.array([.21 + .17j, .37 + .05j, -.12 + .4j, .43 + .33j])
    for S in (A8(), Golay()):
        sc = [x for x in S.scalars if x[0] == (1, 1, -1)][:1]
        F = func(S, sc, z, tau)[:, 0]
        tot = 0
        for a in range(3):
            for b in range(3):
                T, U, al, be = blocks(z + a * tau + b, tau)
                th = thetas(T)
                rr = [np.conj(al * th[k][0] + be * th[k][1]) for k in (0, 1)]
                if S.name == "SU(3)^9":
                    N = sum(rr[min(k, 1)] * th[1][0]**int((w != 0).sum()) * th[0][0]**int((w == 0).sum()) for k, w in words())
                else:
                    e4 = th[0][0]**4 + 8 * th[0][0] * th[1][0]**3
                    N = e4**2 * (th[0][0] * rr[0] + 2 * th[1][0] * rr[1])
                tot = tot + U * N / tau.imag**3 / 3
        print(S.name, "F from the letters", F.round(6), "ratio", (tot / F).round(8))


if __name__ == "__main__":
    if sys.argv[1:] == ["check"]:
        check()

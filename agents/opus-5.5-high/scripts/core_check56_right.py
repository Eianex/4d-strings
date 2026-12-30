# ruff: noqa: E501, E741
r"""CORE-60, second route to M56, right side: the turn as a real rotation of the E6 lattice (not as a shift), phases of the turned sectors from modular invariance.

R_c(a,b)(tau, nu) = trace over the right movers of sector a, class c of E6* / E6, with the turn to the power b inserted (vector minus spinor; nu = helicity of the fermions).
Only R_c(0,b) is written down (sum over the lattice vectors that the rotation fixes, times modes).  Every other one follows from
    R_c(a,b+a)(tau) = e(-2c^2/3 + a^2 v/2) R_c(a,b)(tau+1),   R_c(b,-a)(-1/tau, -nu/tau) = (-i tau)^-1 e(nu^2/2tau) 3^-1/2 sum_c' e(4cc'/3 - abv) R_c'(a,b)(tau, nu)
(v = V^2 of the left shift), which is what the left lattice sums need.  table(v) divides by the Fock trace of the sector: the quotient is the trace of the turn on the fixed points.
Run: python core_check56_right.py     (self test, v = norm of the shift of M56)
"""
import cmath
import itertools
from fractions import Fraction as Q
from functools import lru_cache

import numpy as np

PHI = (Q(1, 6), Q(1, 6), Q(-1, 3))
e = lambda x: cmath.exp(2j * cmath.pi * float(x))   # noqa: E731


# ---------- the rotation, as an integer matrix ----------
def e6():
    """Cartan matrix of E6 and an element of its Weyl group with eigenvalues e(+-1/6) twice and e(+-1/3)"""
    C = 2 * np.eye(6, dtype=int)
    for i, j in ((0, 1), (1, 2), (2, 3), (3, 4), (2, 5)):
        C[i, j] = C[j, i] = -1
    R = [np.eye(6, dtype=int) - np.outer(np.eye(6, dtype=int)[i], C[i]) for i in range(6)]    # columns = images of simple roots
    want = np.array([1, -1, 2, -1, 2, -1, 1])                                                 # (x^2 - x + 1)^2 (x^2 + x + 1)
    g = np.random.default_rng(0)
    while True:
        w = np.eye(6, dtype=int)
        for i in g.integers(0, 6, 30):
            w = w @ R[i]
        if np.abs(np.poly(w) - want).max() < 1e-6:
            assert (w.T @ C @ w == C).all() and (np.linalg.matrix_power(w, 6) == np.eye(6)).all()
            return C, w


def fixed_plane():
    """vectors of E6 + class c fixed by the cube of the turn: Counter of norms (up to 14), and the check that p.w^3 p is even on E6 (no doubling of the order)"""
    C, w = e6()
    w3, Ci = np.linalg.matrix_power(w, 3), np.linalg.inv(C)
    assert all(int(np.eye(6, dtype=int)[i] @ C @ w3[:, i]) % 2 == 0 for i in range(6))
    a, n = 3 * Ci[0], 7
    basis = np.array([[int(x) for x in v] for v in kernel(w3 - np.eye(6, dtype=int))])
    assert len(basis) == 2
    out = {}
    for c in range(3):                                                  # points x of E6 + c a / 3 on the plane: x = basis combination with coefficients in Z/3
        s = {}
        for i, j in itertools.product(range(-3 * n, 3 * n + 1), repeat=2):
            x = i * basis[0] + j * basis[1]
            if ((x - c * np.round(a).astype(int)) % 3 == 0).all():
                q = Q(int(x @ C @ x), 9)
                if q <= 14:
                    s[q] = s.get(q, 0) + 1
        out[c] = s
    return out


def kernel(A):
    import sympy as sp
    K = sp.Matrix(A).nullspace()
    B = np.array([[Q(int(sp.fraction(x)[0]), int(sp.fraction(x)[1])) for x in k] for k in K])
    # integral basis of the pure sublattice, by search among small vectors
    C, _ = e6()
    small = [np.array(x) for x in itertools.product(range(-3, 4), repeat=6) if any(x) and not (A @ np.array(x)).any()]
    small.sort(key=lambda x: int(x @ C @ x))
    u = small[0]
    v = next(x for x in small if np.linalg.matrix_rank(np.array([u, x])) == 2)
    assert len(B) == 2 and int(u @ C @ u) == 4 and int(v @ C @ v) == 4 and abs(int(u @ C @ v)) == 2    # sqrt2 A2
    return u, v


# ---------- numbers ----------
@lru_cache(None)
def plane(c, tau):
    """sum of q^(k^2/2) over the vectors of E6 + c in the plane that the cube leaves still: sqrt2 (A2 + c w)"""
    s = 0
    for m, n in itertools.product(range(-25, 26), repeat=2):
        x, y = m + Q(c, 3), n + Q(2 * c, 3)                             # fundamental weight of A2 = (2a1 + a2)/3 up to a root
        k2 = 2 * 2 * (x * x - x * y + y * y)
        s += cmath.exp(1j * cmath.pi * tau * float(k2))
    return s


@lru_cache(None)
def eta(tau):
    q = cmath.exp(2j * cmath.pi * tau)
    r = cmath.exp(2j * cmath.pi * tau / 24)
    for n in range(1, 600):
        r *= 1 - q**n
        if abs(q)**n < 1e-19:
            break
    return r


@lru_cache(None)
def boson(a, b, phi, tau):
    """one turned plane: modes n + t with phase e(b phi), n + 1 - t with e(-b phi); t = a phi mod 1; for t = 0 without momentum"""
    q, t = cmath.exp(2j * cmath.pi * tau), (a * phi) % 1
    r = cmath.exp(2j * cmath.pi * tau * float(Q(-1, 12) + t * (1 - t) / 2))
    for n in range(600):
        for m, s in ((n + t, 1), (n + 1 - t, -1)):
            if m > 0:
                r /= 1 - cmath.exp(2j * cmath.pi * tau * float(m)) * e(s * b * phi)
        if abs(q)**n < 1e-19:
            break
    return r


def fermion(a, b, tau, nu):
    """vector minus spinor class of SO(8) moved by a s, s = (0, PHI); GSO: s keeps the spinors with an even number of minus signs"""
    f = [0., *map(float, PHI)]
    tot = 0
    for half, sign in ((0., 1), (.5, -1)):
        z = []
        for i in range(4):                                              # sums with and without (-1)^n, then projection
            z.append([sum((-1)**(n * k) * cmath.exp(1j * cmath.pi * tau * (n + half + a * f[i])**2) * e(b * f[i] * (n + half + a * f[i])) * (cmath.exp(2j * cmath.pi * nu * (n + half)) if i == 0 else 1) for n in range(-30, 31)) for k in (0, 1)])
        A, B = np.prod([x[0] for x in z]), np.prod([x[1] for x in z])
        tot += sign * (A - B if sign > 0 else A + B) / 2                # V: odd sum of n; S: even sum of n (r = n + 1/2)
    return tot / eta(tau)**4


def fock(a, b, c, tau, nu):
    """trace over the modes of sector a; in sector 3 the plane 3 has momentum, moved only by the powers b = 0, 3 (then without the factor of the number of fixed points)"""
    r = fermion(a, b, tau, nu) / eta(tau)**2
    for f in PHI:
        r *= boson(a, b, f, tau)
    return r


def explicit(b, c, tau, nu):
    b %= 6
    assert b
    if b == 3:
        return fock(0, 3, c, tau, nu) * plane(c, tau)
    return fock(0, b, c, tau, nu) if c == 0 else 0.


def R(a, b, c, tau, nu, v):
    if a == 0:
        return explicit(b, c, tau, nu)
    if abs(b) >= abs(a):
        s = 1 if b * a > 0 else -1                                      # b -> b - s a
        if s > 0:
            return e(Q(-2 * c * c, 3) + a * a * v / 2) * R(a, b - a, c, tau + 1, nu, v)
        return e(Q(2 * c * c, 3) - a * a * v / 2) * R(a, b + a, c, tau - 1, nu, v)
    t = -1 / tau
    return (-1j * tau) * cmath.exp(-1j * cmath.pi * nu * nu / tau) / 3**.5 * sum(e(Q(-4 * c * k, 3) + a * b * v) * R(b, -a, k, t, -nu / tau, v) for k in range(3))


POINTS = ((0.13 + 0.97j, 0.21 + 0.05j), (-0.22 + 1.13j, 0.37 - 0.11j), (0.31 + 0.88j, -0.12 + 0.2j))


def table(v, tol=1e-8):
    """{(a, c): [trace of the turn^b on the fixed points, b = 0..5]} for the sectors without momentum (a = 1, 2, 4, 5; a = 3 only for b not 0, 3)"""
    out = {}
    for a in (1, 2, 3, 4, 5):
        for c in range(3):
            row = []
            for b in range(6):
                if a == 3 and b % 3 == 0:
                    row.append(None)
                    continue
                q = [R(a, b, c, t, n, v) / fock(a, b, c, t, n) for t, n in POINTS]
                assert max(abs(x - q[0]) for x in q) < tol, (a, b, c, q)
                q2 = [R(a, b + 6, c, t, n, v) / fock(a, b, c, t, n) for t, n in POINTS[:1]]       # another path of S and T
                row.append((q[0], q2[0]))
            out[a, c] = row
    return out


if __name__ == "__main__":
    print("vectors fixed by the cube of the turn, by class:", {c: dict(sorted(s.items())[:3]) for c, s in fixed_plane().items()})
    T = table(Q(0))
    for k, r in T.items():
        print(k, [None if x is None else np.round(x, 5) for x in r])

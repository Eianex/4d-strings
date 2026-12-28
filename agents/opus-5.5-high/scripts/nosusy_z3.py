# ruff: noqa: E501, E741
r"""One-loop energy of chiral strings without supersymmetry, tachyons or cubic couplings  (task nosusy-cubic).

SO(16) x SO(16) on the SU(3)^3 torus divided by the RIGHT turn phi = (1/3, 1/3, -2/3) with a left gauge shift v, 3 v in the lattice, v^2 = 2/3 mod 2/3.  No torus modulus is left.
Z = (Z_11 + sum over the four images of Z_1g + the same for g^2) / 3;  Z_1g = trace with the turn in the unturned sector, a function of Gamma_0(3).
Checks: Z_1g(tau + 1) = Z_1g(tau), modular invariance of the sum, whole N_b - N_f equal to the count of nosusy_letters.py.
Run: python FILE
"""
import numpy as np
from nosusy_torus import W, Z, energy


N = np.arange(-9, 10)


def th(a, z, tau):
    """theta_1..4 (index a) at z, sums."""
    s = .5 if a in (1, 2) else 0.
    k = N + s
    x = np.exp(1j * np.pi * tau[..., None] * k * k + 2j * np.pi * k * (z + (.5 if a in (1, 4) else 0.)))
    return x.sum(-1)


def chars(z, tau):
    """O, V, S, C of SO(2n) with charges z, without 1/eta^n.  S: even number of minus signs of the weights 1/2."""
    p = {a: np.prod([th(a, x, tau) for x in z], axis=0) for a in (1, 2, 3, 4)}
    p1 = p[1] * (-1j) ** len(z)                                       # theta_1 has a factor i from the half shift
    return (p[3] + p[4]) / 2, (p[3] - p[4]) / 2, (p[2] + p1) / 2, (p[2] - p1) / 2


def eta(tau):
    n = np.arange(-9, 10)
    return ((-1.) ** n * np.exp(1j * np.pi * tau[..., None] * (6 * n + 1) ** 2 / 12)).sum(-1)


def z1g(tau, v, k=1):
    v1, v2 = (np.array(x) * k for x in v)
    phi = np.array([1, 1, -2]) / 3 * k
    A, B = chars(v1, tau), chars(v2, tau)
    m = -np.conj(tau)                                                  # conj f(tau, z) = f(-conj tau, -z)
    o, vv, s, c = chars(np.r_[0., phi], m)
    O, V, S, C = range(4)
    f = vv * (A[O] * B[O] + A[S] * B[S]) + o * (A[V] * B[C] + A[C] * B[V]) - s * (A[O] * B[S] + A[S] * B[O]) - c * (A[V] * B[V] + A[C] * B[C])
    n = np.stack(np.meshgrid(*[np.arange(-6, 7)] * 2, indexing="ij"), -1).reshape(-1, 2)
    a2 = np.exp(2j * np.pi * tau[..., None] * (n[:, 0] ** 2 + n[:, 1] ** 2 - n[:, 0] * n[:, 1])).sum(-1)
    e, eb = eta(tau), eta(m)
    left = a2**3 / e ** (16 + 2 + 6)                                   # gauge fermions, two space directions, torus
    right = 1 / eb ** (4 + 2)
    for p in phi:                                                      # chiral boson pair turned by p
        right = right * 2 * np.sin(np.pi * p) * eb / -th(1, p, m)      # -th(1, .) = theta_1
    return f * left * right


def total(v):
    def f(tau, _=None):
        tau = np.asarray(tau, complex)
        out = Z(tau, W)
        for k in (1, 2):
            out = out + z1g(tau, v, k)
            for j in range(3):
                t = -1 / (tau + j)
                out = out + z1g(t, v, k) * np.abs(tau + j) ** 2 * 1.
        return out / 3
    return f


def massless(v):
    """N_b - N_f from the three kinds of sectors, each at a tau2 where it has converged without rounding errors."""
    t = np.arange(48) / 48 + 3j
    turned = np.arange(48) / 48 + 5j
    one = sum(z1g(t, v, k).real.mean() for k in (1, 2))
    two = sum((np.abs(turned + j) ** 2 * z1g(-1 / (turned + j), v, k)).real.mean() for k in (1, 2) for j in range(3))
    return (-1968 + one + two) / 3


if __name__ == "__main__":
    z8 = [0.] * 8
    u = [1 / 3, 1 / 3, -2 / 3, *[0.] * 5]
    for name, (v, count) in {"(1,1,-2,0^5)/3 ; 0": ((u, z8), -852), "(1,1,0^6)/3 ; (2,0^7)/3 ": (([1 / 3, 1 / 3, *[0.] * 6], [2 / 3, *[0.] * 7]), -996),
                             "(1,1,-2,0^5)/3 ; (1,1,-2,1,1,-2,0,0)/3": ((u, [*u[:3], *u[:3], 0., 0.]), -1152)}.items():
        p = np.array([.13 + 1.07j])
        g, n = total(v), massless(v)
        b = [g(p)[0], g(p + 1)[0], g(-1 / p)[0] * abs(p[0]) ** 2]
        assert max(abs(b[0] - b[1]), abs(b[0] - b[2])) < 1e-6 * abs(b[0]) and abs(n - count) < .3, (b, n)
        i = energy(None, 24, 24, 3.2, g, count)
        print(name, "| N_b - N_f", round(float(n), 2), "lattice count", count, "| I", round(float(i), 3), "V/M_s^4", round(float(-i / 2 / (2 * np.pi) ** 4), 5),
              "| other nodes and cut", round(float(energy(None, 20, 30, 2.8, g, count)), 3), flush=True)

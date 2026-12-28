# ruff: noqa: E501, E741
r"""Why no scalar of a D = 8 string with one plane turned by 120 degrees gets a mass from the smooth part at one loop  (task origin-18).

Every scalar is J(z) psi(zbar): J a left field of weight 1, psi the fermion of the turned plane written in the letters (e1 H1 + e2 H2 + e3 H3)/sqrt3.  In the ghost picture 0 it is
J dZbar.  In a sector where the plane is turned, u = (a tau + b)/3, both sides are fixed by their poles:
    S_u(z) = theta1(z + u) theta1'(0) / (theta1(z) theta1(u)) e(a z/3),   <dZ dZbar> = -S_u'(z),   <J J*> = -S_u'(z) + j_u S_u(z),   j_u = one-point function of the charge q.
    F(z) = sum over the eight u of  c_u [ -S_u' + j_u S_u ] conj(-S_u').
conj(S_u') is a total derivative, so the first term integrates to 0 and the second to pi j_u conj(s_u), s_u = constant term of S_u.  The sector u = 0 is the supersymmetric string: zero.
`universal` checks F point by point: c_u from the closed formula of the vacuum energy (origin11_v8.py), j_u solved from more points than unknowns.
`quadrature` integrates |S_u'|^2 over the torus.
Run: python FILE
"""
import numpy as np
from nosusy_z3_masses import theta1
from origin11_v8 import FS
from origin11_v8 import F as FT
from origin18_masses import FAC, SIGNS, A8, Golay, current, func

PI = np.pi
US = [(0, 1), (1, 0), (1, 1), (1, 2)]


def dtheta1(z, tau):
    n = np.arange(-9, 9) + .5
    x = 2j * PI * n
    s = (-1.)**(n - .5) * np.exp(1j * PI * tau * n * n + x * np.asarray(z, complex)[..., None])
    return s.sum(-1), (x * s).sum(-1)


def S(z, tau, a, b):
    """(S_u, S_u')."""
    u = (a * tau + b) / 3
    t, d = dtheta1(z + u, tau)
    p, e = dtheta1(z, tau)
    k = dtheta1(np.zeros(1), tau)[1][0] / dtheta1(np.array([u]), tau)[0][0] * np.exp(2j * PI * a * z / 3)
    f = k * t / p
    return f, f * (d / t - e / p + 2j * PI * a / 3)


def weights(tau):
    """c_u of the four sectors (u and -u together), times tau2^-3."""
    return np.array([2 / 3 * FT(tau), *[2 / 3 * FS(tau + b) for b in range(3)]]) / tau.imag**3


def universal(tau=.13 + 1.07j):
    z = (np.array([.21 + .17j, .37 + .05j, -.12 + .4j, .45 + .33j, .08 + .22j, .3 + .5j, .49 + .1j, .15 + .47j, .26 + .33j, -.3 + .29j, .4 + .43j, -.41 + .11j, .05 + .5j, -.22 + .19j, .33 + .27j, -.05 + .31j]))
    c = weights(tau)
    f = [S(z, tau, a, b) for a, b in US]
    m = [S(-z, tau, a, b) for a, b in US]
    even = np.array([(abs(y[1])**2 + abs(w[1])**2) / 2 for y, w in zip(f, m, strict=True)]).T
    base = even @ c
    odd = np.array([-(y[0] * np.conj(y[1]) + w[0] * np.conj(w[1])) / 2 for y, w in zip(f, m, strict=True)]).T
    out = {}
    for T in (Golay(), A8()):
        sc = [next(x for x in T.scalars if x[0] == e) for e in SIGNS] if T.name == "SU(3)^9" else T.scalars
        v, cur = func(T, sc, z, tau), current(T, sc, tau)
        for k, x in enumerate(sc):
            sol, *_ = np.linalg.lstsq(np.c_[even, odd], v[:, k], rcond=None)
            j = sol[4:]
            r = np.abs(np.c_[even, odd] @ sol - v[:, k]).max() / np.abs(v[:, k]).max()
            print(x[2], x[0], "c_u / closed formula", np.round(sol[:4] / c, 8), "c_u j_u", np.round(j, 4))
            s0 = [np.conj(S(np.array([1e-4, -1e-4]), tau, a, b)[0].sum() / 2) for a, b in US]
            out[T.name, x[2], x[0]] = float(r), float(np.abs(v[:, k] - base).max() / np.abs(v[:, k]).max()), float((PI * np.array(j) @ np.array(s0)).real), float(-2 * PI**3 * cur[k] / tau.imag)
    return out


def quadrature(tau, a, b, n):
    """int d^2z |S_u'|^2 with |z|^-4 continued analytically: subtract |wp|^2, whose integral is -pi^2/tau2; midpoints, n x n."""
    x = (np.arange(n) + .5) / n
    z = (x[:, None] + x[None] * tau - .5 - tau / 2).ravel()
    p, e = dtheta1(z, tau)
    k = np.arange(-9, 9) + .5
    d2 = ((-1.)**(k - .5) * (2j * PI * k)**2 * np.exp(1j * PI * tau * k * k + 2j * PI * k * z[:, None])).sum(-1)
    w = (e / p)**2 - d2 / p - PI / tau.imag
    s = S(z, tau, a, b)[1]
    h = 1e-3 * np.exp(2j * PI * (np.arange(8) + .5) / 8)
    p1, e1 = dtheta1(h, tau)
    c0 = ((e1 / p1)**2 - ((-1.)**(k - .5) * (2j * PI * k)**2 * np.exp(1j * PI * tau * k * k + 2j * PI * k * h[:, None])).sum(-1) / p1 - PI / tau.imag).mean()
    s1 = (-S(h, tau, a, b)[1]).mean()
    al = np.conj(s1 - c0)                                                          # |S'|^2 - |w|^2 = 2 Re(al w) + bounded; w integrates to 0
    return float(tau.imag * (abs(s)**2 - abs(w)**2 - 2 * (al * w).real).mean() - PI**2 / tau.imag)


if __name__ == "__main__":
    assert abs(theta1(np.array([.1]), 1j)[0] - .1) < .01
    print("relative misfit with j_u solved | without the j_u term | tau2^-1 G predicted = pi sum j_u conj(s_u) | from the current, -2 pi^3 <q.L R.L>/tau2")
    for k, v in universal().items():
        print("  ", k, *(f"{x:.3e}" for x in v))
    for tau in (.13 + 1.07j, .4 + 1.5j):
        for u in US:
            print("int |S_u'|^2, u =", u, "tau", tau, [round(quadrature(tau, *u, n), 5) for n in (40, 80, 160, 320)])
    print("mass per unit of the current: smooth", round(-2 * PI**3 * FAC, 5), "= 3/(2 pi) =", round(1.5 / PI, 5))

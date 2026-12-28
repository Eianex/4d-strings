# ruff: noqa: E501, E741
r"""One-loop energy of SO(16) x SO(16) on three equal two-tori T = B + i A, shape U = exp(2 pi i/3)  (task nosusy-cubic).

In a symmetric Z3 quotient V(T) = V_torus(T)/3 + constant: every turned sector turns all three planes and does not see T.  V = -(M^4/2) I, I = int_F d^2tau / tau2^3 Z,
Z -> N_b - N_f for tau2 -> infinity.  Run: python FILE
"""
import numpy as np

W = np.exp(2j * np.pi / 3)


def theta(q8):
    """theta2, 3, 4 and eta from q8 = exp(i pi tau / 4)."""
    n = np.arange(-9, 10)
    q = q8[..., None]
    t2, t3, t4 = (q ** ((2 * n + 1) ** 2)).sum(-1), (q ** (4 * n**2)).sum(-1), ((-1.0) ** n * q ** (4 * n**2)).sum(-1)
    return t2, t3, t4, (t2 * t3 * t4 / 2) ** (1 / 3)


def chars(t, n):
    """O, V, S (= C as functions) of SO(2n) without the 1/eta^n."""
    t2, t3, t4 = t
    return (t3**n + t4**n) / 2, (t3**n - t4**n) / 2, t2**n / 2


def matter(tau):
    """Left times right fermion characters over eta^24 etabar^12; phases of the cube roots cancel in |eta| and eta^24."""
    *t, _ = theta(np.exp(1j * np.pi * tau / 4))
    O, V, S = chars(t, 8)
    o, v, s = (np.conj(x) for x in chars(t, 4))
    eta24 = (t[0] * t[1] * t[2] / 2) ** 8
    eta12b = np.conj((t[0] * t[1] * t[2] / 2) ** 4)
    return (v * (O * O + S * S) + o * 2 * V * S - s * 2 * O * S - s * (V * V + S * S)) / (eta24 * eta12b)


def torus(tau, T, cut=9.0, box=5, a2=0, b2=0):
    """Two-torus sum; a2, b2 = 1 insert |p_L|^2/2 and |p_R|^2/2, the mean of one squared component."""
    m = np.stack(np.meshgrid(*[np.arange(-box, box + 1)] * 4, indexing="ij"), -1).reshape(-1, 4)
    a, b = W * m[:, 0] - m[:, 1], m[:, 2] + W * m[:, 3]
    pl = np.abs(a + T * b) ** 2 / (2 * T.imag * W.imag)
    pr = pl - 2 * (m[:, 0] * m[:, 2] + m[:, 1] * m[:, 3])
    k = pl + pr < cut * 2
    pl, pr = pl[k], pr[k]
    f = (pl / 2) ** a2 * (pr / 2) ** b2
    return np.array([np.exp(1j * np.pi * (x * pl - np.conj(x) * pr)) @ f for x in tau.ravel()]).reshape(tau.shape)


def Z(tau, T):
    return (matter(tau) * torus(tau, T) ** 3)


def second(tau, same):
    """Second-order change of Z at the SU(3)^3 point for a boost eps^2 that mixes one left and one right direction of the torus, of the same plane or not:
    weight exp(-2 pi tau2 d), d = 2 eps x y + eps^2 (x^2 + y^2)."""
    f, fx, fy = (torus(tau, W, a2=a, b2=b) for a, b in ((0, 0), (1, 0), (0, 1)))
    s = 2 * np.pi * tau.imag
    xy = torus(tau, W, a2=1, b2=1) * f * f if same else fx * fy * f
    return matter(tau) * (2 * s * s * xy - s * (fx + fy) * f * f)


def energy(T, n1=24, n2=24, top=2.5, Z=Z, limit=None, gap=1 / 3):
    """I(T), or the same integral of another function.  limit: exact N_b - N_f; then the tail includes the first massive level, exp(-2 pi gap tau2)."""
    x, w = np.polynomial.legendre.leggauss(n1)
    out = 0
    for t1, a in zip(x / 4 + 1 / 4, w / 4, strict=True):                  # tau1 in [0, 1/2], Z(-conj tau) = conj Z when summed with -B
        y, u = np.polynomial.legendre.leggauss(n2)
        lo = np.sqrt(1 - t1**2)
        t2, b = (y + 1) / 2 * (1 - lo) + lo, u / 2 * (1 - lo)
        f = (Z(t1 + 1j * t2, T).real + Z(-t1 + 1j * t2, T).real)
        out += a * (b * f / t2**3).sum()
    s, c = np.polynomial.legendre.leggauss(n2)
    t2, c = np.exp((s + 1) / 2 * np.log(top)), c / 2 * np.log(top)
    t1 = np.arange(32) / 32 - .5
    f = np.array([Z(t1 + 1j * y, T).real.mean() for y in t2])
    out += (c * t2 * f / t2**3).sum()
    if limit is None:
        return out + f[-1] / (2 * top**2)
    end = Z(t1 + 1j * top, T).real.mean() - limit
    return out + limit / (2 * top**2) + end / top**3 / (2 * np.pi * gap + 3 / top)


if __name__ == "__main__":
    p = np.array([.13 + 1.07j])
    for T in (W, .2 + 1.3j):
        z = [Z(p, T)[0], Z(p + 1, T)[0], Z(-1 / p, T)[0]]
        # Z / tau2^... : the four flat directions give tau2^-1 |eta|^-4, already in the measure
        print("T", np.round(T, 3), "Z(tau), T and S images", np.round(z, 6), "|tau|^2 factor", abs(z[2] / z[0]), abs(p[0]) ** -2)
    print("N_b - N_f at the SU(3)^3 point", round(float(Z(np.arange(32) / 32 + 3j, W).real.mean()), 3))
    for T in [W, *(-.5 + 1j * W.imag * r for r in (1.02, 1.1, 1.3, 1.6, 2.0)), *(x + 1j * W.imag for x in (-.45, -.4, -.25, 0.)), 1j]:
        i = energy(T)
        print("T", np.round(T, 4), "I", round(float(i), 5), "V/M_s^4", round(float(-i / 2 / (2 * np.pi) ** 4), 6), flush=True)
    for same in (True, False):
        i = energy(same, Z=second)
        print("second derivative term at the SU(3)^3 point, same plane" if same else "different planes", "I2", round(float(i), 3), "V2/M_s^4", round(float(-i / 2 / (2 * np.pi) ** 4), 5))
    print("control, fewer nodes", energy(W, 16, 16), "larger cut", energy(W, 24, 24, 3.0))

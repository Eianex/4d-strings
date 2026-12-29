# ruff: noqa: E501, E741
r"""One-loop vacuum energy of M50 as a function of the torus  (report core-m50.md)

M50 = M50's 36 pieces (a, b) of the order-six operation.  Where a and b are multiples of three the torus is not turned: those give (energy of SO(16) x SO(16) on the torus)/3.
All the others turn the three planes and do not see the torus: a constant.   V(T) = V_torus(T)/3 + V_turned.    V = -(1/2)(2 pi)^-4 I in units of M_s^4, I = int_F d^2tau/tau2^3 Z.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python core_m50_energy.py
"""
import itertools

import core_m50 as M
import nosusy_torus as N
import numpy as np
import turn_theorem_spectrum as T

UNIT = -.5 / (2 * np.pi)**4
rng = np.arange(-7, 8)


def th(tau, alpha, shift, beta):
    """sum over n of q^(n + alpha + shift)^2/2 exp(2 pi i beta (n + alpha + shift))"""
    x = rng + alpha + shift - np.round(alpha + shift)
    return np.exp(1j * np.pi * np.multiply.outer(tau, x**2) + 2j * np.pi * beta * x).sum(-1)


def lattice(tau, w, half, a, b, sign):
    """sum over P in (Z^n + half) + a w with (-1)^(sum of the integers) projected on sign: exp(2 pi i b w.P) q^(P^2/2)"""
    out = 0
    for e in (0, 1):
        z = np.ones(tau.shape, complex)
        for x in w:
            z = z * th(tau, half, a * x, b * x + e / 2)
        # exp(i pi e sum P) = (-1)^(e sum n) exp(i pi e sum(half + a w))
        out = out + z * np.exp(-1j * np.pi * e * sum(half + a * x for x in w)) * sign**e
    return out / 2


def eta(tau):
    q = np.exp(2j * np.pi * tau)
    return np.exp(2j * np.pi * tau / 24) * np.prod([1 - q**n for n in range(1, 40)], 0)


def e8(tau, w, a, b):
    return lattice(tau, w, 0., a, b, 1) + lattice(tau, w, .5, a, b, 1)


def fermions(tau, a, b):
    """right side: vectors minus one spinor of SO(8), shifted by a TW, phase exp(-2 pi i b TW.r), complex conjugated"""
    z = lattice(tau, M.TW, 0., a, b, -1) - lattice(tau, M.TW, .5, a, b, 1)
    return np.conj(z)


def piece(tau, a, b, v=M.V):
    """piece (a, b) without the torus momenta and without 1/6; the two space bosons are in the measure"""
    left = e8(tau, v[0], a, b) * e8(tau, v[1], a, b) / eta(tau)**16
    V2 = float((v**2).sum() - M.TW @ M.TW)
    z = left * fermions(tau, a, b) / np.conj(eta(tau))**4 * np.exp(-1j * np.pi * a * b * V2) / np.abs(eta(tau))**4
    if a % 3 == b % 3 == 0:
        return z / np.abs(eta(tau))**12
    q = 0
    for e in rng:
        x = e + .5 + a / 3
        q = q + np.exp(1j * np.pi * tau * x**2 + 2j * np.pi * (b / 3 + .5) * x)
    return z * (3 * np.abs(eta(tau) / q)**2)**3


def turned(tau, _=None, v=M.V):
    return sum(piece(tau, a, b, v) for a, b in itertools.product(range(6), repeat=2) if a % 3 or b % 3) / 6


def turned_energy(v=M.V, n=30, top=2.5):
    """integral of the turned part; the tail from its physical levels, steps of 1/6 in L0: constant + sum c_k exp(-2 pi k tau2/3) fitted between tau2 = 2 and 3.25"""
    from scipy.integrate import quad
    l, g = np.arange(64) / 64, 2 * np.pi / 3
    z0 = lambda y: turned(l + 1j * y, v=v).real.mean()  # noqa: E731
    ys = np.linspace(2., 3.25, 7)
    f = np.array([z0(y) for y in ys])
    A = np.stack([np.exp(-g * k * ys) for k in range(6)], 1)
    const = round(float(np.linalg.lstsq(A, f, rcond=None)[0][0]))
    c = np.linalg.lstsq(A[:, 1:], f - const, rcond=None)[0]
    x, w = np.polynomial.legendre.leggauss(n)
    cap = 0
    for t1, a in zip(x / 4 + .25, w / 4, strict=True):
        lo = np.sqrt(1 - t1 * t1)
        t2, b = (x + 1) / 2 * (1 - lo) + lo, w / 2 * (1 - lo)
        cap += a * (b * (turned(t1 + 1j * t2, v=v).real + turned(-t1 + 1j * t2, v=v).real) / t2**3).sum()
    t2 = 1 + (x + 1) / 2 * (top - 1)
    mid = (w / 2 * (top - 1) * np.array([z0(y) for y in t2]) / t2**3).sum()
    tail = const / (2 * top**2) + sum(q * quad(lambda y, k=k: np.exp(-g * (k + 1) * y) / y**3, top, 40)[0] for k, q in enumerate(c))
    return const, cap, mid, tail, cap + mid + tail


def still(tau):
    return sum(piece(tau, a, b) for a, b in itertools.product((0, 3), repeat=2)) / 6


def e6_theta():
    """vectors of E6* by class, norms up to 14: norm -> number"""
    S = T.simple("E6")
    C = np.round(S @ S.T).astype(int)
    G = np.linalg.inv(C)
    out = {}
    c = np.array(list(itertools.product(range(-5, 6), repeat=6)), np.int8)
    for block in np.array_split(c, 40):
        b = block.astype(float)
        n = np.einsum("ij,jk,ik->i", b, G, b)                                  # b = products with the simple roots
        cl = np.round(3 * (b @ G[:, 0])).astype(int) % 3
        k = n < 8.1
        for x, y in zip(np.round(3 * n[k]).astype(int), cl[k], strict=True):
            out[y, x] = out.get((y, x), 0) + 1
    return out


E6T = None


def torus_e6(tau, a2=0, b2=0):
    """E6 point; a2, b2: insert the mean of one squared component on the left, on the right"""
    global E6T
    E6T = E6T or e6_theta()
    out = 0
    for c in range(3):
        n = np.array([(x / 3, k) for (y, x), k in E6T.items() if y == c])
        f = lambda t, p, n=n: np.exp(1j * np.pi * np.multiply.outer(t, n[:, 0])) @ (n[:, 1] * (n[:, 0] / 6)**p)  # noqa: E731
        out = out + f(tau, a2) * np.conj(f(tau, b2))
    return out


def second_e6(tau, _=None):
    s = 2 * np.pi * tau.imag
    return N.matter(tau) * (2 * s * s * torus_e6(tau, 1, 1) - s * (torus_e6(tau, 1) + torus_e6(tau, 0, 1)))


def main():
    p = np.array([.13 + 1.07j])
    z = [turned(x)[0] for x in (p, p + 1, -1 / p)]
    print("turned part: Z(tau), Z(tau + 1), Z(-1/tau) / |tau|^-2", np.round([z[0], z[1], z[2] * abs(p[0])**2], 6))
    print("unturned part against (SO(16) x SO(16))/3:", np.round(still(p)[0] / (N.matter(p)[0] / 3), 9))
    line = np.arange(48) / 48
    nt = float(turned(line + 3j).real.mean())
    print("N_b - N_f of the turned part at tau2 = 3:", round(nt, 5), "; with -2112/3 from the unturned part:", round(nt - 704, 3), "(states: -864)")
    for n, top in ((30, 2.5), (40, 3.)):
        const, cap, mid, tail, tot = turned_energy(n=n, top=top)
        print(f"turned part, {n} nodes, cut {top}: constant {const}, integral = {cap:.6f} + {mid:.6f} + {tail:.6f} = {tot:.1e}, V_turned / M_s^4 = {tot * UNIT:.1e}")
    orb, prs = M.lines()
    cl = {}
    for i, j in prs:
        v = M.V + np.array([orb[i][0], orb[j][0]]) / 3
        cl.setdefault(tuple(round(x, 3) + 0. for x in M.floors([v]).values()), []).append(v)
    print("same integral with the shift V + A of one line, by lowest left energy of (sector 1, sector 2):")
    for k, L in sorted(cl.items()):
        for v in L[:2]:
            r = turned_energy(v, n=24)
            print(f"  {k} ({len(L)} classes): constant {r[0]}, sum {r[4]:.2e}, V_turned / M_s^4 {r[4] * UNIT:.1e}", flush=True)
    c = 0.
    f6 = lambda t, _: N.matter(t) * torus_e6(t)  # noqa: E731
    q = [f6(x, 0)[0] for x in (p, p + 1, -1 / p)]
    print("E6 torus: modular check", np.round([q[0], q[1], q[2] * abs(p[0])**2], 5))
    n6 = round(float(f6(line + 3j, 0).real.mean()))
    v6 = N.energy(None, 24, 24, 2.5, f6, n6) * UNIT
    d6 = N.energy(None, 24, 24, 2.5, second_e6, 0) * UNIT
    print(f"E6 point: torus N_b - N_f {n6}, V_torus {v6:.5f}, V(M50) {v6 / 3 + c:.5f}; second-order coefficient, the same in the 36 directions: {d6:.5f}, for M50 {d6 / 3:.5f}", flush=True)
    for same in (True, False):
        d = N.energy(same, Z=N.second) * UNIT
        print("SU(3)^3 point, second-order coefficient,", "same plane" if same else "different planes", round(float(d), 4), "for M50", round(float(d) / 3, 4))
    h = N.W.imag
    for B, r in [(-.5, x) for x in (1., 1.02, 1.1, 1.3, 1.6, 2.)] + [(0., 1 / h), (0., 1.), (0., 1.3), (0., 1.6), (0., 2.)]:
        t = B + 1j * h * r
        v = N.energy(t, 20, 20) * UNIT
        print(f"T = {t:.4f}: V_torus {v:.5f}  V(M50) {v / 3 + c:.5f}", flush=True)


if __name__ == "__main__":
    main()

# ruff: noqa: E501, E741
r"""The sum of all the masses^2 of a lattice space from its energy: exact identity in any dimension  (task origin-21).

Space of a lattice of signature (nL, nR) in dimension D, energy  V = -(1/2) int d^2 tau tau_2^(-s) sum_i Theta_i F_i conj(G_i),  s = (D + 2)/2,
F_i holomorphic of weight wF = 1 - D/2 - nL/2, G_i of weight wG = 1 - D/2 - nR/2.  With E_w F = F' - i w/(2 tau_2) F (covariant derivative):
    Lap V = c V - 8 int d^2 tau tau_2^(2 - s) sum_i Theta_i E(F_i) conj(E(G_i)),      c = 2 D - (nL - 2)(nR - 2).
(On one vector the Laplacian gives 16 pi^2 tau_2^2 pL^2 pR^2 - 4 pi tau_2 (nR pL^2 + nL pR^2) = 16 tau_2^2 d dbar + 4 i tau_2 (nR d - nL dbar); then by parts.  No boundary term without tachyons if D > 2.)
Run: python FILE
"""
import mpmath as mp
import numpy as np
from numpy.polynomial.legendre import leggauss
from origin20_dims import DELTA, E8, Series, dual_vectors, eta, nodes, shifted_series, shifts, th
from origin20_energy import MASS, SER, Energy, Psi
from origin20_minima import whole

PI = np.pi


def e_n(k, a):
    """Exponential integral E_k(a); for a < 0 (a tachyon) its real part, that is, the analytic continuation."""
    return float(mp.re(mp.expint(k, a)))


def corner(n=12):
    """Half of the part tau_2 < 1 of the fundamental domain, doubled: (tau, weight)."""
    g, w = leggauss(n)
    out = []
    for a, wa in zip((g + 1) / 4, w / 4, strict=True):
        lo = np.sqrt(1 - a * a)
        out += [(complex(a, lo + (1 - lo) * (x + 1) / 2), 2 * wa * wb * (1 - lo) / 2) for x, wb in zip(g, w, strict=True)]
    return out


def half_turn(S, N, cut=6.):
    """(V_h, c V_h, second term) at a point of the D = 8 space; tachyons without momentum by analytic continuation."""
    D, nL, nR = 8, 16, 2
    h = 1 - D / 2
    wF, wG = h - nL / 2, h - nR / 2
    w, s = S.terms(N, cut)
    n, x = np.einsum("ij,ij->i", w @ S.g, w), ((w @ S.g @ N.T)**2).sum(1)
    e = np.round(n) % 2 == 0
    m, z = np.einsum("ij,ij->i", s @ S.g, s), ((s @ S.g @ N.T)**2).sum(1)
    sec = [("e", 0., np.r_[0, n[e], n[e]], np.r_[0, x[e], x[e]]), ("o", 0., np.tile(n[~e], 2), np.tile(x[~e], 2)), ("s", .25, np.tile(m, 2), np.tile(z, 2))]
    V = T = 0.
    i = np.arange(len(SER["e"][0][0]))
    for t, wt in corner():
        y, q = t.imag, np.exp(1j * PI * t)
        for k, sh, n, x in sec:
            lat = np.exp(1j * PI * (t * n + 2j * y * x)).sum()         # q^(pL^2/2) qbar^(pR^2/2), pL^2 = n + x
            eL, eR = -1 + sh + i / 2, -.5 + i / 2
            for L, R in SER[k]:
                a, b = L * q**(2 * eL), R * np.conj(q)**(2 * eR)
                dF, dG = 2j * PI * (eL @ a) - 1j * wF / (2 * y) * a.sum(), -2j * PI * (eR @ b) + 1j * wG / (2 * y) * b.sum()
                V += -.25 * wt * y**-5. * (lat * a.sum() * b.sum()).real
                T += -4 * wt * y**-3. * (lat * dF * dG).real
    for k, sh, n, x in sec:                                            # tau_2 > 1: equal total energies
        key = np.round(np.c_[4 * n, x], 9)
        u, mult = np.unique(key, axis=0, return_counts=True)
        for (n4, x_), mu in zip(u, mult, strict=True):
            for L, R in SER[k]:
                for j in np.flatnonzero(L):
                    eL = -1 + sh + j / 2
                    jr = 2 * (eL + n4 / 8 + .5)
                    if abs(jr - round(jr)) < 1e-9 and 0 <= round(jr) < len(R) and R[round(jr)]:
                        eR = -.5 + round(jr) / 2
                        a, c = 4 * PI * (eR + x_ / 2), mu * L[j] * R[round(jr)]
                        a = 0. if abs(a) < 1e-9 else a
                        if a < 30:
                            E3, E4, E5 = (e_n(p, a) for p in (3, 4, 5))
                            V += -.25 * c * E5
                            T += -4 * c * (4 * PI**2 * eL * eR * E3 - PI * (eL * wG + eR * wF) * E4 + wF * wG / 4 * E5)
    return V, (2 * D - (nL - 2) * (nR - 2)) * V, T


def symmetric(M, D, d1, d2, dM, top=4.):
    """Whole Narain space (26 - D, 10 - D) at the point E8 x E8 x M: (V, Lap V from the momenta, c V, second term)."""
    n = 10 - D
    v, cl, nc = dual_vectors(M, 8.01)
    one = np.zeros(len(E8), int)
    (s1, _), (s2, _), (s3, _) = shifted_series(E8, one, 1, DELTA[d1]), shifted_series(E8, one, 1, DELTA[d2]), shifted_series(v, cl, nc, dM)
    vn = (v * v).sum(1)
    tor = [Series(vn[cl == c], np.ones((cl == c).sum()), vn[cl == c]) for c in range(nc)]
    nL, nR, h = 26 - D, n, 1 - D / 2
    wF, wG = h - nL / 2, h - nR / 2
    lead = np.zeros(4)

    def lat(s, ph, t):
        """Theta and pL^2, pR^2, pL^2 pR^2 inserted."""
        f = [s1[s, ph][0], s2[s, ph][0]]
        val = [x(t)[0] for x in f]
        der = [(x.w[0] * x.n) @ np.exp(1j * PI * t * x.n) for x in f]
        out = np.zeros(4, complex)
        for c in range(nc):
            z = s3[s, ph][c]
            m, dm = z(t)[0], (z.w[0] * z.n) @ np.exp(1j * PI * t * z.n)
            r = np.conj(tor[c](t))
            L, dL = val[0] * val[1] * m, der[0] * val[1] * m + val[0] * der[1] * m + val[0] * val[1] * dm
            out += np.array([L * r[0], dL * r[0], L * r[1], dL * r[1]])
        return out
    e2 = lambda t: 1 - 24 * sum(k * np.exp(2j * PI * t * k) / (1 - np.exp(2j * PI * t * k)) for k in range(1, 40))   # noqa: E731

    def right(t):
        """V8, S8, O8 over eta^12 and their ordinary derivatives."""
        q = [th(k, t)**4 for k in (2, 3, 4)]
        et, E = eta(t)**-12, e2(t)
        # d theta_k^4 / d tau = (i pi / 3) theta_k^4 (E2 + ..)
        d = [1j * PI / 3 * q[0] * (E + q[1] + q[2]), 1j * PI / 3 * q[1] * (E + q[0] - q[2]), 1j * PI / 3 * q[2] * (E - q[0] - q[1])]
        de = -1j * PI * E * et
        return {"S": (q[0] / 2 * et, (d[0] * et + q[0] * de) / 2), "O": ((q[1] + q[2]) / 2 * et, ((d[1] + d[2]) * et + (q[1] + q[2]) * de) / 2)}
    al = D / 2 - 1                                                     # tail above tau_2 = top: powers -al, and -al - 1 for the parts prop. to V
    for t, w in nodes(D, 12, top):
        y = t.imag
        cor = al / (al + 1) if abs(y - top) < 1e-9 else 1.
        wt = w * y**(-(D + 2) / 2)
        F = eta(t)**-24
        dF = -2j * PI * e2(t) * F - 1j * wF / (2 * y) * F
        R = right(t)
        u0, u1, h0, h1 = lat(0, 0, t), lat(0, 1, t), lat(1, 0, t), lat(1, 0, t + 1)
        for k, L in (("S", (u0 + u1) / 2 - (u0 - u1) / 2 - (h0 + h1) / 2), ("O", (h0 - h1) / 2)):
            G, dG = np.conj(R[k][0]), np.conj(R[k][1]) + 1j * wG / (2 * y) * np.conj(R[k][0])
            v0 = -.5 * (L[0] * F * G).real
            lead += wt * np.array([cor * v0,
                                   -.5 * ((16 * PI**2 * y * y * L[3] - 4 * PI * y * (nR * L[1] + nL * L[2])) * F * G).real,
                                   0, -8 * y * y * (L[0] * dF * dG).real - (1 - cor) * 4 * wF * wG * v0])
    lead[2] = (2 * D - (nL - 2) * (nR - 2)) * lead[0]
    return lead


if __name__ == "__main__":
    S = whole()
    for seed in (1, 5):
        N, b = S.climb(S.start(np.random.default_rng(seed)), cap=1.06)
        v, a, t = half_turn(S, N)
        S.cls = Psi
        lap = S.value(N, 0, 6.)[0]
        S.cls = Energy.cls
        print(f"D = 8 half turn, point {seed}, room {b:.3f}: V {v:.3f} ({S.value(N, 0, 6.)[0]:.3f} without the constant part) Lap V {lap:.2f} = c V {a:.2f} + second {t:.2f} = {a + t:.2f}; in mass units {lap * MASS:.1f}", flush=True)
    for M, D, d1, d2 in (("E6", 4, "E7", "E7"), ("E6", 4, "E7", "D8"), ("A2+A2", 6, "D8", "D8"), ("D4", 6, "E7", "E7")):
        for (m, g), dM in shifts(M).items():
            dd = DELTA[d1] @ DELTA[d1] + DELTA[d2] @ DELTA[d2] + m
            if abs(dd - round(dd)) < 1e-6 and (m or M != "E6"):
                try:
                    v, lap, a, t = symmetric(M, D, d1, d2, dM)
                    print(f"D = {D} {M} ({d1}, {d2}, {g}): V {v:.4f} Lap V {lap:.3f} = c V {a:.3f} + second {t:.3f} = {a + t:.3f}", flush=True)
                except OverflowError:
                    print("tachyon")

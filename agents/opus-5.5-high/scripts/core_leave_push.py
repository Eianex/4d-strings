# ruff: noqa: E501, E741
r"""core-leave, part B: does the hidden SO(8) of M56 push the pair 289 + 297 in or out?  (report core-leave.md, R13685 to R13690)

lattice : exact checks. Charge along the pair of everything that feels SO(8) and colour; the string with N = 2 behind the pair; its lattice is A1 + A2(-1); no coloured or SO(8) state can give a pole
size    : F = 3 t^2 |eta(tau) eta(3 tau)|^4 with t = Im tau; the pair is u, u^2 ~ field 289 x field 297; 1/alpha of SO(8) minus colour = -(12/2) (-ln F) / 4 pi
push    : energy of one condensate against u for a given share s = |F_dilaton|^2 / gravitino^2 of the strength, held by hand
Run: PYTHONPATH=../../../src:. CORE_DATA=<folder with the stored data> python core_leave_push.py lattice | size | push
"""
import sys

import numpy as np

T0 = -.5 + 1j / (2 * 3**.5)


def lattice():
    import cypari2
    from core_hidden import so8
    from core_hidden56 import m56
    from sixth_shifts_right import PLANE, R
    pari, M = cypari2.Pari(), m56()
    P, X, g, c = M.P, np.c_[M.k, M.h], M.g, M.c
    nP, nX = P.shape[1], X.shape[1]
    eta = np.r_[np.ones(nP), -np.ones(nX)]
    dot = lambda a, b: (a * eta) @ b.T   # noqa: E731
    p, x, q = P[289], X[289], np.abs(np.round(P @ P[289], 3))
    for name, r, cas in (("colour", c, 3), ("SO(8)", so8(g, lambda a, b: a @ b.T), 6)):
        U = np.linalg.svd(r)[2][:np.linalg.matrix_rank(r, tol=1e-6)]
        T = {k: round(float(((P[q == k] @ U.T)**2).sum()) / len(U) / 2, 6) for k in (0, .5, 1, 2)}
        print(name, "| matter T by charge along the pair", T, "| b", round(sum(T.values()) - 3 * cas, 6), "| each step of the tower b' = 2 T(0) - 2 C =", round(2 * T[0] - 2 * cas, 6), "| feels the pair's own force:", bool(np.abs(r @ p).max() > 1e-6))

    def basis(V, B):
        C = np.linalg.lstsq(B.T, V.T, rcond=None)[0].T * 8
        assert np.abs(C - np.round(C)).max() < 1e-4
        H = pari.matrix(len(V), len(B), [int(t) for t in np.round(C).ravel()]).mattranspose().mathnf()
        return np.array([[int(H[i, j]) for i in range(len(B))] for j in range(H.ncols())]) / 8 @ B

    def kernel(N):
        K = pari.matrix(N.shape[1], len(N), [int(t) for t in N.T.ravel()]).matkerint()
        return np.array([[int(K[i, j]) for i in range(len(N))] for j in range(K.ncols())])
    V, B = np.r_[np.c_[P, X], np.c_[g, np.zeros((len(g), nX))]], []
    for v in V:
        if np.linalg.matrix_rank(np.array([*B, v]), tol=1e-6) > len(B):
            B.append(v)
    L = basis(V, np.array(B))
    G = np.round(dot(L, L))
    print("lattice of the massless fields and carriers: rank", len(L), "det", round(np.linalg.det(G)), "-> three possible completions, all tested")
    pp, weight = np.r_[p, np.zeros(nX)], np.linalg.inv(c @ c.T)[0] @ c
    for cl in sorted({tuple(r) for r in np.round(np.linalg.inv(G) % 1 * 2).astype(int) % 2})[1:]:
        L1 = basis(np.r_[L, [np.array(cl) / 2 @ L]], L)
        odd = np.round(2 * dot(L1, pp[None]))[:, 0].astype(int) % 2
        i = np.flatnonzero(odd)[0]
        L2 = basis(np.r_[[v + L1[i] if t else v for v, t in zip(L1, odd, strict=True)], [2 * L1[i]], [pp]], L)
        g2, N = dot(L2, L2), np.round(6 * L2[:, nP:])
        assert np.abs(g2 - np.round(g2)).max() < 1e-5 and np.abs(6 * L2[:, nP:] - N).max() < 1e-5 and abs(abs(np.linalg.det(g2)) - 1) < 1e-4
        left = kernel(N.astype(int)) @ L2
        E = (kernel(np.round(dot(L2, left)).astype(int)) @ L2)[:, nP:]
        m = pari.matrix(len(E), len(E), [int(t) for t in np.round(E @ E.T).ravel()]).qfminim(2)[2]
        r = np.array([[int(m[a, b]) for a in range(len(E))] for b in range(m.ncols())]) @ E
        r = np.array([s * v for v in r for s in (1, -1) if round(float(v @ v)) == 2 and abs(v @ x) < 1e-6])
        w = [s * np.r_[R[j], -np.eye(3)[a]] + x for a in range(3) for j in PLANE[a] for s in (1, -1)]
        w = np.array([v for v in w if abs((v - x) @ x + 1) < 1e-6])                     # the current of the opened plane is the sum of these
        near = r[(np.abs(r @ w.T) > 1e-6).any(1)]
        print("  parent string: det -1, whole; coloured triplet with nothing else on the left allowed:", not (np.abs(left[:, :nP] @ weight % 1 - .5) < .4).any(), "| plane current:", len(w), "roots, all right currents of the parent:", all((np.abs(r - v).max(1) < 1e-6).any() for v in w), "| right currents they touch:", len(near), "of rank", np.linalg.matrix_rank(near, tol=1e-6), "(D4)")


def eta(t):
    t = np.asarray(t, complex)
    return np.exp(2j * np.pi * t / 24) * np.prod(1 - np.exp(2j * np.pi * t[..., None] * np.arange(1, 120)), -1)


def tau(u):
    return (T0 - np.conj(T0) * u) / (1 - u)


def lnF(t):
    return np.log(3 * t.imag**2 * abs(eta(t) * eta(3 * t))**4)


def size():
    print("-ln F at the symmetric point", round(-lnF(T0), 6), "| two-torus at its most symmetric point:", round(-2 * np.log(3**.5 / 2 * abs(eta(-.5 + 3**.5 / 2 * 1j))**4), 6))
    U = np.outer(np.linspace(0, .97, 98), np.exp(1j * np.linspace(0, 2 * np.pi, 121)))
    print("least of -ln F + ln F(0) over the disc:", f"{(lnF(T0) - lnF(tau(U))).min():.1e}")
    print("growth S of the pair (core_stop.txt), sigma, u = tanh(sigma/2), rise of -ln F over all phases, change of 1/alpha(SO(8)) - 1/alpha(colour), of SO(8) alone with b' = -10")
    for S, s in ((1, .19), (2, .30), (3, .38), (4, .45), (8, .66), (20, 1.06), (100, 2.4)):
        r = np.tanh(s / 2)
        d = lnF(T0) - lnF(tau(r * np.exp(1j * np.linspace(0, 2 * np.pi, 121))))
        print(f"  S {S:3d}  sigma {s:.2f}  u {r:.3f}  rise {min(d):.4f} to {max(d):.4f} (-2 ln(1-u^2) = {-2 * np.log(1 - r * r):.4f})   {-6 * min(d) / 4 / np.pi:+.4f} to {-6 * max(d) / 4 / np.pi:+.4f}   {-5 * min(d) / 4 / np.pi:+.4f} to {-5 * max(d) / 4 / np.pi:+.4f}")


def energy(u, s, h=1e-5):
    """e^K |W|^2 (s + |F_u|^2 - 3), K = -2 ln(Im tau), W ~ (eta(tau) eta(3 tau))^-2; F_u from ln of 1/F, whose derivative is K_u + W_u / W"""
    f = lambda z: -lnF(tau(z))   # noqa: E731
    d = (f(u + h) - f(u - h) - 1j * (f(u + 1j * h) - f(u - 1j * h))) / 4 / h
    return np.exp(f(u) + lnF(T0)) * (s + (1 - abs(u)**2)**2 / 2 * abs(d)**2 - 3)


def push():
    print("near u = 0: energy = (s - 3) + 2 (s - 2) |u|^2")
    r, a = np.meshgrid(np.linspace(0, .95, 96), np.linspace(0, 2 * np.pi, 73), indexing="ij")
    u = r * np.exp(1j * a)
    zero, three = energy(u, 0.), energy(u, 1.)                                             # linear in s
    small = .02 * np.exp(1j * np.arange(6) * np.pi / 3)
    for s in (0., 1., 2., 2.5, 3., 4., 100.):
        v = zero + s * (three - zero)
        k = (energy(small, s).mean() - energy(np.array(0j), s)) / .02**2
        i = np.unravel_index(v.argmin(), v.shape)
        d = 2 * np.arctanh(r[i])
        print(f"  s {s:5.1f}: slope in |u|^2 {k:+.3f} (rule {2 * (s - 2):+.1f}) | least energy {v[i]:.4f} at |u| = {r[i]:.2f}, tau = {complex(tau(u[i])):.2f}, distance {d:.2f}, size x {np.exp(d):.2f} | centre {v[0, 0]:.4f}, on the rim {v[-1].min():.4f} to {v[-1].max():.4f}")


if __name__ == "__main__":
    globals()[sys.argv[1]]()

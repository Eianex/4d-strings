# ruff: noqa: E501, E741
r"""From the E8 x E8 form with Wilson lines (origin19_half.py) to K = Z^{16,2} (origin20_room.py); controls with strings A and B of origin-19  (task origin-20).

L = {p of the Narain lattice with p.delta integer} + the odd half of its shift by delta (the h sector); K = orthogonal complement of the unit vectors without momentum.
Run: python FILE
"""
import sys

import numpy as np
from origin19_half import BAS
from origin19_half_energy import String, energy, winner
from origin20_energy import MASS, Energy
from origin20_room import root_system


def hnf_rows(M):
    """Basis of the integer row span."""
    from origin20_room import pari
    A = pari.matrix(len(M), len(M[0]), [int(x) for x in np.array(M).ravel()]).mattranspose()
    B = pari.mathnf(A)
    return np.array([[int(y) for y in r] for r in B])


def char_vector(g):
    """c with c.v = v^2 mod 2 (coordinates 0, 1); g unimodular."""
    inv = np.round(np.linalg.inv(g)).astype(int)
    return (inv @ np.round(np.diag(g)).astype(int)) % 2


def convert(V, A, x):
    """(Energy, plane N, lambda vectors)."""
    n = 20
    g = np.zeros((n, n))                                               # ambient (P, mt1, mt2, w1, w2)
    g[:16, :16] = np.eye(16)
    for i in (0, 1):
        g[16 + i, 18 + i] = g[18 + i, 16 + i] = 1
    a = np.array([y.ravel() for y in A])
    v2 = 2 * V.ravel()
    beta = np.array([(y * y).sum() % 1 for y in A])
    rows = []
    for k in range(16):
        q = np.zeros(16)
        q[8 * (k // 8):8 * (k // 8) + 8] = BAS[k % 8]
        rows.append(np.r_[q, -a @ q, 0, 0])
    rows += [np.r_[np.zeros(16), 1, 0, 0, 0], np.r_[np.zeros(16), 0, 1, 0, 0]]
    for i in (0, 1):
        rows.append(np.r_[a[i], -a @ a[i] / 2, np.eye(2)[i]])
    B = np.array(rows)
    G = B @ g @ B.T
    assert np.abs(G - np.round(G)).max() < 1e-9 and abs(abs(np.linalg.det(G)) - 1) < 1e-6
    ph = np.round(2 * (B[:, :16] @ v2 + B[:, 18:] @ beta)).astype(int) % 2
    j = int(np.flatnonzero(ph)[0])
    B0 = B.copy()
    for k in range(n):
        if ph[k] and k != j:
            B0[k] = B[k] - B[j]
    B0[j] = 2 * B[j]
    v0 = np.r_[v2, beta, 0, 0]
    n0 = v0 @ g @ v0
    if round(n0) % 2 == 0:
        v0 = v0 + B[j]
        n0 = v0 @ g @ v0
    assert abs(n0 - round(n0)) < 1e-9 and round(n0) % 2 == 1, n0
    # basis of B0 + Z v0 (2 v0 is in B0)
    c = np.linalg.solve(B0.T, v0)
    M = hnf_rows(np.r_[2 * np.eye(n), np.round(2 * c)[None]])
    L = M @ B0 / 2
    G = np.round(L @ g @ L.T)
    assert abs(abs(np.linalg.det(G)) - 1) < 1e-5
    T, U = x[1] + 1j * np.exp(x[0]), x[3] + 1j * np.exp(x[2])
    z = np.array([U, 1, -T, T * U]) / np.sqrt(2 * T.imag * U.imag)      # p_R = z.(mt, w)
    f = np.zeros((2, n))
    f[0, 16:], f[1, 16:] = z.real, z.imag                               # functional; vector N with -N.p = f(p)
    N = -np.linalg.solve(g, f.T).T
    assert np.allclose(N @ g @ N.T, -np.eye(2))
    NL = np.linalg.solve(L.T, N.T).T                                    # coordinates in L
    S = Energy(G)
    w, m, r = S.vectors(NL, 1e-5)
    lam = w[m == 1]
    # complement
    from origin20_room import pari
    Q = lam @ G
    K = np.array([[int(y) for y in r] for r in pari.matkerint(pari.matrix(len(Q), n, [int(y) for y in Q.ravel()]))])
    g2 = K @ G @ K.T
    NK = np.linalg.lstsq(K.T.astype(float), NL.T, rcond=None)[0].T
    return Energy(g2, char=char_vector(g2)), NK, lam


if __name__ == "__main__":
    for k in (0, 1):
        V, A, top, _ = winner(k)
        S, N, lam = convert(V, A, np.array(top[1]))
        print("string", "AB"[k], "unit vectors", len(lam), "det", round(np.linalg.det(S.g)), "room", S.room(N), "roots", root_system(S, N)[1], flush=True)
        old = energy(String(V, A), np.array(top[1])) * (2 * np.pi)**8
        for cut in (4.5, 5., 5.5, 6.) if len(sys.argv) > 1 else (5.,):
            v, s, h = S.value(N, cut=cut)
            print("   cut", cut, "V_h", v, "(origin-19, with the constant part:", old, ") slope", np.abs(s).max(), "masses", np.unique(np.round(np.linalg.eigvalsh(h) * MASS, 1), return_counts=True), flush=True)

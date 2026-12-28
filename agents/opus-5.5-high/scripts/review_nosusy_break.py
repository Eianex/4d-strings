# ruff: noqa: E501, UP031
"""What a vacuum leaves unbroken: exact stabiliser in the whole gauge algebra, and its shadow on each simple factor (task review-nosusy, part B)."""
import numpy as np
from review_nosusy_parity import components


def generators(M):
    """Hermitian generators on one copy of the weights: 33 coordinates of the Cartan part (11 of them null), then two for every positive root."""
    n = M.n
    gens = []
    u, s, vt = np.linalg.svd(np.vstack([M.w, M.gauge]))
    B = null_free_basis(M)
    for b in B:
        gens.append(np.diag(M.w @ b).astype(complex))
    for k in range(len(M.pos)):
        i = np.flatnonzero(M.E[k])
        E = np.zeros((n, n), complex)
        E[np.abs(M.E[k, i]) - 1, i] = np.sign(M.E[k, i])
        gens += [(E + E.T.conj()) / np.sqrt(2), 1j * (E - E.T.conj()) / np.sqrt(2)]
    return np.array(gens), B


def null_free_basis(M):
    """Orthonormal basis of the 22 Cartan directions (each plane of three coordinates adds up to zero)."""
    J = np.kron(np.eye(M.w.shape[1] // 3), np.ones(3)) / np.sqrt(3)
    return np.linalg.svd(J)[2][len(J):]


def unbroken(M, x, tol=1e-5):
    """(dimension, rank of the shadow on each simple factor and its full dimension, basis of the stabiliser)."""
    c = (x[:3 * M.n] + 1j * x[3 * M.n:]).reshape(3, M.n)
    G, B = generators(M)
    A = np.array([(g @ c.T).ravel() for g in G])
    A = np.hstack([A.real, A.imag])
    s = np.linalg.svd(A.T)
    k = int((s[1] > tol).sum())
    N = s[2][k:]                                                     # rows: combinations of generators that vanish on the fields
    fac = components(M.gauge)
    shadow = []
    for f in fac:
        P = np.zeros((0, len(G)))
        q = np.linalg.svd(f @ B.T)
        r = int((q[1] > 1e-6).sum())
        P = np.vstack([P, np.hstack([q[2][:r], np.zeros((r, len(G) - len(B)))])])
        on = [i for i, a in enumerate(M.pos) if (np.abs(f - a).max(1) < 1e-6).any()]
        for i in on:
            for e in (0, 1):
                z = np.zeros(len(G))
                z[len(B) + 2 * i + e] = 1
                P = np.vstack([P, z])
        shadow.append((int(np.linalg.matrix_rank(N @ P.T, tol=1e-4)) if len(N) else 0, len(P)))
    return len(N), len(G), shadow, N, s[1][k - 3:k] if k > 2 else s[1][:k]

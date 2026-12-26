# ruff: noqa: E501
"""Which direction leaves a mass matrix when a broken vector eats a chiral field (task goldstone-review).

W is invariant under the complexified group: sum_i W_i (T phi)_i = 0 for every phi. One derivative: sum_i W_ij (T phi)_i + sum_i W_i T_ij = 0. At F = 0 the second sum is zero, so
M g = 0 with M = W_ij and g = T v: NO complex conjugate. T runs over the raising and the lowering generators apart (both leave W invariant): g_+ = E v, g_- = E^T v.
With canonical kinetic terms the gaugino mass term is sqrt(2) g lambda (sum_i conj(g_i) psi_i): the eaten fermion is the field ALONG g. The fields that are left are the x with
sum_i conj(g_i) x_i = 0: M restricted to the hermitian complement of g. Taking out conj(g) instead leaves a massless state in and mixes a massive one out.
Same rule for a light direction h of a Yukawa matrix: rows orthogonal to g, that is (1 - g* g^T) Y / |g|^2.

rest(g, n)      orthonormal columns x with sum conj(g_i) x_i = 0 for each row g_i; GOLDSTONE=old in the environment: sum g_i x_i = 0, as b565_walk, real_551d_mp and structure_551d did
clear(a, g)     a with its ROWS restricted to that complement, for a list of rows g (not necessarily orthonormal); GOLDSTONE=old: (1 - g g^+) a, as e62f_set_full and allorders_point did
"""

import os

import numpy as np


def old():
    return os.environ.get("GOLDSTONE", "") == "old"


def rest(g, n, least=1e-9):
    if not len(g):
        return np.eye(n, dtype=complex)
    g = np.asarray(g, complex)
    r = int(np.linalg.matrix_rank(g, least))
    w = np.linalg.svd(g if old() else g.conj())[2]
    return w[r:].conj().T


def clear(a, g, least=1e-9):
    g = np.asarray(g, complex).reshape(-1, len(a))
    if not np.abs(g).max(initial=0):
        return a
    _, s, w = np.linalg.svd(g, full_matrices=False)
    w = w[s > least * s[0]]                                              # orthonormal rows, same span as g
    return a - w.T @ (w.conj() @ a) if old() else a - w.conj().T @ (w @ a)

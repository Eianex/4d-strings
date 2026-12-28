# ruff: noqa: E501, E741
r"""a 17: walk inside the set {F = 0, D = 0, M_H h = 0, |h| = 1} (exact at every step, Newton correction to 1e-12) towards asked values  (task relations-13)

The light Higgs h is a separate unknown, so that one massless pair is kept exactly.  Used by relations13_point.py.
"""
import numpy as np
from relations13_a17 import block
from relations13_vacuum import CO, G, N, jacobian, residual, unpack


def higgs(v, co=CO):
    return block(unpack(v), co, ["L0", "L2"], ["P", "Ha", "Hb", "H2"])


def split(r):
    return r[:N] + 1j * r[N:2 * N], r[2 * N:2 * N + 18] + 1j * r[2 * N + 18:]


def join(v, h):
    return np.r_[v.real, v.imag, h.real, h.imag]


def exact(r, xi=1.):
    v, h = split(r)
    z = higgs(v) @ h
    return np.r_[residual(r[:2 * N], xi), z.real, z.imag, np.vdot(h, h).real - 1]


def slope(r, xi=1.):
    v, h = split(r)
    M, k = higgs(v), 2 * N + len(G) + 1
    A = np.zeros((k + 43, len(r)))
    A[:k, :2 * N] = jacobian(r[:2 * N], xi)
    for i in range(N):
        e = np.zeros(N, complex)
        e[i] = .5
        d = (higgs(v + e) - higgs(v - e)) @ h
        A[k:k + 21, i], A[k + 21:k + 42, i] = d.real, d.imag
        A[k:k + 21, N + i], A[k + 21:k + 42, N + i] = -d.imag, d.real
    A[k:k + 42, 2 * N:] = np.block([[M.real, -M.imag], [M.imag, M.real]])
    A[-1, 2 * N:] = 2 * r[2 * N:]
    return A


def null(A, cut=1e-9):
    _, s, vt = np.linalg.svd(A)
    n = int((s > cut * s[0]).sum())
    return vt[n:], s, vt[:n]


def correct(r, xi=1., tol=1e-13, steps=40, cut=1e-9):
    """Newton steps of least norm."""
    f = exact(r, xi)
    for _ in range(steps):
        e = np.abs(f).max()
        if e < tol:
            break
        d = np.linalg.lstsq(slope(r, xi), -f, rcond=cut)[0]
        k = 1.
        while k > 1e-6:
            n = exact(r + k * d, xi)
            if n @ n < f @ f:
                break
            k /= 2
        else:
            break
        r, f = r + k * d, n
    return r, float(np.abs(f).max())


def walk(r, goal, steps, size=.05, xi=1., grad=1e-6, say=None):
    """Lower goal(r) >= 0 inside the exact set."""
    c = goal(r)
    for k in range(steps):
        T, s, _ = null(slope(r, xi))
        g = np.array([(goal(r + grad * t) - goal(r - grad * t)) / (2 * grad) for t in T])
        if np.linalg.norm(g) < 1e-12:
            break
        while size > 1e-7:
            d = -T.T @ g
            n, e = correct(r + d * min(size / np.linalg.norm(d), 2 * c / (g @ g)), xi, steps=12)
            q = goal(n) if e < 1e-11 else np.inf
            if q < c:
                r, c, size = n, q, min(size * 1.7, .3)
                break
            size /= 3
        else:
            break
        if say:
            say(k, c, size, len(T), r)
    return r, c

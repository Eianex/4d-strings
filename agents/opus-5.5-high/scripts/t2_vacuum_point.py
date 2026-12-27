# ruff: noqa: E501, E741, E731, UP031, B007
"""D = 0 points of T1 and T2 with every generator, hidden non-abelian ones included (task t2-vacuum).

The neutral fields sit in small (minuscule) representations of the hidden group: simple root vectors act with +1 and the others follow from commutators.
From a starting point the complexified gauge orbit is minimised (Kempf-Ness function, convex): F = 0 is not touched because W is invariant.  No draws:
the start is |phi_i|^2 = positive relation of the charges, times fixed phases.  Newton in mpmath, 60 digits.
point(m, S, F_zero) -> phi (dict), D norm, smallest eigenvalue of the vector mass matrix.
Run: python FILE TABLE.json S.json OUT.json [ZERO_FIELDS comma separated]
"""

import json
import sys
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.linalg import expm
from scipy.linalg import qr as scipy_qr
from scipy.optimize import linprog
from t2_vacuum import Model


def algebra(m, idx):
    """Matrices of the root vectors on the fields idx: {root index: matrix}, only roots whose charge under the Standard Model is zero."""
    key = {tuple(m.v[i]): a for a, i in enumerate(idx)}
    nr = [i for i, x in enumerate(m.glab) if not any(x)]
    rt = {i: tuple(m.gauge[i]) for i in nr}
    inv = {v: i for i, v in rt.items()}
    f = np.array([1.0 / (k + 1.37) ** 1.5 for k in range(22)])
    pos = [i for i in nr if np.dot(f, rt[i][:22]) > 0]
    ps = {rt[i] for i in pos}
    simple = [i for i in pos if not any(tuple(a - b for a, b in zip(rt[i], rt[j], strict=True)) in ps for j in pos)]
    mat = {}
    for i in simple:
        e = np.zeros((len(idx), len(idx)))
        for v, a in key.items():
            b = key.get(tuple(x + y for x, y in zip(v, rt[i], strict=True)))
            if b is not None:
                e[b, a] = 1
        mat[i] = e
    while len(mat) < len(pos):
        n = len(mat)
        for i, j in [(i, j) for i in list(mat) for j in simple]:
            s = inv.get(tuple(x + y for x, y in zip(rt[i], rt[j], strict=True)))
            if s is not None and s not in mat:
                mat[s] = mat[i] @ mat[j] - mat[j] @ mat[i]
        assert len(mat) > n
    for e in mat.values():
        assert set(np.unique(e)) <= {-1.0, 0.0, 1.0}
    neg = {inv[tuple(-x for x in rt[i])]: mat[i].T for i in list(mat)}
    # the closure [E, E^T] = H is the test that the +1 choice is a representation
    for i in list(mat):
        h = mat[i] @ mat[i].T - mat[i].T @ mat[i]
        w = np.array([np.dot(m.q[a] @ m.gi, np.array(rt[i][:22]) / 6) for a in idx])
        assert np.abs(h - np.diag(w)).max() < 1e-9, "not a representation"
    return simple, mat, neg


def alive(m, on):
    """Fields of `on` that take part in some positive relation of the charges (the torus part of D = 0)."""
    n, q = len(on), m.q[on]
    r = linprog(np.r_[np.zeros(n), -np.ones(n)], A_eq=np.c_[q.T, np.zeros((22, n))], b_eq=np.zeros(22), A_ub=np.c_[-np.eye(n), np.eye(n)], b_ub=np.zeros(n),
                bounds=[(0, None)] * n + [(0, 1)] * n, method="highs")
    return [i for i, x in zip(on, r.x[n:], strict=True) if x > 0.5]


def point(m, S, zero=(), digits=60, tweak=None, steps=12):
    idx = [i for i in m.ne if i in set(S)]
    allidx = list(m.ne)
    _, mat, neg = algebra(m, allidx)
    pos = {i: a for a, i in enumerate(allidx)}
    on = [i for i in idx if i not in set(zero)]
    q = m.q[on]
    u, s, vt = np.linalg.svd(m.q[allidx], full_matrices=False)
    k = int((s > 1e-8).sum())
    # orthonormal Cartan generators for the metric gi
    car = m.q[allidx] @ np.linalg.cholesky(m.gi)
    on = alive(m, on)
    if not on:
        return None
    q = m.q[on]
    r = linprog(np.r_[np.zeros(len(on)), -1], A_eq=np.c_[q.T, np.zeros(22)], b_eq=np.zeros(22), A_ub=np.c_[-np.eye(len(on)), np.ones(len(on))], b_ub=np.zeros(len(on)),
                bounds=[(0, 1)] * len(on) + [(None, None)], method="highs")
    if r.x is None or r.x[-1] < 1e-9:
        return None
    phi = np.zeros(len(allidx), complex)
    for a, i in enumerate(on):
        phi[pos[i]] = np.sqrt(r.x[a]) * np.exp(2j * np.pi * ((a * a * 0.6180339887) % 1))
    if tweak is not None:
        phi = tweak(phi, pos)
    uu, _, vv = np.linalg.svd(car, full_matrices=False)
    herm = [np.diag(car @ vv[a]) for a in range(k)]
    for i in mat:
        if not mat[i].any():  # a root that no neutral field feels: pure hidden factor, unbroken
            continue
        herm += [(mat[i] + mat[i].T) / 2 ** 0.5, (mat[i] - mat[i].T) * 1j / 2 ** 0.5]
    herm = np.array(herm)
    kn = lambda p: float(np.vdot(p, p).real)  # noqa: E731
    d = lambda p: np.einsum("i,aij,j->a", p.conj(), herm, p, optimize=True).real  # noqa: E731
    for _ in range(400):
        tp = herm @ phi
        mm = 4 * (tp.conj() @ tp.T).real
        g = d(phi)
        if np.abs(g).max() < 1e-13:
            break
        x = -np.linalg.solve(mm + 1e-10 * np.eye(len(mm)) * np.trace(mm), 2 * g)
        x *= min(1, 1.0 / np.abs(x).max())
        t = 1.0
        while True:
            new = expm(np.einsum("a,aij->ij", t * x, herm)) @ phi
            if kn(new) < kn(phi) + 1e-14 or t < 1e-6:
                break
            t /= 2
        phi = new
    ev = np.linalg.eigvalsh((lambda tp: (tp.conj() @ tp.T).real)(herm @ phi))
    # refinement in high precision along the same directions
    mp.mp.dps = digits
    hm = [[(int(i), int(j), mp.mpc(*map(float, (h[i, j].real, h[i, j].imag)))) for i, j in zip(*np.nonzero(h), strict=True)] for h in herm[k:]]
    root2 = mp.sqrt(2)
    hm = [[(i, j, mp.mpc(mp.sign(c.real), mp.sign(c.imag)) / root2) for i, j, c in h] for h in hm]
    # exact Cartan: integer charges
    qi = [[mp.mpf(x) / 6 for x in m.v[i][:22]] for i in allidx]
    piv = _pivots(m.q[allidx])
    hm = [[(a, a, qi[a][c]) for a in range(len(allidx)) if qi[a][c]] for c in piv] + hm
    p = [mp.mpc(z.real, z.imag) if abs(z) > 1e-4 else mp.mpc(0) for z in phi]
    # an unbroken hidden subgroup leaves null directions: solve on independent generators, test D on all (D is orthogonal to the unbroken algebra)
    fl = np.array([[complex(_apply(h, p).get(a, 0)) for a in range(len(p))] for h in hm])
    fl = np.c_[fl.real, fl.imag]
    qr = scipy_qr(fl.T, pivoting=True, mode="r")
    dg = np.abs(np.diag(qr[0]))
    keep = sorted(qr[1][: int((dg > 1e-6 * dg[0]).sum())])
    for _ in range(steps):
        tp = [_apply(h, p) for h in hm]
        g = [mp.fsum((mp.conj(p[a]) * t.get(a, 0)).real for a in t) for t in tp]
        err = max(abs(x) for x in g)
        if err < mp.mpf(10) ** (-digits + 8):
            break
        tp, g = [tp[x] for x in keep], [g[x] for x in keep]
        a = mp.matrix(len(tp), len(tp))
        for x in range(len(tp)):
            for y in range(x, len(tp)):
                a[x, y] = a[y, x] = 2 * mp.fsum((mp.conj(v) * tp[y][c]).real for c, v in tp[x].items() if c in tp[y])
        sol = mp.lu_solve(a, mp.matrix([-x for x in g]))
        dp = [mp.mpc(0)] * len(p)
        for c, t in zip(sol, tp, strict=True):
            for x, v in t.items():
                dp[x] += c * v
        # second order term of the exponential keeps the step inside the orbit up to third order; the orbit is only used through D
        p = [x + y for x, y in zip(p, dp, strict=True)]
    return {i: p[pos[i]] for i in allidx if p[pos[i]] != 0}, err, ev, len(hm) - len(keep)


def _apply(h, p):
    out = {}
    for i, j, c in h:
        out[i] = out.get(i, 0) + c * p[j]
    return out


def _pivots(a):
    piv, b = [], np.zeros((a.shape[0], 0))
    for c in range(a.shape[1]):
        t = np.c_[b, a[:, c]]
        if np.linalg.matrix_rank(t, tol=1e-8) > b.shape[1]:
            b, piv = t, [*piv, c]
    return piv


if __name__ == "__main__":
    mo = Model(sys.argv[1])
    sel = json.loads(Path(sys.argv[2]).read_text())
    res = point(mo, sel, [int(x) for x in sys.argv[4].split(",")] if len(sys.argv) > 4 else ())
    if res is None:
        print("no positive relation")
    else:
        ph, er, ev_, ng = res
        print("fields on", len(ph), "max |D| =", mp.nstr(er, 3), "unbroken hidden generators", ng, "smallest and largest non-zero vector mass^2", ev_[ev_ > 1e-6][0], ev_[-1], "largest vev", mp.nstr(max(abs(x) for x in ph.values()), 4), "smallest", mp.nstr(min(abs(x) for x in ph.values()), 4))
        Path(sys.argv[3]).write_text(json.dumps({str(i): [mp.nstr(x.real, 55), mp.nstr(x.imag, 55)] for i, x in ph.items()}))

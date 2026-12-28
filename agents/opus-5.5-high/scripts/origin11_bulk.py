# ruff: noqa: E501, E731, E741
r"""The string at the end of a four-letter ray (task origin-11, step 2): a lattice in one more dimension.

Region X = (x1, x3) large of J = X_i Y_j, written with currents that are purely left (SU(2)_X, SU(2)_Y, n) or purely right (A, R):
  left  phi + SU(2)_1 + SU(2)_1 + U(1)_n (level 12),   right  (phi + i A, one free fermion psi: flat superfield) + one minimal model k = 1 (charge Rm).
Charges (mX, mY, n | A, Rm, psi) with norm 2 mX^2 + 2 mY^2 + n^2/12 - A^2/4 - 3 Rm^2 - psi^2:
  x1, x3 = (+-1/2, 0, 1 | 1, 1/3, 0),  x2, x4 = (0, +-1/2, 1 | -1, 1/3, 0),  Lambda_i x_j x_k = (0, 0, 0 | 0, 1, 0) or (0, 0, 0 | 0, 0, 1).
Together with exp(b phi), b = 1/2, x has weights (1/6, 1/6).  The full string: replace N = <v_i, sqrt3 e_a> (signature (3, 4), determinant 300) inside Gamma by the
lattice N_b of the same charges (signature (2, 3)) and glue with the same classes.  That the result is integral and unimodular is a test.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE
"""
import itertools

import numpy as np
from origin6_lattice import from_pari, pari, to_pari
from origin9_gamma import characteristic, generate, lll, short
from origin9_mixed import load
from origin10_roads import commuting, four_cycles

NB = np.diag([2, 2, 1 / 12, -1 / 4, -3, -1.0])
X = np.array([(0.5, 0, 1, 1, 1 / 3, 0), (0, 0.5, 1, -1, 1 / 3, 0), (-0.5, 0, 1, 1, 1 / 3, 0), (0, -0.5, 1, -1, 1 / 3, 0)])
G = np.array([(0, 0, 0, 0, 1, 0), (0, 0, 0, 0, 0, 1.0)])
TO = np.diag([np.sqrt(2), np.sqrt(2), 1, 1 / 2, np.sqrt(3), 1])  # orthonormal coordinates (n is dropped)
A5 = np.array([-2, -1, 2, 1])  # Z5 charges of x1..x4: 2 a_i = a_(i+1) + a_(i+2) mod 5
near = lambda x: np.abs(x - np.round(x)).max() < 1e-4


def ints(b, m):
    """Basis of {x in lattice b : x m^T = 0}."""
    y = np.round(b @ (m.T @ m) @ b.T * 5040).astype(int)
    return lll(from_pari(pari.matkerint(to_pari(y))).T.astype(float) @ b)


def frame(p, r):
    """Order the cycle; f = projected left letters, e = right letters (rows); any numbers of left and right coordinates."""
    A = np.array([(-2, 1, 1, 0), (0, -2, 1, 1), (1, 0, -2, 1), (1, 1, 0, -2)]) / np.sqrt(3)
    for s in itertools.permutations(range(4)):
        q, t = p[list(s)], r[list(s)]
        if s[0] == 0 and round(3 * q[0] @ q[2]) == -4 and round(3 * q[1] @ q[3]) == -4:
            miss = [(t.sum(0) / 3 - x) * np.sqrt(3) for x in t]
            e = np.array([miss[(a + 1) % 4] for a in range(4)])
            f = np.linalg.pinv(A) @ q
            assert np.abs(A @ f - q).max() < 1e-5
            return f, e


drop = lambda z: np.asarray(z) * np.array([1, 1, 0, 1, 1, 1.0])
lb = lambda z: (drop(z) @ TO)[[0, 1, 3, 4, 5]]


def bulk_lattice():
    """N_b (signature (2, 3), determinant 300): products of x_i and Lambda x x neutral under n and Z5."""
    I = generate(np.vstack([X, G]) @ TO @ np.diag([1, 1, 1 / np.sqrt(12), 1, 1, 1]))
    t = np.array([1, 1, 1, -1, -1, -1.0])
    assert len(I) == 6 and near((I * t) @ I.T) and abs(abs(np.linalg.det((I * t) @ I.T)) - 1) < 1e-4
    zero = [sum(c * x for c, x in zip(cs, X, strict=True)) for cs in itertools.product(range(-3, 4), repeat=4) if sum(cs) == 0 and (np.array(cs) @ A5) % 5 == 0 and sum(map(abs, cs)) < 9]
    Nb = lll(generate(np.array([lb(z) for z in [G[0], G[1], *zero]])))
    assert len(Nb) == 5 and abs(abs(np.linalg.det((Nb * t[[0, 1, 3, 4, 5]]) @ Nb.T)) - 300) < 1e-2
    return Nb


def bulk(b, sig, nl, p, r, more=None):
    """Lattice of the string at the end of the ray of the four fields (p, r), one dimension more; `more` = other vectors orthogonal to the ray, carried along."""
    n, nr = b.shape[1], b.shape[1] - nl
    f, e = frame(p, r)
    u = np.linalg.svd(f)[2]
    W = np.zeros((7, n))
    W[:3, :nl], W[3:, nl:] = u[:3], e
    N = ints(b, np.eye(n) - W.T @ W)
    assert abs(abs(np.linalg.det((N * sig) @ N.T)) - 300) < 1e-2
    xp = np.hstack([f, e]) / np.sqrt(3)
    sg = np.r_[np.sqrt(3) / 5 * A5 @ f, np.zeros(nr)]
    assert near((N * sig) @ xp.T) and near((N * sig) @ sg)
    d = X[1] - X[0]
    sb = np.array([-2 / 5, -1 / 5, 0, 0, 0, 0])
    k = next(k for k in range(5) if near(np.array([(sb + k * d) @ NB @ (sb + k * d) - (sg * sig) @ sg])))
    sb = sb + k * d
    cl, cr = u[3:], np.linalg.svd(e)[2][4:]
    pinv = np.linalg.pinv(N)
    rows = [np.r_[np.zeros(nl - 3), z[:2], np.zeros(nr - 4), z[2:]] for z in bulk_lattice()]
    cls = {}
    for g in b:
        uu = W.T @ (W @ g)
        hit = next((q for q in itertools.product(range(12), range(5), range(5)) if near((uu - (q[0] * xp[0] + q[1] * (xp[1] - xp[0]) + q[2] * sg)) @ pinv)), None)
        assert hit, "class"
        cls[hit] = cls.get(hit, 0) + 1
        z = lb(hit[0] * X[0] + hit[1] * d + hit[2] * sb)
        rows.append(np.r_[cl @ g[:nl], z[:2], cr @ g[nl:], z[2:]])
    out = lll(generate(np.array(rows)))
    s = np.r_[np.ones(nl - 1), -np.ones(nr - 1)]
    gr = (out * s) @ out.T
    assert len(out) == n - 2 and near(gr) and abs(abs(np.linalg.det(gr)) - 1) < 1e-3, "not unimodular"
    if more is not None:
        more = np.array([np.r_[cl @ x[:nl], 0, 0, cr @ x[nl:], 0, 0, 0] for x in more])
    return out, s, nl - 1, more


def content(b, sig, nl):
    v = short(b, None, 3)
    l, r = (v[:, :nl] ** 2).sum(1), (v[:, nl:] ** 2).sum(1)
    eq = lambda x, y: np.abs(x - y) < 1e-4
    w = short(b, characteristic(b, sig) / 2, 2.75)
    lf, rf = (w[:, :nl] ** 2).sum(1), (w[:, nl:] ** 2).sum(1)
    t = np.round(r[eq(l, 1 + r) & (r < 1 - 1e-4)], 4)
    return dict(tachyons=dict(zip(*map(list, np.unique(t, return_counts=True)), strict=True)), roots=int((eq(l, 2) & (r < 1e-4)).sum()), scalars=int((eq(l, 2) & eq(r, 1)).sum()), right_currents=int(((l < 1e-4) & eq(r, 1)).sum()), fermions=int((eq(lf, 2) & eq(rf, 0.75)).sum()), gravitini=int(((lf < 1e-4) & eq(rf, 0.75)).sum()), min_fermion_right=round(float(rf[lf < 1e-4].min()), 4) if (lf < 1e-4).any() else None)


if __name__ == "__main__":
    for name in ("D4_closed_a", "D4_nosusy_closed", "D4_closed_quarks"):
        b, sig, nl = load(name)
        print(name, "D = 4", content(b, sig, nl), flush=True)
        P, R, cs = four_cycles(name)
        for c in cs[:3]:
            B = bulk(b, sig, nl, P[list(c)], R[list(c)])
            print("   D = 5", c, content(*B[:3]), flush=True)
    b, sig, nl = load("D4_closed_a")
    P, R, cs = four_cycles("D4_closed_a")
    for c, d in commuting(P, R, cs):
        five = bulk(b, sig, nl, P[list(c)], R[list(c)], np.hstack([P[list(d)], R[list(d)]]))
        B, s, m, v = five
        six = bulk(B, s, m, v[:, :m], v[:, m:])
        q = content(*six[:3])
        print("two roads", c, d, "D = 5", content(B, s, m), "D = 6", q, flush=True)

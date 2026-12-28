# ruff: noqa: E501, E741
r"""Which group is left in a vacuum with roots mixed, and how the massless fermions of each half transform  (task nosusy-class).

The unbroken generators of nosusy_nine_matter.vectors are combinations of Cartan and root generators.  Here they are written as matrices on the scalars and on the fermions of each half (test: they annihilate the vevs, close, and
leave the fermion mass matrix invariant).  A generic unbroken element gives the Cartan torus left; simple factors from the roots with respect to it; fermion weights from its eigenvalues on the massless space.
"""
from collections import Counter

import numpy as np
from nosusy_nine_matter import fermion_matrix, vectors
from nosusy_nine_model import key, ladder


def sign_gauge(C, gen, r, l):
    """E_r E_l -> E_(r + l) for l a gaugino weight, E_-l the adjoint of E_l; None if r + l is not a weight."""
    def e(x):
        return (gen[key(x)], 1) if key(x) in gen else (gen[key(-x)], -1)
    # e_x cocycle generators, E_x = s e_x (positive), E_-x = adjoint = s C(x, -x) e_-x
    def coef(x):
        s, o = e(x)
        return s if o == 1 else s * C(-x, x)
    return coef(r) * coef(l) * C(r, l) * coef(r + l)


def raising(s, weights, cl, half):
    """{root: matrix of E_r} for the positive roots, rows = weights; cl = class (-1: gaugino); copies are repeated rows."""
    at, cp, seen = {}, np.zeros(len(weights), int), Counter()
    for n, (w, c) in enumerate(zip(weights, cl, strict=True)):
        k = (int(c), key(w))
        cp[n] = seen[k]
        at[(*k, seen[k])] = n
        seen[k] += 1
    out = {}
    for r, _, _ in s.rec:
        E = np.zeros((len(weights),) * 2)
        for n in range(len(weights)):
            m = at.get((int(cl[n]), key(weights[n] + r), cp[n]))
            if m is not None:
                C, g = s.co[half, max(int(cl[n]), 0)], s.gen[half, max(int(cl[n]), 0)]
                E[m, n] = sign_gauge(C, g, r, weights[n]) if cl[n] < 0 else ladder(C, g, r, weights[n])
        out[key(r)] = E
    return out


def recipe_signs(s, E):
    """sigma(r): E_r = sigma(r) x (the same nested commutators of the simple generators in every representation); 0 where E_r = 0."""
    can, sg = {}, {}
    for r, a, b in s.rec:
        k = key(r)
        can[k] = E[k] if a is None else can[key(a)] @ can[key(b)] - can[key(b)] @ can[key(a)]
        z = float((can[k] * E[k]).sum())
        sg[k] = int(np.sign(z))
        assert np.abs(can[k] - sg[k] * E[k]).max(initial=0) < 1e-9
    return sg


def rep(weights, names, E, flip=None):
    """List of matrices, one per generator in names."""
    out = []
    for t, r in names:
        if t == "H":
            out.append(np.diag(1j * (weights @ r)))
            continue
        e = E[key(r)] * (1 if flip is None else flip[key(r)])
        out.append(1j * (e + e.T) / np.sqrt(2) if t == "+" else (e - e.T) / np.sqrt(2))
    return np.array(out)


def left(s, f):
    """Unbroken algebra: (rank, simple factors as dimensions, dimension of the centre) and per half the massless weights under its torus."""
    e, U, names, _ = vectors(s, f)
    K = U[:, e < 1e-6]
    ES = raising(s, s.W, s.C, 0)
    T = rep(s.W, names, ES)
    sig = recipe_signs(s, ES)
    # structure constants from a faithful set: scalars + fermions of half 0 and 1
    data = []
    for a in (0, 1):
        P, cl, M = fermion_matrix(s, f, a)
        E = raising(s, P, cl, a)
        z = recipe_signs(s, E)
        if a == 0:
            assert all(z[k] * sig[k] >= 0 for k in z)
            sig = {k: z[k] or sig[k] or 1 for k in z}
        R = rep(P, names, E, {k: sig[k] * (z[k] or 1) for k in z} if a else None)
        data.append((R, M))
    X = [np.einsum("gk,gij->kij", K, y) for y in (T, data[0][0], data[1][0])]
    err = [float(np.abs(X[0] @ f).max()), *[float(max(np.abs(x.transpose(0, 2, 1) @ M + M @ x).max(), 0)) for x, (_, M) in zip(X[1:], data, strict=True)]]
    n = K.shape[1]
    F = np.concatenate([x.reshape(n, -1) for x in X], 1)
    F = np.hstack([F.real, F.imag])
    pin = np.linalg.pinv(F)
    ad = np.zeros((n, n, n))
    close = 0.
    for i in range(n):
        c = np.concatenate([(x[i][None] @ x - x @ x[i][None]).reshape(n, -1) for x in X], 1)
        c = np.hstack([c.real, c.imag])
        ad[i] = c @ pin                                                  # [X_i, X_j] = ad[i][j, k] X_k
        close = max(close, float(np.abs(ad[i] @ F - c).max()))
    g = np.random.default_rng(1).normal(size=n)                          # a generic element: any choice gives a torus
    G = np.einsum("i,ijk->jk", g, ad)
    sv = np.linalg.svd(G.T)
    t = sv[2][(sv[1] < 1e-7)]                                             # centraliser of the generic element (a torus)
    kill = np.einsum("iab,jba->ij", ad, ad)
    ev, uv = np.linalg.eigh(kill)
    centre = uv[:, np.abs(ev) < 1e-7]
    return {"dim": n, "rank": len(t), "centre": centre.shape[1], "errors": [*err, close]}, X, data, t, ad, centre


def joint(mats, seed=5):
    """Joint eigenvalues (rows) of commuting Hermitian matrices."""
    c = np.random.default_rng(seed).normal(size=len(mats))
    _, u = np.linalg.eigh(np.einsum("k,kij->ij", c, mats))
    w = np.einsum("ji,kjl,li->ik", u.conj(), mats, u, optimize=True)
    assert np.abs(w.imag).max(initial=0) < 1e-6
    return w.real


def content(s, f):
    """Group left (name, level of each simple factor, number of U(1)s) and the massless left-handed fermions of each half as {(Dynkin labels per factor, U(1) charges): number}, plus the same before removing the massive ones."""
    r, X, data, t, ad, centre = left(s, f)
    roots = joint(1j * np.einsum("ti,ijk->tjk", t, ad))
    roots = roots[np.abs(roots).max(1) > 1e-5]
    from nosusy_z3_class import algebra
    fac, todo = [], roots
    while len(todo):                                                     # connected components of the roots
        comp, grew = np.abs(todo @ todo[0]) > 1e-5, True
        while grew:
            n = (np.abs(todo @ todo[comp].T) > 1e-5).any(1)
            grew, comp = n.sum() > comp.sum(), n
        x = todo[comp]
        k = 2 / (x**2).sum(1).max()                                       # level: roots of norm 2 / k
        a = algebra(x * np.sqrt(k))
        assert len(a) == 1, "not simply laced"
        fac.append((a[0][0], round(float(k), 3), a[0][1] / np.sqrt(k)))
        todo = todo[~comp]
    J = np.vstack([z for _, _, z in fac]) if fac else np.zeros((0, len(t)))
    U = np.linalg.svd(J)[2][len(J):] if len(J) else np.eye(len(t))
    out = []
    for x, (_, M) in zip(X[1:], data, strict=True):
        h = 1j * np.einsum("ti,ijk->tjk", t, x)
        u, sv, vh = np.linalg.svd(M)
        z = vh[sv < 1e-7].conj().T
        w = joint(np.einsum("ji,kjl,lm->kim", z.conj(), h, z, optimize=True))
        n = Counter()
        for q in w:
            lab = tuple(tuple(np.round(2 * (b @ q) / (b * b).sum(1)).astype(int).tolist()) for _, _, b in fac)
            if all(i >= 0 for y in lab for i in y):
                n[lab, tuple((np.round(U @ q, 4) + 0.).tolist())] += 1
        out.append(n)
    return r, [(a, b) for a, b, _ in fac], fac, U, t, out

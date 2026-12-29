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


def rep(M, p):
    """All generators, in the basis of generators(M), on the span of the weights p (norm 2, closed under the gauge group); simple roots act with sign +1."""
    B = null_free_basis(M)
    n = len(p)
    look = {tuple(np.round(x, 3) + 0.): i for i, x in enumerate(p)}
    E = {}
    names = {tuple(np.round(x, 3) + 0.): k for k, x in enumerate(M.pos)}

    def shift(k):
        e = np.zeros((n, n))
        for i, x in enumerate(p):
            j = look.get(tuple(np.round(x + M.pos[k], 3) + 0.))
            if j is not None:
                e[j, i] = 1
        return e
    for k in M.simple:
        E[k] = shift(k)
    f = M.pos @ np.random.default_rng(1).normal(size=M.pos.shape[1])
    ip = np.round(M.pos @ M.pos.T).astype(int)
    for k in np.argsort(f):                                         # the same words as in Model
        if k in E:
            continue
        for j in M.simple:
            if ip[k, j] == 1:
                m = names[tuple(np.round(M.pos[k] - M.pos[j], 3) + 0.)]
                E[k] = E[j] @ E[m] - E[m] @ E[j]
                break
    out = [np.diag(p @ b).astype(complex) for b in B]
    for k in range(len(M.pos)):
        out += [(E[k] + E[k].T) / np.sqrt(2), 1j * (E[k] - E[k].T) / np.sqrt(2)]
    return np.array(out)


def multiplets(M, p):
    lab = np.arange(len(p))
    d = np.array([[False] * len(p)] * len(p))
    for a in M.pos:
        q = p + a
        d |= np.abs(q[:, None] - p[None]).max(-1) < 1e-4
    d |= d.T | np.eye(len(p), dtype=bool)
    while True:
        new = np.array([lab[r].min() for r in d])
        if (new == lab).all():
            return lab
        lab = new


def matter(M, x, p, n, seed=0):
    """Simple ideals and U(1)s of the unbroken algebra (dimensions) and the net number of (3, 2) under every pair of ideals of dimension 8 and 3.

    p, n: left-handed fermions, distinct weights within one (class, half) block."""
    N = unbroken(M, x)[3]
    if not len(N):
        return [], []
    F = rep(M, p)
    X = np.tensordot(N, F, 1)                                       # unbroken generators on the fermions
    rng = np.random.default_rng(seed)
    lab = multiplets(M, p)
    r = rng.uniform(1, 2, lab.max() + 1)[lab]
    S = np.tensordot(N, generators(M)[0], 1)
    form = np.einsum("aij,bji,i->ab", X, X, r).real + 1.7 * np.einsum("aij,bji->ab", S, S).real
    ev, U = np.linalg.eigh((form + form.T) / 2)
    ideals, start = [], 0
    for i in range(1, len(ev) + 1):
        if i == len(ev) or ev[i] - ev[i - 1] > 1e-5 * ev[-1]:
            ideals.append(np.arange(start, i))
            start = i
    dims = [len(i) for i in ideals]
    nets = []
    w = np.asarray(n, float)
    for a in ideals:
        if len(a) != 8:
            continue
        for b in ideals:
            if len(b) != 3:
                continue
            c = U[:, a] @ rng.normal(size=8)
            y = U[:, b] @ rng.normal(size=3)
            A, Y = np.tensordot(c, X, 1), np.tensordot(y, X, 1)
            nets.append(quark_index(A, Y, w))
    return dims, nets


def quark_index(A, Y, w):
    """Net (3, 2): sum of w tr A^3 Y^2 over that of one (3, 2), with the scales of A and Y read from their eigenvalues in the smallest multiplet."""
    a2 = A @ A
    tr = np.einsum("ij,ji,i->", a2 @ A, Y @ Y, w).real
    e = np.linalg.eigvalsh(A)
    y = np.linalg.eigvalsh(Y)
    y = np.unique(np.round(y[y > 1e-6], 6))
    e = np.unique(np.round(e, 6))
    # eigenvalues of the triplet: three numbers with sum zero among those of A, minus of them too; take the triple whose square sum is least
    best = None
    pos = e[np.abs(e) > 1e-6]
    for i in range(len(pos)):
        for j in range(i, len(pos)):
            k = -(pos[i] + pos[j])
            if np.abs(pos - k).min() < 1e-4:
                s = pos[i] ** 2 + pos[j] ** 2 + k ** 2
                if best is None or s < best[0] - 1e-6:
                    best = (s, abs(pos[i] ** 3 + pos[j] ** 3 + k ** 3))
    if best is None or not len(y) or best[1] < 1e-9:
        return 0.
    return round(float(tr / best[1] / (2 * y[0] ** 2)), 3)

# ruff: noqa: E501, E741
r"""One-loop mass of every massless scalar of a string, linear in numbers of light vectors  (task nosusy-htypes).

Smooth part of the mass of the scalar with left charge q (class i, roots of L_i outside M).  The two-point function is a Jacobi form of index q^2/2 = 1 in the left variables; its theta components
have negative weight, so they are fixed by their polar terms: vectors p of M* + a delta with p^2 - mu^2/2 < 2, mu = p.q taken in (-1, 1].  The right side only sees the coset of p in M*/M
up to the symmetries that fix c_i, that is (p.c_i mod 1, p^2 mod 2).  So m^2 = sum_f c_f n_f(q) with universal c_f.   `features` counts n_f; `fit` finds c_f from integrated masses and from
the exact slopes of nosusy_htypes_classes (mean over three charges with sum zero).
"""
from collections import Counter

import numpy as np
from nosusy_htypes_classes import Vectors, glue, whole


def table(X):
    """[(a, sign, coset data (4 values of p.c_i mod 1, p^2 mod 2), p)] of the light vectors: norms 1/3 .. 2 of all cosets."""
    d, v = X.d, X.v
    P, A, Nn = [], [], []
    for a, ns in ((0, (2 / 3, 4 / 3, 2.)), (1, (0., 1 / 3, 2 / 3, 1., 4 / 3, 5 / 3, 2.))):
        for n in ns:
            for k in range(3):
                p = X.get(k, a, n)[0]
                P.append(p)
                A.append(np.full(len(p), a))
                Nn.append(np.full(len(p), n))
    P, A, Nn = np.vstack(P), np.concatenate(A), np.concatenate(Nn)
    x = P - A[:, None] * d
    C = np.array([glue(X, 0), *[glue(X, j) for j in range(3)]])
    # class 0: coset of roots of L outside M, represented by one of them
    R, j = X.get(0, 0, 2.)
    R = R[(j == 0)]
    R = R[whole(R @ v - 1 / 3)]
    if len(R):
        C[0] = R[0]
    pr = np.round(3 * (x @ C.T)).astype(int) % 3
    nx = np.round(3 * ((x * x).sum(1) % 2)).astype(int) % 6
    # x is known modulo M only up to sign choices of delta: the norm mod 2 of x + (element of M) is well defined
    s = np.where(A == 0, 1 - 2 * (np.round(2 * P @ d).astype(int) % 2), 1)
    return {"P": P, "a": A, "n": np.round(3 * Nn).astype(int), "pr": pr, "nx": nx, "s": s, "C": C}


def features(T, i, q):
    """Counter {(a, x.c, x^2 mod 2 (x 3), p^2 (x 3), mu (x 3))} of the scalar q in class i, p and -p together."""
    mu = np.round(3 * (T["P"] @ q)).astype(int)
    pr, nx = T["pr"][:, i], T["nx"]
    # inside c-perp the coset 0 and +-c have the same norm: separate them
    k = (mu > -3) & (mu <= 3) & (T["n"] - mu * mu / 6 < 6 - 1e-6)
    out = Counter()
    zero = (T["pr"] == 0).all(1) & (nx == 0)
    for a, r, x, z, n, m, s in zip(T["a"][k], pr[k], nx[k], zero[k], T["n"][k], mu[k], T["s"][k], strict=True):
        if r == 2:                                                       # p -> -p
            m = -m if m != 3 else 3
            r = 1
            if m == 2:                                                   # keep mu in (-1, 1]: cannot happen, mu = -r/3 mod 1
                raise ValueError
        out[int(a), int(r), int(x), bool(z) if r == 0 and x == 0 else False, int(n), abs(int(m)) if r == 0 else int(m)] += int(s)
    return out


def matrix(T, i, Q):
    """{key: numbers} for many charges Q of class i at once: (keys, matrix len(Q) x keys)."""
    mu = np.round(3 * (Q @ T["P"].T)).astype(int)                        # charges x vectors
    r, x, n = T["pr"][:, i], T["nx"], T["n"]
    zero = (T["pr"] == 0).all(1) & (x == 0)
    m = np.where(r[None] == 2, -mu, mu)
    m = np.where(r[None] == 0, np.abs(m), m)
    ok = (mu > -3) & (mu <= 3) & (n[None] - mu * mu / 6 < 6 - 1e-6)
    code = ((((T["a"] * 2 + (r > 0)) * 6 + x) * 2 + zero) * 8 + n)[None] * 8 + m + 3
    a, b = np.nonzero(ok)
    u, inv = np.unique(code[a, b], return_inverse=True)
    out = np.zeros((len(Q), len(u)))
    np.add.at(out, (a, inv), T["s"][b])
    return u.tolist(), out


def name(code):
    """Readable form of a key: (a, p.c = 0 or 1/3, 3 x^2 mod 6, coset zero, 3 p^2, 3 mu)."""
    code, m = divmod(code, 8)
    code, n = divmod(code, 8)
    code, z = divmod(code, 2)
    code, x = divmod(code, 6)
    a, r = divmod(code, 2)
    return a, r, x, bool(z), n, m - 3

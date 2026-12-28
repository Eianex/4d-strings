# ruff: noqa: E501, E731, E741
r"""Lattice tools for the string at the end of a triangle ray, and the signs of the exchange (task origin-12, step 3).

Three fields (p_i; R), p1 + p2 + p3 = 0.  With v = (p_1; 0): P0 = {x in Gamma : x.v integral} + Z v holds (p_i; 0) and (0; R) separately, so the three letters are a
flat plane at its SU(3) point.  Opening it: N = isotropic plane of (A2 left) + (A2 right), bulk = N_perp / N, and the norm -1 vector (0; R) splits off (it becomes a
space-time direction).  sigma acts on the vectors fixed by S with a sign eps, a homomorphism to +-1.  The program that uses this is origin12_chain.py.
"""
import numpy as np
from origin6_lattice import from_pari, pari, to_pari
from origin9_gamma import generate, lll

near = lambda x: np.abs(x - np.round(x)).max(initial=0) < 1e-4


def kernel(b, M):
    """Basis of {x in lattice b : x M = 0}."""
    y = np.round((b @ M) @ (b @ M).T * 5040).astype(int)
    k = from_pari(pari.matkerint(to_pari(y))).T.astype(float)
    return lll(k @ b)


def neighbour3(b, sig, v):
    """{x : x.v integral} + Z v for v of order 3 and even norm."""
    x = np.round(3 * ((b * sig) @ v)).astype(int)
    assert near(3 * ((b * sig) @ v))
    k = from_pari(pari.matkerint(to_pari(np.r_[x, 3][None])))[: len(b)].T.astype(float)
    out = lll(generate(np.vstack([lll(k @ b), v])))
    g = (out * sig) @ out.T
    assert near(g) and abs(abs(np.linalg.det(g)) - 1) < 1e-3
    return out


def fit(F, y):
    """eps on the lattice F of fixed vectors: solve prod eps(basis)^(coefficients) = y over F2.  Returns (solution, number of free directions)."""
    fb, X = F
    c = X @ np.linalg.pinv(fb)
    assert near(c)
    m = np.hstack([np.round(c).astype(int) % 2, np.array(y)[:, None]])
    r, piv = 0, []
    for j in range(len(fb)):
        i = next((i for i in range(r, len(m)) if m[i, j]), None)
        if i is None:
            continue
        m[[r, i]] = m[[i, r]]
        for t in range(len(m)):
            if t != r and m[t, j]:
                m[t] ^= m[r]
        piv.append(j)
        r += 1
    assert not m[r:, -1].any(), "the signs are not a homomorphism"
    e = np.zeros(len(fb), int)
    e[piv] = m[:r, -1]
    return e, len(fb) - r


def exchange_signs(b, S, nl):
    """(x + S x, sign) for a basis x: E_x E_Sx is mapped to E_Sx E_x, so eps(x + S x) = (-1)^(x.Sx + x.x) (vertex operators of odd norm anticommute)."""
    sig = np.r_[np.ones(nl), -np.ones(b.shape[1] - nl)]
    x = np.vstack([b, b[1:] + b[:-1]])
    y = x @ S
    q = np.round(((x * sig) * y).sum(1) + ((x * sig) * x).sum(1)).astype(int) % 2
    return x + y, q.tolist()


def intker(P0, N, sig):
    """Vectors of P0 orthogonal to the rows of N."""
    x = np.round((P0 * sig) @ N.T).astype(int)
    k = from_pari(pari.matkerint(to_pari(x.T))).T.astype(float)
    return k @ P0


# ruff: noqa: E501, E741
r"""M25: D = 0 of the two vacua refined in 80 digits with rational charges  (task m25-paper)

In the frame of seed() and second() every off-diagonal D-term vanishes by itself (orthogonal copies, colours or doublets), so only commuting generators are left:
D_i = sum over components w_i |v|^2 exp(2 w.t) + size A_i = 0, a convex problem in t.  F = 0 is an identity of the family (checked in the same digits by the zero pattern in m25_paper_vacuum.dW).
Run: python FILE
"""
from fractions import Fraction

import mpmath as mp
import numpy as np
from m25_paper_model import load
from m25_paper_vacuum import KINDS, TRI, TWO_A, TWO_B, second, seed

mp.mp.dps = 80
C3 = [[1, 0], [-1, 1], [0, -1]]


def frac(v):
    out = [Fraction(float(z)).limit_denominator(72) for z in v]
    assert max(abs(float(a) - b) for a, b in zip(out, v, strict=True)) < 1e-6                    # x is stored with 9 digits
    return out


def refine(start, size="0.01"):
    s, _ = load(0)
    q = np.array([x[1] for x in s.st["N"]])
    Q = {k: q[list(v)].mean(0) for k, v in KINDS.items()}
    W, v2 = [], []
    for k, v in start().items():
        for i in np.argwhere(np.abs(v) > 0):
            w = frac(Q[k])
            c = [0, 0]
            if k in TRI:
                c = [TRI[k] * z for z in C3[i[1]]]
            a = (1 - 2 * int(i[-1])) if k in TWO_A else 0
            b = (1 - 2 * int(i[-1])) if k in TWO_B else 0
            W.append([*w, *[Fraction(z) for z in (*c, a, b)]])
            v2.append(mp.mpf(repr(float(abs(v[tuple(i)]))))**2 * mp.mpf(size))
    A = [*frac(s.A), *[Fraction(0)] * 4]
    # independent directions
    M = np.array([[float(z) for z in w] for w in [*W, A]])
    piv, base = [], np.zeros((0, len(M)))
    for j in range(M.shape[1]):
        if np.linalg.matrix_rank(np.vstack([base, M[:, j]]), tol=1e-8) > len(base):
            base = np.vstack([base, M[:, j]])
            piv.append(j)
    W = [[mp.mpf(w[j].numerator) / w[j].denominator for j in piv] for w in W]
    A = [mp.mpf(A[j].numerator) / A[j].denominator for j in piv]
    x = mp.mpf(size) / max(abs(z) for z in A)
    n, m = len(piv), len(W)
    t = mp.matrix(n, 1)
    def D(t):
        z = [v2[r] * mp.exp(2 * mp.fsum(W[r][i] * t[i] for i in range(n))) for r in range(m)]
        return mp.matrix([mp.fsum(W[r][i] * z[r] for r in range(m)) + x * A[i] for i in range(n)]), z
    def f(t):
        z = D(t)[1]
        return mp.fsum(z) / 2 + x * mp.fsum(A[i] * t[i] for i in range(n))
    for _ in range(200):
        d, z = D(t)
        if max(abs(y) for y in d) < mp.mpf(10)**-60:
            break
        H = mp.matrix([[2 * mp.fsum(W[r][i] * W[r][j] * z[r] for r in range(m)) for j in range(n)] for i in range(n)])
        dt, a = mp.lu_solve(H, -d), mp.mpf(1)
        while f(t + a * dt) > f(t) and a > mp.mpf(2)**-30:
            a /= 2
        t = t + a * dt
    d, z = D(t)
    return {"V_D = sum D^2 / 2": mp.nstr(mp.fsum(y * y for y in d) / 2, 3), "equations": n, "components on": m, "least and largest |v|": [mp.nstr(mp.sqrt(min(z)), 4), mp.nstr(mp.sqrt(max(z)), 4)]}


if __name__ == "__main__":
    print("vacuum 1", refine(seed))
    print("vacuum 2", refine(second))

# ruff: noqa: E501, E741
"""build-twosizes: pairs light because their charge is broken late: complete search  (report build-twosizes.md)

problem PATH OUT : writes the problem for build_twosizes.cpp
"""
import sys
import warnings

import build_lepton as BL
import build_m74 as A
import numpy as np
from sixth_susy_parity import coordinates

warnings.filterwarnings("ignore")
NAMES = "dtwhs"


def brake(kY, cox=6., step=.2):
    """[(log10 m, 1/alpha of the brake, inverse couplings without extra pairs, shift of one pair of each kind at m)]"""
    k, out, L, l10 = np.array([1, 1, kY]), [], np.log10, np.log(10) / 2 / np.pi
    a0 = np.array([1 / .1180, 127.95 * .23122, 127.95 * (1 - .23122)])
    S = np.array([BL.SHIFT[q] for q in NAMES]) / k * l10
    for m in np.arange(8., 12.55, step):
        lo, hi = .5, 200.
        for _ in range(60):
            y = (lo + hi) / 2
            lo, hi = (y, hi) if 1.1e18 * y**.5 * np.exp(-2 * np.pi * y / cox) > 10**m and y > cox / 12.6 else (lo, y)
        out.append((m, lo, (a0 + l10 * (np.array([7, 19 / 6, -41 / 6]) * (m - L(91.19)) + np.array([3, -1, -11]) * (17.7 - m))) / k, S * (17.7 - m)))
    return out


def sets(M):
    """{kind: (copies, mirrors)}"""
    P, y = M.P, np.round(6 * M.P @ M.Y, 2) + 0.
    c, w = np.round(P @ M.c.T).astype(int), np.round(P @ M.w[0]).astype(int)
    out = {}
    for q, (cc, ww, yy) in zip(NAMES, BL.KINDS.values(), strict=True):
        out[q] = np.flatnonzero((c == cc).all(1) & (w == ww) & (abs(y - yy) < .02)), np.flatnonzero((c == (-cc[0], 0)).all(1) & (w == -ww) & (abs(y + yy) < .02))
    return out


def size(q, n, m):
    """extra pairs of a kind: one H pair is the light Higgs, w is its own mirror"""
    return min(n, m) - (q == "h") if q != "w" else n // 2


def problem(M, kY, out, cox=6., step=.2):
    """file for build_twosizes.cpp: whole charges of the pairs, kinds of neutral fields (whole and plain charges), forces for every m"""
    S = np.vstack([M.c, M.w])
    _, f = coordinates(M.P, S)
    X, F = f(M.P), sets(M)
    full = {q: size(q, len(I), len(J)) for q, (I, J) in F.items()}
    N = np.array(list({BL.key(M.P[i]): i for i in M.at["N"]}.values()))
    q = np.linalg.svd(M.P[N])[2][:np.linalg.matrix_rank(M.P[N], tol=1e-6)]
    B = brake(kY, cox, step)
    with open(out, "w") as g:
        print(X.shape[1], *[full[q] for q in NAMES], file=g)
        for K in [K for k in NAMES for K in F[k]]:
            print(len(K), file=g)
            for i in K:
                print(*X[i], file=g)
        print(len(N), len(q), file=g)
        for i in N:
            print(*X[i], *np.round(M.P[i] @ q.T, 12), file=g)
        print(len(B), file=g)
        for m, y, a, D in B:
            print(round(m, 3), *(a - y), *D.ravel(), file=g)
    print("extra pairs", full, "kinds of neutral fields", len(N), "rank", len(q))
    return N


if __name__ == "__main__":
    if sys.argv[1] == "problem":
        problem(A.load(sys.argv[2]), 13 / 6, sys.argv[3])

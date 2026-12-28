# ruff: noqa: E501, E741
r"""D = 8, quarter turn (M = 8), sixth turn (M = 12) and others: can the half turn inside them be free of tachyons by itself?  (task origin-20)

Linear programs of origin19_types.py for the left side (modular functions of weight -3, positive numbers of states, no tachyon of the full turn), for every type of left turn.
Demand on the half turn g^(M/4): it is a string of the space of origin20_room.py, so
    clean   no left state of energy <= -1/4 in its sector, kept or removed;
    lambda  exactly 4 states of energy -1/2 in the sector of h;
    256     exactly 256 massless left states in its sector.
gap = least total violation (rows made orthonormal): 0 means allowed, above 1e-3 excluded.
Run: python FILE 8 12
"""
import sys
from collections import Counter

import numpy as np
from origin19_types import program, types
from scipy.optimize import linprog


def vacuum(M, c, planes, neg):
    h = (c * (M // 2)) % M
    return -M + sum((c * j % M) * (M - c * j % M) / (2 * M) for j in planes) + neg * h * (M - h) / (4 * M)


def gap(A, b, bounds):
    m, n = A.shape
    S = linprog(np.r_[np.zeros(n), np.ones(2 * m)], A_eq=np.c_[A, np.eye(m), -np.eye(m)], b_eq=b, bounds=[*bounds, *[(0, None)] * (2 * m)], method="highs")
    return S.fun


def examine(M, planes, neg):
    """(allowed at all, gap clean, gap clean + lambda, gap clean + lambda + 256)."""
    R, names, bad, B = program(M, planes, neg)
    if R.status != 0:
        return None
    k, free = M // 4, 18 - 2 * len(planes) - neg == 0
    v1, v2 = vacuum(M, k, planes, neg), vacuum(M, 2 * k, planes, neg)
    en = np.array([x * M + (v1 if c == k else v2 if c == 2 * k else 99) for c, x, _ in names])
    c_ = np.array([x[0] for x in names])
    low, lam, zero = (c_ == k) & (en < -M / 4 + 1e-6), (c_ == 2 * k) & (np.abs(en + M / 2) < 1e-6), (c_ == k) & (np.abs(en) < 1e-6)
    vac = np.array([c == 0 and x == 0 for c, x, _ in names])
    bd = [(1, 1) if q else (0, 0) if b or w or (free and abs(x[1]) > 1e-9) else (0, None) for q, b, w, x in zip(vac, bad, low, names, strict=True)]
    _, s, vt = np.linalg.svd(B / np.abs(B).max(1, keepdims=True).clip(1e-300))
    A = vt[:(s > 1e-9 * s[0]).sum()]
    z = np.zeros(len(A))
    # the number 256 with a row of size 1
    return gap(A, z, bd), gap(np.r_[A, lam[None]], np.r_[z, 4], bd), gap(np.r_[A, lam[None], zero[None] / 64], np.r_[z, 4, 4], bd)


if __name__ == "__main__":
    for M in [int(x) for x in sys.argv[1:]]:
        out = {}
        for planes, neg in types(M):
            r = examine(M, planes, neg)
            if r:
                out[str(dict(Counter(planes))), neg] = r
        G = np.array(list(out.values()))
        for i, t in enumerate(("clean", "clean, 4 lambda", "clean, 4 lambda, 256")):
            ok = [k for k, g in zip(out, G[:, i], strict=True) if g < 1e-6]
            rest = G[G[:, i] >= 1e-6, i]
            print("M", M, "types allowed", len(out), "|", t, ":", len(ok), "left", ok[:8], "| least gap of the others", rest.min().round(4) if len(rest) else "-", flush=True)

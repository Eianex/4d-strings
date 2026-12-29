# ruff: noqa: E501, UP031
"""The strings whose verdict changed: which fields are on in the vacuum that keeps colour and electromagnetism, and the state of the weak force (task review-nosusy, part B).

Run: python FILE INPUT.pkl MASSES.pkl SCAN.json V ...
"""
import json
import pickle
import sys

import numpy as np
from nosusy_e6_engine import Left
from review_nosusy_break import matter, unbroken
from review_nosusy_parity import fermions
from review_nosusy_slope import String
from review_nosusy_vacuum import Model, descend, sizes
from review_nosusy_verdict import charges, least

inp, mass = pickle.load(open(sys.argv[1], "rb")), pickle.load(open(sys.argv[2], "rb"))
scan = {tuple(o["V"]): o for o in json.load(open(sys.argv[3]))}
L = Left("E6E6E6A2A2")
for s in sys.argv[4:]:
    V = tuple(map(int, s.split(",")))
    S = String(inp, "E6E6E6A2A2", V)
    M = Model(S, mass[V])
    rng = np.random.default_rng(7)
    F = min(least(M, np.ones(M.n, bool), 30, rng)[0], 0)
    lo, t = M.bound()
    on = t > 1e-3
    print("==", V, "least energy", round(F, 6), "charge bound", round(lo, 6), "| rank of the weights on", np.linalg.matrix_rank(M.w[on], tol=1e-5), "of", on.sum(), "-> the charge minimum is", "unique" if np.linalg.matrix_rank(M.w[on], tol=1e-5) == on.sum() else "NOT unique")
    p, n, h = fermions(S)
    for kY, cc, a, Y in charges(L, S, V, scan[V]["sm"]):
        for z in (1, -1):
            Q = Y + z * a / 2
            keep = (np.abs(M.w @ cc.T).max(1) < 1e-3) & (np.abs(M.w @ Q) < 1e-3)
            f, x = least(M, keep, 12, rng)
            if f > F + 1e-5 * (1 + abs(F)):
                continue
            f, x = descend(M, x)
            t = (np.abs((x[:3 * M.n] + 1j * x[3 * M.n:]).reshape(3, -1)) ** 2).sum(0)
            k = t > 1e-3
            d = unbroken(M, x)
            dims, nets = matter(M, x, p, n)
            # quarks by half and charge
            al = np.round(p @ cc.T).astype(int)
            col = (al == (1, 0)).all(1) * 1 - (al == (-1, 0)).all(1) * 1
            q = p @ Q
            left = {b: {float(c): int((n * col)[(h == b) & (np.abs(q * col - c) < .02) & (col != 0)].sum()) for c in np.unique(np.round((q * col)[col != 0], 2))} for b in (0, 1)}
            print(" k_Y %.4f sign %+d energy %.6f sizes (largest, total) %.3f %.3f" % (kY, z, f, *sizes(M, x)), "fields on (class, mu, weak charge, Y, |chi|^2):", [(int(M.cl[i]), round(float(M.mu[i]), 2), round(float(M.w[i] @ a / 2), 2), round(float(M.w[i] @ Y), 3), round(float(t[i]), 2)) for i in np.flatnonzero(k)])
            print("   left", d[0], "of", d[1], sorted(dims, reverse=True), "net (3,2)", nets, "| net triplets by half and charge", left)

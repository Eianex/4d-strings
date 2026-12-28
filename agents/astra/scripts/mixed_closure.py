"""Generate integer separating certificates for origin-9 D4_closed_a (0b54a13c)."""

import json
import sys
from fractions import Fraction
from itertools import combinations, product
from math import ceil, floor, lcm, sqrt
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from sympy import Matrix


def exact(x):
    assert np.max(abs(x - np.rint(x))) < 1e-5
    return np.rint(x).astype(int)


def spectrum(path):
    model = json.loads(Path(path).read_text())["D4_closed_a"]
    b = np.array(model["basis"])
    assert model["left"] == 22 and b.shape == (31, 31)
    # Enumerate both signs in the original basis with a small boundary buffer.
    r = np.linalg.qr(b.T)[1]
    z = np.zeros(31)
    out = []

    def visit(i, left):
        if i < 0:
            out.append(z.copy())
            return
        u = r[i, i + 1 :] @ z[i + 1 :]
        c = -u / r[i, i]
        h = sqrt(max(0, left)) / abs(r[i, i])
        for k in range(ceil(c - h), floor(c + h) + 1):
            z[i] = k
            visit(i - 1, left - (u + r[i, i] * k) ** 2)

    visit(30, 3 + 1e-6)
    v = np.array(out) @ b
    v = v[abs((v[:, :22] ** 2).sum(1) - 2) < 1e-6]
    norms = (v[:, 22:] ** 2).sum(1)
    roots = v[norms < 1e-6, :22]
    roots = roots[[x[np.argmax(abs(x))] > 0 for x in roots]]
    assert np.array_equal(exact(roots @ roots.T), 2 * np.eye(4))
    sc = v[abs(norms - 1) < 1e-6]
    assert len(sc) == 624
    # Nine axes, oriented by requiring triples of equal sign.
    a, b0 = np.linalg.cholesky([[2, -1], [-1, 2]])
    words = []
    for i in range(3):
        for sign in [1, -1]:
            block = (
                sc[:, 22 + 2 * i : 24 + 2 * i] @ np.array([a, b0, -a - b0]).T
                + sign * sc[:, 28 + i, None]
            )
            if np.max(abs(block - np.rint(block))) < 1e-5:
                words.append(exact(block))
                break
    labels = np.hstack(words)
    assert np.all(abs(labels).sum(1) == 3)
    orientations = [s for s in product([1, -1], repeat=9) if np.all(abs(labels @ s) == 3)]
    assert len(orientations) == 2
    keep = labels @ orientations[0] == 3
    p = sc[keep, :22]
    labs = [np.flatnonzero(x).tolist() for x in labels[keep]]
    assert len(set(map(tuple, labs))) == 80
    gram = exact(3 * p @ p.T)
    piv = np.array(Matrix(gram).rref()[1])
    assert np.linalg.matrix_rank(gram[piv]) == 22
    return labs, exact(p @ roots.T), gram[piv], piv


def constraints(labs, weights, gram, idx, piv):
    u = abs(weights[idx])
    inequalities = []
    for k in range(4):
        for i, j in combinations(range(len(idx)), 2):
            if labs[idx[i]] != labs[idx[j]] or u[i].sum() != 1 or not u[i, k]:
                continue
            if not np.array_equal(weights[idx[i]], -weights[idx[j]]):
                continue
            # Verify that this is a single ladder step, including all abelian charges.
            if not np.array_equal(
                gram[:, idx[i]] - gram[:, idx[j]], 3 * weights[idx[i], k] * weights[piv, k]
            ):
                continue
            row = -u[:, k].copy()
            row[[i, j]] = 1
            inequalities.append(row)
            for other in range(4):
                if other == k:
                    continue
                ix = np.flatnonzero(u[:, other])
                if len(ix) == 4 and all(u[ix, k]) and len({tuple(labs[idx[h]]) for h in ix}) == 1:
                    assert len({tuple(weights[idx[h]]) for h in ix}) == 4
                    inequalities.append(row + u[:, other])
    return np.array(inequalities, dtype=int).reshape(-1, len(idx))


def separate(g, h, f):
    # g x + f = 0, h x <= 0. Seek y f > 0, y g + z h >= 0, z >= 0.
    a = np.vstack([g, h])
    res = linprog(
        np.zeros(len(a)),
        A_ub=-a.T,
        b_ub=np.zeros(a.shape[1]),
        A_eq=[np.r_[f, np.zeros(len(h))]],
        b_eq=[1],
        bounds=[(None, None)] * len(g) + [(0, None)] * len(h),
    )
    if not res.success:
        assert res.status == 2
        return None
    q = [Fraction(float(x)).limit_denominator(100000) for x in res.x / max(abs(res.x))]
    den = lcm(*(x.denominator for x in q))
    cert = [int(x * den) for x in q]
    assert min(cert[len(g) :], default=0) >= 0 and min(cert @ a) >= 0 and cert[: len(g)] @ f > 0
    return cert


if __name__ == "__main__":
    labs, weights, gram, PIV = spectrum(sys.argv[1])
    certs = []
    witnesses = []
    for t in combinations(range(9), 5):
        idx = [i for i, lab in enumerate(labs) if set(lab) <= set(t)]
        g = gram[:, idx]
        c = separate(g, np.zeros((0, len(idx)), dtype=int), gram.sum(1))
        if c is None:
            res = linprog(np.ones(len(idx)), A_eq=g, b_eq=-gram.sum(1))
            assert res.success
            q = [Fraction(float(x)).limit_denominator(10000) for x in res.x]
            den = lcm(*(x.denominator for x in q))
            witnesses.append([den] + [int(x * den) for x in q])
            c = separate(g, constraints(labs, weights, gram, idx, PIV), gram.sum(1))
        assert c
        certs.append(c)
    print(json.dumps([labs, weights.tolist(), gram.tolist(), PIV.tolist(), certs, witnesses]))

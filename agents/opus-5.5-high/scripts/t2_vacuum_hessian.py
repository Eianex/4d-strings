# ruff: noqa: E501, E741, E731, UP031, B007
"""Do the flat directions of T1 or T2 survive with generic coefficients?  Hessian of W on the neutral fields (task t2-vacuum).

1. All monomials of W in the neutral fields up to a degree (exact integer rules).  2. The couplings must respect the hidden non-abelian group: the invariant
polynomials are the null space of every root generator acting as a derivation.  3. At a point with D = 0 and every F = 0 through that degree, the Hessian
W_ij has the broken gauge directions in its kernel; if there is nothing else, the point is a non-degenerate critical point modulo gauge and it survives any
terms of higher degree at small vevs (implicit function theorem).  Coefficients: one fixed choice, no search; the rank is generic (it can only be larger or equal elsewhere).
Run: python FILE TABLE.json SET.json DEGREE
"""

import json
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np
from t2_vacuum import Model
from t2_vacuum_point import algebra
from t2_vacuum_solve import terms


def monomials(m, deg):
    """Sorted tuples of neutral fields allowed in W, 3 to deg fields."""
    tm = terms(m, m.ne, m.ne, deg - 1)
    return sorted({tuple(sorted((*u, x))) for x, l in tm.items() for u in l}, key=lambda u: (len(u), u))


def invariants(m, mono):
    """Orthonormal basis (rows) of the coefficient vectors annihilated by every hidden root generator."""
    idx = list(m.ne)
    pos = {i: a for a, i in enumerate(idx)}
    _, mat, neg = algebra(m, idx)
    num = {u: k for k, u in enumerate(mono)}
    out, rows = {}, []
    for g, e in [*mat.items(), *neg.items()]:
        img = {}
        for u, k in num.items():
            for i, c in Counter(u).items():  # derivation: phi_i -> sum_j e[i, j] phi_j
                for j in np.flatnonzero(e[pos[i]]):
                    v = list(u)
                    v.remove(i)
                    v = tuple(sorted((*v, idx[j])))
                    img.setdefault(v, {}).setdefault(k, 0)
                    img[v][k] += c * e[pos[i], j]
        rows += list(img.values())
    a = np.zeros((len(rows), len(mono)))
    for r, row in enumerate(rows):
        for k, c in row.items():
            a[r, k] = c
    del out
    a = np.unique(a, axis=0)
    _, s, vt = np.linalg.svd(a, full_matrices=True)
    r = int((s > 1e-9).sum())
    return vt[r:]


def grad_hess(m, mono, co, phi):
    n = len(m.ne)
    pos = {i: a for a, i in enumerate(m.ne)}
    f, h = np.zeros(n, complex), np.zeros((n, n), complex)
    for u, c in zip(mono, co, strict=True):
        if abs(c) < 1e-14:
            continue
        p = [pos[i] for i in u]
        for a in range(len(p)):
            q = p[:a] + p[a + 1 :]
            f[p[a]] += c * np.prod(phi[q])
            for b in range(len(q)):
                h[p[a], q[b]] += c * np.prod(phi[q[:b] + q[b + 1 :]])
    return f, h


def generators(m):
    idx = list(m.ne)
    _, mat, _ = algebra(m, idx)
    car = m.q[idx] @ np.linalg.cholesky(m.gi)
    _, s, vt = np.linalg.svd(car, full_matrices=False)
    g = [np.diag(car @ v) for v in vt[: int((s > 1e-8).sum())]]
    for e in mat.values():
        g += [e, e.T] if e.any() else []
    return np.array(g)


if __name__ == "__main__":
    m = Model(sys.argv[1])
    S = json.loads(Path(sys.argv[2]).read_text())
    deg = int(sys.argv[3])
    t0 = time.time()
    mono = monomials(m, deg)
    inv = invariants(m, mono)
    print("monomials of W by degree", dict(Counter(map(len, mono))), "invariant combinations", len(inv), round(time.time() - t0), "s", flush=True)
    # independent invariants by degree
    dg = np.array([len(u) for u in mono])
    print("   invariants by degree", {int(d): int(np.linalg.matrix_rank(inv[:, dg == d], tol=1e-8)) for d in sorted(set(dg))})
    x = np.cos(1.3 * np.arange(len(inv)) + 0.4) + 1j * np.sin(2.1 * np.arange(len(inv)) + 0.9)
    co = x @ inv
    gen = generators(m)
    for seed in range(3):
        for v in (1.0, 0.3):
            phi = np.array([v * (0.3 + 0.7 * abs(np.cos(1.7 * a * (seed + 1) + seed))) * np.exp(2j * np.pi * ((a * a * 0.6180339887 * (seed + 1)) % 1)) if i in set(S) else 0 for a, i in enumerate(m.ne)])
            f, h = grad_hess(m, mono, co, phi)
            tan = np.array([g @ phi for g in gen])
            sv = np.linalg.svd(h, compute_uv=False)
            r = int((sv > 1e-9 * sv[0]).sum())
            st = np.linalg.svd(tan, compute_uv=False)
            b = int((st > 1e-9 * st[0]).sum())
            print("seed", seed, "vev", v, "max |F| %.0e" % np.abs(f).max(), "| broken complex gauge directions", b, "of", len(gen), "| Hessian on them %.0e" % np.abs(h @ tan.T).max(), "| rank of the Hessian", r, "of", len(m.ne),
                  "| massless neutral fields left after the Goldstones", len(m.ne) - r - b, "| smallest non-zero %.1e" % sv[r - 1], round(time.time() - t0), "s", flush=True)

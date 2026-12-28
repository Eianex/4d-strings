# ruff: noqa: E501
r"""M25: vacua with ONE light Higgs pair and a separated top, asked with the matrices of the report  (task m25-paper)

Frame: psi (plane, in the top coupling) = e_k; the light H_u is the point doublet h along phi; the two point vevs of the top, v1 and v2, are parallel to u (F = 0 of the field delta).
Core vevs have fixed directions; every other neutral kind sits in single copies.  F = 0: every monomial of every derivative of W3 + W4 that survives the contraction with the core has a factor off.  D = 0: linear program.  No coefficient is drawn, no cancellation used except parallel directions.
"""
import itertools

import numpy as np
from asym_planes2_strings import tensor
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix


def key(v):
    return tuple(np.round(v, 4) + 0.)


class Neutral:
    """All cubic and quartic terms of the neutral fields."""

    def __init__(self, s):
        self.s, self.X = s, s.st["N"]
        q = self.q = np.array([x[1] for x in self.X])
        look = {key(v): i for i, v in enumerate(q)}
        assert len(look) == len(q)
        n = range(len(q))
        self.W = [(i, j, k) for i, j in itertools.combinations_with_replacement(n, 2) if (k := look.get(key(-q[i] - q[j]), -1)) >= j]
        self.W += [(i, j, k, m) for i, j, k in itertools.combinations_with_replacement(n, 3) if (m := look.get(key(-q[i] - q[j] - q[k]), -1)) >= k]
        self.F = [tensor([self.X[i][2] for i in t]) for t in self.W]
        _, sv, vt = np.linalg.svd(np.vstack([q, s.A]), full_matrices=False)
        self.B = vt[sv > 1e-6]

    def derivatives(self, fixed):
        """Yields (X, copy, term, {other (kind, copy) set: value}) after contraction with the fixed vevs."""
        for t, F in zip(self.W, self.F, strict=True):
            for x in sorted(set(t)):
                p = t.index(x)
                G = np.moveaxis(F, p, 0)
                rest = [y for i, y in enumerate(t) if i != p]
                for c in range(3):
                    out, H = {}, G[c]
                    for idx in np.argwhere(np.abs(H) > .5):
                        v, o = H[tuple(idx)], []
                        for y, a in zip(rest, idx, strict=True):
                            if y in fixed:
                                v = v * fixed[y][a]
                            else:
                                o.append((y, int(a)))
                        out[frozenset(o)] = out.get(frozenset(o), 0) + v
                    yield x, c, t, {o: v for o, v in out.items() if abs(v) > 1e-9}

    def solve(self, live, fixed, few=True, seconds=20, tie=()):
        """fixed: {kind: direction}, zero direction = off.  Returns (status, {kind: (size squared, copies)}) with few or many states on.
        tie: list of (kinds that must be on)."""
        mono = set()
        for x, c, t, d in self.derivatives(fixed):
            for o in d:
                if not o:
                    return ("F", x, c, t), None
                mono.add(o)
        mono = [m for m in mono if not any(o < m for o in mono)]
        on = [k for k in fixed if np.abs(fixed[k]).max() > 0]
        assert all(k in live for k in on), [k for k in on if k not in live]
        free = [(k, a) for k in live if k not in fixed for a in range(3)]
        pos = {f: i for i, f in enumerate(free)}
        n, m = len(free), len(on)
        Q, A = self.q @ self.B.T, self.s.A @ self.B.T
        sc = 1 / np.abs(A).max()
        R, C, V, lo, hi, row = [], [], [], [], [], 0

        def add(cols, vals, a, b):
            nonlocal row
            R.extend([row] * len(cols))
            C.extend(cols)
            V.extend(vals)
            lo.append(a)
            hi.append(b)
            row += 1
        for j in range(Q.shape[1]):
            add([n + i for i in range(n)] + [2 * n + i for i in range(m)], [Q[k, j] for k, _ in free] + [Q[k, j] for k in on], -A[j] * sc, -A[j] * sc)
        for i in range(n):
            add([n + i, i], [1, -5], -np.inf, 0)
            add([n + i, i], [1, -1e-3], 0, np.inf)
        for f in mono:
            if all(g in pos for g in f):
                add([pos[g] for g in f], [1] * len(f), 0, len(f) - 1)
        for ks in tie:
            add([pos[g] for g in ks], [1] * len(ks), 1, np.inf)
        M = coo_matrix((V, (R, C)), shape=(row, 2 * n + m)).tocsr()
        w = np.r_[np.ones(n) * (1 if few else -1), np.zeros(n + m)]
        r = milp(w, constraints=LinearConstraint(M, lo, hi), integrality=np.r_[np.ones(n), np.zeros(n + m)], bounds=Bounds(np.r_[np.zeros(2 * n), np.full(m, 1e-3)], np.r_[np.ones(n), np.full(n + m, 5)]), options={"time_limit": seconds})
        if r.x is None:
            return r.status, None
        return r.status, {**{k: (float(r.x[2 * n + i]), "core") for i, k in enumerate(on)}, **{free[i]: float(r.x[n + i]) for i in range(n) if r.x[i] > .5}}


def single_copies(seconds=20):
    """Every choice with ONE plane copy of psi, phi along copy 0, the two top vevs parallel and all other vevs in single copies: how many give one light pair with a point H_u, and how many of those have F = D = 0."""
    from collections import Counter

    from asym_planes2_tensors import EPS, C
    from m25_paper_model import load, split
    s, ch = load(0)
    N, e, u, res = Neutral(s), np.eye(3), np.array([0, 1., 1.3]), Counter()
    sets = {tuple(split(s, c)[0]) for c in ch if len(split(s, c)[1]) == 2}
    bits = list(itertools.product((0, 1), repeat=3))
    size = 1 + .3 * np.arange(3)
    for live in sorted(sets):
        psi, v2, de = (10, 33, 46) if 10 in live else (3, 35, 43)
        for k, ph, dd, al, b, g in itertools.product(range(3), (1, 0), (0, 1), (0, 1), bits, bits):
            if not al and any(b):
                continue
            h, a, be, ga = ph * e[0], al * e[-k % 3], np.array(b) * size, np.array(g) * size
            M = np.block([[np.einsum("ahc,c", EPS, h), np.einsum("pxay,x,y->ap", C, a, be)], [np.einsum("ibhy,i,y->bh", C, e[k], ga), np.einsum("pbxy,x,y->bp", C, dd * u, ga)]])
            if np.linalg.matrix_rank(M, tol=1e-9) < 5 or np.abs(M[:, 0]).max() > 1e-9:
                res["not one light pair with a point H_u"] += 1
                continue
            fixed = {psi: e[k], 26: u, v2: .7 * u, de: dd * .6 * u, 53: h, 45: ga} | ({44: a, 54: be} if al else {})
            res[f"one light pair, solver status {N.solve(live, fixed, seconds=seconds)[0]} (2 = no vacuum)"] += 1
    return len(sets), dict(res)


if __name__ == "__main__":
    print(single_copies())

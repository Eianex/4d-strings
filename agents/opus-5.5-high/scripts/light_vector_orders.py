# ruff: noqa: E501
"""Order by order mass matrices of the SU(2)_R multiplets for a set of step 1 (task light-vector).

Terms pair x v^k, k <= kmax, with every rule of a2cubed_rank_fields.py (sectors, H-momentum, right momentum, reversed momentum).
Hidden invariants: exact tensors up to four vevs, only the charges above. Coefficients random, modulus 1/3 to 3.
"""

import itertools

import a2cubed_rank_fields as rf
import a2cubed_rank_tests as rt
import numpy as np


class Orders:
    def __init__(self, M, S, kmax=6):
        self.M, self.S, self.kmax = M, list(S), kmax
        self.st, self.f = M.st, M.f
        self.st.set_vevs(self.S)
        self.rng = np.random.default_rng(4)
        n, half = len(self.S), (kmax + 1) // 2
        self.idx = [np.zeros((1, 0), np.int16)]
        self.idx += [np.array(list(itertools.combinations_with_replacement(range(n), k)), np.int16) for k in range(1, half + 1)]
        vq = np.array([self.f.mult[i]["high"][c] for i, c in self.S], np.int64)
        with np.errstate(over="ignore"):
            h = vq @ self.st.h
            self.h = [h[x].sum(1) if x.shape[1] else np.zeros(1, np.int64) for x in self.idx]
        self.o = [np.argsort(x, kind="stable") for x in self.h]
        self.vq = vq

    def monomials(self, base, goal, k):
        a, b = k // 2, k - k // 2
        with np.errstate(over="ignore"):
            want = np.int64(np.asarray(goal, np.int64) @ self.st.h) - self.h[a]
        o, hb = self.o[b], self.h[b]
        sb = hb[o]
        lo = np.searchsorted(sb, want)
        m = np.searchsorted(sb, want, "right") - lo
        if not m.any():
            return np.zeros((0, k), int)
        i = np.repeat(np.arange(len(want)), m)
        j = o[np.arange(len(i)) - np.repeat(np.cumsum(m) - m, m) + np.repeat(lo, m)]
        x = np.unique(np.sort(np.hstack([self.idx[a][i], self.idx[b][j]]), 1), axis=0).astype(int)
        x = x[(self.vq[x].sum(1) == np.asarray(goal)).all(1)] if k else x
        return x[self.st.srp(base, x)] if len(x) else x

    def terms(self, comps, k, low=()):
        """Monomials of k vevs that complete the components `comps`; those numbered in `low` enter with their lowest weight."""
        f = self.f
        q = [f.mult[i]["low" if n in low else "high"][c] for n, (i, c) in enumerate(comps)]
        out = []
        for m in self.monomials([i for i, _ in comps], -sum(q), k):
            ids = (*(i for i, _ in comps), *(self.S[n][0] for n in m))
            if not f.rule_n(ids, [*q, *(self.vq[n] for n in m)]):
                continue
            z = 1.0
            if k <= 4:
                o = sorted(range(len(ids)), key=lambda n: ids[n])
                cc = (*(c for _, c in comps), *(self.S[n][1] for n in m))
                z = self.st.ten(tuple(ids[n] for n in o), tuple(cc[n] for n in o))
            if z:
                out.append((tuple(int(n) for n in m), z))
        return out

    def block(self, a, b, sym=False):
        """{k: [(row, column, monomial, coefficient)]}."""
        out = {k: [] for k in range(self.kmax + 1)}
        for (r, x), (s, y) in itertools.product(enumerate(a), enumerate(b)):
            if sym and x[0] > y[0]:
                continue
            for k in out:
                for m, z in self.terms((x, y), k, (1,)):
                    z = z if k <= 4 else np.exp(2j * np.pi * self.rng.random()) * 3 ** self.rng.uniform(-1, 1)
                    out[k].append((r, s, m, z))
                    if sym and x[0] != y[0]:
                        i = next(i for i, u in enumerate(a) if u[0] == y[0] and self.same(u, x, y, b))
                        j = next(j for j, u in enumerate(b) if u[0] == x[0] and self.same(x, u, y, b))
                        out[k].append((i, j, m, z))
        return out

    def same(self, *_):
        return True

    def matrices(self, terms, shape, v):
        out = []
        for k in sorted(terms):
            m = np.zeros(shape, complex)
            for r, s, mon, z in terms[k]:
                m[r, s] += z * np.prod([v[n] for n in mon])
            out.append(m)
        return out


def steps(mats):
    """[k] of each pair: where the cumulative rank grows."""
    out, tot, old = [], 0, 0
    for k, m in enumerate(mats):
        tot = tot + m
        r = rt.rank(tot)
        out += [k] * (r - old)
        old = r
    return out


__all__ = ["Orders", "steps", "rf"]

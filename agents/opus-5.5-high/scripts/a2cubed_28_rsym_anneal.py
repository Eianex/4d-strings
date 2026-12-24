# ruff: noqa: E501
"""Vacuum sets of content 28 with W = 0 and mu = 0 at every order by one-sided R symmetries, by annealing.

A = set of even neutral components. Penalties: two members of a hidden doublet; no D-flat point with all of A on; charge
rank below 11; no certificate (g, c >= 0) for W = 0 on A; H_u of the top without a certificate for some H_d copy; F
equations of degree up to KW that generic coefficients cannot solve with every vev on (generic rank of the ratios).
Gain: matched pairs with at most KM vevs. A set without penalties is a proof of existence for generic coefficients up to
degree KW, and at all orders for W and mu. The best value found is not an upper bound.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE KW KM SECONDS SEED [START] [WEIGHTS JSON]
"""

import json
import sys
import time

import a2cubed_28_rsym as rs
import a2cubed_anneal as an
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

GAIN = {"D d": 1.0, "E e": 1.0, "six": 0.5, "W3": 0.25, "H H": 1.0, "h l": 1.0}


class Score(an.Score):
    def __init__(self, kw, km, seed=0):
        super().__init__(kw, km, seed)
        e, r = self.e, rs.Rules()
        m = e.m
        b = np.linalg.svd(r.q[m.s], full_matrices=False)
        self.u = np.c_[r.q @ b[2][:11].T, r.h]
        self.x, self.k = self.u[e.ids], np.r_[np.zeros(11), rs.K]
        g = m.sets()
        top = [g["Hu+"][i] for i in e.hu][self.top]
        self.want = [self.k] + [self.k - self.u[top] - self.u[g["L-"][j]] for j in e.hd]
        self.cert = [None] * len(self.want)

        self.wf, self.dsf, self.supf = (x.astype(np.float32) for x in (self.ws, self.ds, self.sup))
        self.types, self.pair = list(self.e.tab), {}
        for t, (shape, ent) in self.e.tab.items():
            keep = [(i, j) for i, j in ent if not (t == "H H" and i == self.top)]
            self.pair[t] = shape, {ij: k for k, ij in enumerate(keep)}
        key = {}
        self.entry = np.array([key.setdefault(x, len(key)) for x in self.ent])
        self.names = list(key)

    def cheap(self, a):
        """As in a2cubed_anneal, with matrix products and scipy matching."""
        off = (~a).astype(np.float32)
        pen = {"clash": sum(bool(a[i] and a[j]) for i, j in self.clash), "W": int((self.wf @ off == 0).sum())}
        k = (self.dsf @ off == 0) & ~a[self.df]
        pen["F"], self.neq = 0, 0
        if k.any():
            d, r = self.d[k], self.dr[k]
            names, first, num = np.unique(self.df[k], return_index=True, return_inverse=True)
            m, z = np.zeros((len(names), self.n)), np.zeros(len(names))
            np.add.at(m, num, r[:, None] * d)
            np.add.at(z, num, r)
            m -= z[:, None] * d[first]
            self.neq = len(names)
            pen["F"] = len(names) - int(np.linalg.matrix_rank(m, 1e-7))
        on = [self.names[i] for i in np.unique(self.entry[self.supf @ off == 0])]
        rk = {}
        for t in self.types:
            shape, keep = self.pair[t]
            ij = [(i, j) for u, i, j in on if u == t and (i, j) in keep]
            rk[t] = 0
            if ij:
                g = csr_matrix((np.ones(len(ij)), np.array(ij).T), shape)
                rk[t] = int((maximum_bipartite_matching(g, perm_type="column") >= 0).sum())
        pen["Hu"] = sum(t == "H H" and i == self.top for t, i, _ in on)
        return pen, rk

    def certificates(self, a):
        """Number of the wanted zeros (W, then H_u H_d for each copy) without a certificate."""
        on, bad = np.nonzero(a)[0], []
        for i, w in enumerate(self.want):
            c = self.cert[i]
            if c is not None and (self.x[on] @ c < 1e-9).all():
                continue
            r = linprog(-w, A_ub=self.x[on], b_ub=np.zeros(len(on)), bounds=[(-1, 1)] * 11 + [(0, 1)] * 7, method="highs")
            if r.fun < -1e-6:
                self.cert[i] = r.x
            else:
                bad.append(i)
        return bad


def run(kw=7, km=6, seconds=300, seed=0, start=None, gain=None, hot=1.0):
    t0, s = time.time(), Score(int(kw), int(km), int(seed))
    rng, gain = s.rng, GAIN | json.loads(gain or "{}")
    a = np.zeros(s.n, bool)
    a[json.loads(start) if start and start != "[]" else rng.permutation(s.n)[:24]] = True
    price = {"clash": 3.0, "W": 0.7, "F": 1.0, "Hu": 0.0}
    print("even", s.n, "terms of W", len(s.w), "supports", len(s.sup), round(time.time() - t0), "s", flush=True)

    def total(x, need=-np.inf):
        pen, rk = s.cheap(x)
        v = sum(gain[t] * r for t, r in rk.items()) - sum(price[k] * min(p, 12) for k, p in pen.items())
        if v < need:
            return v, None
        miss, bad = s.flat(x)
        v -= 1.5 * miss + 3 * bad
        if v < need:
            return v, None
        c = s.certificates(x)
        return v - 1.0 * (0 in c) - 0.7 * sum(i > 0 for i in c), (pen, rk, miss, bad, s.neq, c)

    v, info = total(a)
    print("start", v, info, flush=True)
    best, count, end, found = -99, 0, time.time() + float(seconds), {}
    while time.time() < end:
        temp = float(hot) * (0.2 + 0.7 * (0.5 + 0.5 * np.cos(2 * np.pi * (time.time() - t0) / 60)))
        b = a.copy()
        b[rng.integers(s.n)] ^= True
        if rng.random() < 0.6:
            b[rng.integers(s.n)] ^= True
        need = v + temp * np.log(rng.random() + 1e-300)
        w, i = total(b, need)
        count += 1
        if i is None or w < need:
            continue
        a, v, info = b, w, i
        pen, rk, miss, bad, neq, c = i
        if not any(p for k, p in pen.items() if k != "Hu") and not miss and not bad and not c:
            on = tuple(np.nonzero(a)[0].tolist())
            g = sum(gain[t] * r for t, r in rk.items())
            if g > best:
                best = g
                print("valid: heavy", sum(rk.values()), rk, "|A|", len(on), "F equations", neq, "moduli", len(on) - 11, "A", list(on),
                      count, round(time.time() - t0), "s", flush=True)
            found[on] = g
    print("evaluations", count, "valid sets", len(found), "best", best, "last", v, info, np.nonzero(a)[0].tolist(), flush=True)
    return sorted(found.items(), key=lambda x: -x[1])[:20]


if __name__ == "__main__":
    run(*sys.argv[1:])

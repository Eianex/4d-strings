# ruff: noqa: E501
"""Vacuum sets of content 28 with W = 0 and mu = 0 at every order by one-sided R symmetries, by annealing.

A = set of even neutral components. Penalties: two members of a hidden doublet; no D-flat point with all of A on; charge
rank below 11; fields that break the best (g, c >= 0) for W = 0 on A, or the best common one for the zero mass of the
H_u of the top with all H_d copies; F equations of degree up to KW that generic coefficients cannot solve with every vev on (generic rank of the ratios).
Gain: matched pairs with at most KM vevs. A set without penalties is a proof of existence for generic coefficients up to
degree KW, and at all orders for W and mu. The best value found is not an upper bound.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE KW KM SECONDS SEED [START] [WEIGHTS JSON] [HEAT] [PRICES of a field that breaks the
     R of W, of mu]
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

GAIN = {"D d": 1.0, "E e": 1.0, "six": 0.0, "W3": 0.0, "H H": 1.0, "h l": 1.0, "up": 0.7, "down": 0.7, "lepton": 0.7}
KY = 4                                                        # vevs of the Yukawa terms


def matching(ij, n, m):
    if not ij:
        return 0
    g = csr_matrix((np.ones(len(ij)), np.array(ij).T), (n, m))
    return int((maximum_bipartite_matching(g, perm_type="column") >= 0).sum())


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
        self.cert = [None, None]

        self.yukawas(g)
        self.wf, self.dsf, self.supf = (x.astype(np.float32) for x in (self.ws, self.ds, self.sup))
        self.types, self.pair = list(self.e.tab), {}
        for t, (shape, ent) in self.e.tab.items():
            keep = [(i, j) for i, j in ent if not (t == "H H" and i == self.top)]
            self.pair[t] = shape, {ij: k for k, ij in enumerate(keep)}
        key = {}
        self.entry = np.array([key.setdefault(x, len(key)) for x in self.ent])
        self.names = list(key)

    def yukawas(self, g):
        """Supports of Q u H_u(top), Q d H_d, L e H_d (any H_d copy) up to KY vevs."""
        e, sup = self.e, []
        hd = [g["L-"][j] for j in e.hd]
        self.lep = [x for j, x in enumerate(g["L+"]) if j not in e.hd]
        for t, r, c, hs in (("up", g["Q"], g["u"], [121]), ("down", g["Q"], g["d"], hd), ("lepton", self.lep, g["e"], hd)):
            for i, x in enumerate(r):
                for j, y in enumerate(c):
                    for h in hs:
                        for k in range(KY + 1):
                            for m in e.mo.find((x, y, h), k).tolist():
                                if e.mo.present((x, y, h), m):
                                    z = np.zeros(self.n, bool)
                                    z[m] = True
                                    sup.append(z)
                                    self.ent.append((t, i, j))
        self.sup = np.vstack([self.sup, sup])

    def cheap(self, a):
        """As in a2cubed_anneal, with matrix products and scipy matching."""
        off = (~a).astype(np.float32)
        pen = {"clash": sum(bool(a[i] and a[j]) for i, j in self.clash), "W": int((self.wf @ off == 0).sum())}
        k = (self.dsf @ off == 0) & ~a[self.df]
        pen["F"], self.neq = 0, 0
        if k.any():
            low = np.full(self.n, 99)
            deg = self.d.sum(1)
            np.minimum.at(low, self.df[k], deg[k])
            k &= deg <= low[self.df] + 1                            # vevs of one size can balance only these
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
            rk[t] = matching(ij, *shape)
        up, eq = {t: [(i, j) for u, i, j in on if u == t] for t in ("up", "down", "lepton", "D d", "E e", "h l")}, matching
        rk["up"] = eq(up["up"], 3, 3)
        # with H_d on: 3 light d and 3 light charged leptons get a mass if these matrices have full rank
        rk["down"] = eq(up["D d"] + [(10 + i, j) for i, j in up["down"]], 13, 13) - rk["D d"]
        rk["lepton"] = eq([(7 + i, j) for i, j in up["E e"]] + up["lepton"] + [(j, 10 + i) for i, j in up["h l"]], 14, 14
                          ) - rk["E e"] - rk["h l"]
        pen["Hu"] = sum(t == "H H" and i == self.top for t, i, _ in on)
        return pen, rk

    def certificates(self, a):
        """Fields of A that break the best one-sided R for W = 0, and the best common one for all H_u H_d copies."""
        on, out = np.nonzero(a)[0], []
        n = len(on)
        for i, w in enumerate((self.want[:1], self.want[1:])):
            c = self.cert[i]
            if not self.cost[i] or c is not None and (self.x[on] @ c < 1e-9).all():
                out.append(0)
                continue
            r = linprog(np.r_[np.zeros(18), np.ones(n)], A_ub=np.block([[self.x[on], -np.eye(n)], [-np.array(w), np.zeros((len(w), n))]]),
                        b_ub=np.r_[np.zeros(n), np.full(len(w), -0.02)], bounds=[(-1, 1)] * 11 + [(0, 1)] * 7 + [(0, None)] * n, method="highs")
            c = r.x[:18]
            out.append(int((self.x[on] @ c > 1e-9).sum()))
            if not out[-1]:
                self.cert[i] = c
        return out


def run(kw=7, km=6, seconds=300, seed=0, start=None, gain=None, hot=1.0, cert="1,1"):
    t0, s = time.time(), Score(int(kw), int(km), int(seed))
    rng, gain = s.rng, GAIN | json.loads(gain or "{}")
    cost = s.cost = np.array([float(x) for x in cert.split(",")])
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
        return v - cost @ c, (pen, rk, miss, bad, s.neq, c)

    v, info = total(a)
    print("start", v, info, flush=True)
    best, count, end, found = -99, 0, time.time() + float(seconds), {}
    while time.time() < end:
        temp = float(hot) * (0.06 + 0.6 * (0.5 + 0.5 * np.cos(2 * np.pi * (time.time() - t0) / 60)))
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
        if not any(p for k, p in pen.items() if k != "Hu") and not miss and not bad and not cost @ c:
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

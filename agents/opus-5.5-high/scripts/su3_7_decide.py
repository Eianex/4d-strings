# ruff: noqa: E501
"""Which mass terms can exist on a support where F = 0 to every degree by the rules (SU(3)^7, task su3-7-vacuum, questions P2).

For a pair (x, y) of charged components: integer program in the powers n_i of the 64 neutral scalars and in the binaries s_i (field i in S), n_i <= TOP s_i, with
the exact rules for x y prod z_i^n_i; every time the S found is not flat, the monomial that spoils it is added as a cut with all its images under
the permutations of the indices of Y2, X1 (1, 2) and X2.  Infeasible = no flat S at all allows the pair with powers up to TOP (group of S not even asked).
A mass term made only of U and g^3 fields counts only at degree 3 (N = 2 of the g^3 orbifold, W3 exact).  No coefficient enters.
Run: python FILE SECTORS [TOP] [SECONDS PER PAIR]
"""

import itertools
import json
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import su3_7_exact as ex
import su3_7_pairs as sp
import su3_7_supports as ss
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csr_matrix, hstack

DATA = Path(__file__).parent.parent / "data"


def weights3(q):
    """Weight (three integers modulo a common shift) of two Dynkin labels."""
    return np.array([q[0] + q[1], q[1], 0])


def permute(q7, a, b, c):
    out = []
    for k, p in enumerate((a, b, c)):
        v = weights3(q7[2 * k : 2 * k + 2])[list(p)]
        out += [v[0] - v[1], v[1] - v[2]]
    return (*[int(x) for x in out], int(q7[6]))


GROUP = [(a, b, c) for a in itertools.permutations(range(3)) for b in ((0, 1, 2), (0, 2, 1)) for c in itertools.permutations(range(3))]


class Decide:
    def __init__(self, top=12):
        self.w = ss.Weights()
        self.rows = np.round(self.w.m.T).astype(int)
        self.top = top
        by = defaultdict(list)
        for i in range(64):
            by[self.w.tag[i], tuple(int(x) for x in self.w.q[i])].append(i)
        self.maps = []
        for g in GROUP:
            m, used = np.zeros(64, int), defaultdict(int)
            for i in range(64):
                k = self.w.tag[i], permute(self.w.q[i], *g)
                m[i] = by[k][used[k]]
                used[k] += 1
            self.maps.append(m)
        self.cuts = set()

    def add(self, c):
        for m in self.maps:
            d = np.zeros(64, int)
            d[m] = np.minimum(c, 2)
            self.cuts.add(tuple(d.tolist()))

    def flat(self, on):
        """None if flat (at powers up to 60), otherwise the monomial that spoils it."""
        return self.w.term(on)

    def solve(self, pairs, need=1, seconds=60, force=()):
        """pairs: list of alternatives [rows of charged fields]; find M_1..M_need for the chosen list `pairs` (all of them) on one flat S."""
        t0, n, k = time.time(), 64, len(pairs)
        s = ex.slack()
        blocks = []
        rhs = []
        nv = 64 + k * (n + ex.NS)
        for a, e in enumerate(pairs):
            m = np.zeros((19, nv))
            m[:, 64 + a * (n + ex.NS) : 64 + (a + 1) * (n + ex.NS)] = np.hstack([self.rows.T, s])
            blocks.append(m)
            rhs.append(np.array(ex.TARGET) - np.sum(e, axis=0))
        eq = LinearConstraint(csr_matrix(np.vstack(blocks)), np.concatenate(rhs), np.concatenate(rhs))
        # g or g^2 fields: at least one in every term beyond degree 3
        g12 = np.array([t[0] in "DEF" for t in self.w.tag])
        gg, glo = np.zeros((k, nv)), []
        for a, e in enumerate(pairs):
            gg[a, 64 + a * (n + ex.NS) : 64 + a * (n + ex.NS) + n] = g12
            glo.append(0.0 if any(x[13] in (1, 2) for x in e) else 1.0)
        some = LinearConstraint(csr_matrix(gg), np.array(glo), np.inf)
        lk = np.zeros((k * n, nv))
        for a in range(k):
            for i in range(n):
                lk[a * n + i, 64 + a * (n + ex.NS) + i], lk[a * n + i, i] = 1, -self.top
        link = LinearConstraint(csr_matrix(lk), -np.inf, 0)
        cost = np.r_[1e-3 * np.ones(64), *[np.r_[np.ones(n), np.zeros(ex.NS)] for _ in range(k)]]
        lo = np.r_[np.zeros(64), *[np.r_[np.zeros(n), -200 * np.ones(7), np.zeros(5)] for _ in range(k)]]
        hi = np.r_[np.ones(64), *[np.r_[self.top * np.ones(n), 200 * np.ones(ex.NS)] for _ in range(k)]]
        for i in force:
            lo[i] = 1
        rounds = 0
        while True:
            left = seconds - (time.time() - t0)
            if left < 1:
                return "open", rounds, None
            cons = [eq, link, some]
            if self.cuts:
                c = np.array(list(self.cuts))
                # sum c_i (1 - s_i) >= 2
                cons.append(LinearConstraint(hstack([csr_matrix(c), csr_matrix((len(c), nv - 64))]), -np.inf, c.sum(1) - 2))
            r = milp(cost, constraints=cons, integrality=np.ones(nv), bounds=Bounds(lo, hi), options={"time_limit": left})
            if r.x is None:
                return ("never" if r.status == 2 else "open"), rounds, None
            on = np.flatnonzero(np.round(r.x[:64]))
            bad = self.flat(on)
            if bad is None:
                ms = [np.round(r.x[64 + a * (n + ex.NS) : 64 + a * (n + ex.NS) + n]).astype(int) for a in range(k)]
                return "yes", rounds, (on.tolist(), [self.w.show(m) for m in ms])
            self.add(bad)
            rounds += 1


def main(sectors, top=12, seconds=60):
    d = Decide(top)
    p = sp.Pairs()
    out = {}
    for s in sectors:
        ta, tb = p.types(sp.KEYS[s]), p.types(sp.anti(sp.KEYS[s]))
        seen, res = {}, {}
        for (na, qa), (nb, qb) in itertools.product(ta, tb):
            key = min((na, permute(qa, *g), nb, permute(qb, *g)) for g in GROUP)
            if s in "8W":
                key = min(key, min((nb, permute(qb, *g), na, permute(qa, *g)) for g in GROUP))
            if key in seen:
                continue
            seen[key] = 1
            r = d.solve([[sp.row(na, qa), sp.row(nb, qb)]], seconds=seconds)
            res[f"{na}{qa} {nb}{qb}"] = r
            print(s, na, qa, nb, qb, "->", r[0], "rounds", r[1], r[2] or "", "cuts", len(d.cuts), flush=True)
        out[s] = res
    return out


if __name__ == "__main__":
    o = main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 12, float(sys.argv[3]) if len(sys.argv) > 3 else 60)
    Path("/tmp/su3-7-vacuum/decide_" + sys.argv[1] + ".json").write_text(json.dumps(o))

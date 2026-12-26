# ruff: noqa: E501
"""A condition that every set of vevs must meet, light Higgs mixtures included (mu-nogo, third part).

If mu = 0 at every order, no complete matching H_u x L exists. Let (h, j) be what a largest matching leaves over: the entry (h, j) is forbidden. If a covector
Y = (y, n), n >= 0, does it (Y >= 0 on every vev, W included in every sum), then with this one Y
  - the other H_u are matched to other L, and every other type of extra pair to itself, with sums <= 0;
  - up, down and lepton matrices, enlarged with the heavy pairs, have complete matchings with sums <= 0, where a Yukawa entry may use ANY H_u (`pure`: h alone) and ANY L;
  - the vevs with Y >= 0 solve D = 0 (Cartan part, Fayet-Iliopoulos term).
`found` is only necessary. `impossible` for all (h, j) = no set of vevs at all has mu forbidden by covectors with every pair massive and ranks 3, 3, 3; gaps in the
semigroup of the vevs are not covered. Floating point: |Y| <= 1 on scaled charges, margin for (h, j).
Entries that no product of all the neutral fields can give are taken out first (whole numbers). Uses zero_scan.Content.
Run: python FILE CACHE.jsonl OUT.jsonl KEY SECONDS [pure|mixed] [drop,drop]      drop: up, down, lepton or a type of pair that is not asked for
"""

import itertools
import json
import re
import sys
import time

import numpy as np
import zero_scan as zs
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix


class Programme:
    def __init__(self, c, mixed, drop=()):
        self.c, self.mixed, self.drop = c, mixed, set(drop)
        self.x = np.c_[c.x[:, :-3], c.x[:, -3:]]
        self.scale = np.abs(self.x).max(0)
        self.scale[self.scale == 0] = 1

    def total(self, ids):
        """Charge of the fields, W included, on scaled axes: allowed by Y if Y.total <= 0."""
        return -self.c.target(ids) / self.scale

    def tables(self, h, j):
        """{matrix: (cells, wanted)}; a cell is (row, column, {distinct sums that allow it})."""
        c, out = self.c, {}
        hs = c.st(zs.HU) if self.mixed else [h]
        base = c.matrices(h, j)
        for tag, (rows, cols, term, want) in base.items():
            if tag in self.drop:
                continue
            cells = []
            for a, b in itertools.product(rows, cols):
                t = term(a, b)
                if t is None:
                    continue
                ways = [t]
                if len(t) == 3:
                    ways = [(t[0], t[1], k) for k in (hs if tag == "up" else c.st(zs.L))]
                ways = [w for w in ways if c.possible(w)]
                if ways:
                    cells.append((a, b, ways))
            out[tag] = cells, want, rows == cols
        return out

    def solve(self, h, j, seconds, margin=0.01, flat=True, every=False, price=None):
        """every: Y forbids h with every L (then the set it leaves really protects h). price: random costs of Y, for different answers."""
        c = self.c
        k = self.x.shape[1]
        sums, rows, lo, hi = {}, [], [], []

        def b(ids):
            v = self.total(ids)
            return sums.setdefault(tuple(np.round(v, 9)), len(sums))

        tabs = self.tables(h, j)
        cells = []
        for tag, (cs, want, sym) in tabs.items():
            for a, d, ways in cs:
                cells.append((tag, a, d, sorted({b(w) for w in ways})))
        if any(want > len({a for a, _, _ in cs}) for cs, want, _ in tabs.values()):
            return "impossible: a row no vev can fill", None
        on = c.vev if flat else []
        ns, nc, nv = len(sums), len(cells), len(on)
        n0, n1, n2, n3 = k, k + ns, k + ns + nc, k + ns + nc + nv  # Y | sums | cells | vev on | size
        size = n3 + nv + bool(nv)

        def row(d, a, z):
            rows.append(d)
            lo.append(a)
            hi.append(z)

        for v, i in sums.items():
            big = float(np.abs(v).sum())
            row({**{q: v[q] for q in range(k) if v[q]}, n0 + i: big}, -np.inf, big)
        by = {}
        for i, (tag, a, d, ks) in enumerate(cells):
            row({n1 + i: 1.0, **{n0 + s: -1.0 for s in ks}}, -np.inf, 0)
            by.setdefault((tag, "r", a), []).append(n1 + i)
            by.setdefault((tag, "c", d), []).append(n1 + i)
            by.setdefault((tag, "all"), []).append(n1 + i)
        for key, ks in by.items():
            if key[1] == "all":
                row(dict.fromkeys(ks, 1.0), tabs[key[0]][1], np.inf)
            else:
                row(dict.fromkeys(ks, 1.0), -np.inf, 1)
        for l in c.st(zs.L) if every else [j]:  # noqa: E741
            v = self.total((h, l))
            row({q: v[q] for q in range(k) if v[q]}, margin, np.inf)
        if nv:
            for i, f in enumerate(on):
                v = self.x[f] / self.scale
                big = float(np.abs(v).sum())
                row({**{q: v[q] for q in range(k) if v[q]}, n2 + i: -big}, -big, np.inf)
                row({n3 + i: 1.0, n2 + i: -1.0}, -np.inf, 0)
            for q in range(k - 3):
                s = self.scale[q]
                row({**{n3 + i: self.x[f, q] / s for i, f in enumerate(on) if self.x[f, q]}, size - 1: c.t[q] / s}, 0, 0)
        r = [(i, q, x) for i, d in enumerate(rows) for q, x in d.items()]
        a = coo_matrix(([x for *_, x in r], ([i for i, *_ in r], [q for _, q, _ in r])), shape=(len(rows), size)).tocsr()
        lb, ub = np.zeros(size), np.ones(size)
        lb[: k - 3] = -1
        if nv:
            lb[-1] = 1e-3
        integ = np.zeros(size)
        integ[n0:n1] = 1
        integ[n2:n3] = 1
        cost = np.zeros(size)
        if price is not None:
            cost[:k] = price
        z = milp(cost, integrality=integ, constraints=LinearConstraint(a, lo, hi), bounds=Bounds(lb, ub), options={"time_limit": float(seconds), "mip_rel_gap": 0.0 if price is None else 0.5})
        if z.x is None:
            return {2: "impossible", 1: "time"}.get(z.status, z.message), None
        return "found", (z.x[:k] / self.scale).tolist()


def split(text):
    """Names of matrices, the types of pairs written (a, b, c, d)."""
    return re.findall(r"\([^)]*\)|\w+", text)


def main(cache, out, key, seconds, mode="mixed", drop=""):
    c = next(zs.cache(cache, {key}))
    p = Programme(c, mode == "mixed", split(drop))
    hs = c.st(zs.HU) if mode == "mixed" else sorted(c.top)
    print(key, mode, "H_u", len(c.st(zs.HU)), "cubic", [c.name[x] for x in c.top], "L", len(c.st(zs.L)), "neutral", len(c.vev), {t: (len(a), len(b), w) for t, (a, b, _, w) in c.matrices(hs[0], c.st(zs.L)[0]).items()}, flush=True)
    for h, j in itertools.product(hs, c.st(zs.L)):
        t0 = time.time()
        s, y = p.solve(h, j, float(seconds))
        r = {"key": key, "mode": mode, "drop": drop, "H_u": c.name[h], "L": c.name[j], "answer": s, "seconds": round(time.time() - t0, 1), "Y": y}
        with open(out, "a", encoding="utf8") as f:
            f.write(json.dumps(r) + "\n")
        print(r["H_u"], r["L"], s, r["seconds"], flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])

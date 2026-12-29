# ruff: noqa: E501
# isort: skip_file
"""Second program for the selection rules of A2^3 strings (task top-recheck): engine lr_check_engine.py, which shares no code with a2cubed_rules.py.

Rule for a term with n fields, derived here from the momentum lattice alone:
  every state is kept with its whole momentum (22 left, 6 right, 4 of the right fermions); the exchange N gives a second image.
  A picture changing operator in plane i is the exponential (0 left; alpha in plane i; +e_i), alpha a root of A2; of the six roots only those that make
  it a physical vector of the orbifold lattice are kept (tested by integrality, nothing is assumed about which).
  A term exists if sectors multiply to one and some choice of images and of n - 3 such roots adds the momenta up to (0; 0; the charge of W).
  If a field sits in an exchange sector only the part fixed by N is conserved.
Cubic terms with a colour, weak and hypercharge label Q u H_u, or all cubics; the list is compared state by state with a2cubed_rules.py.
Run: python FILE OUT.json KEY,KEY,...
"""

import itertools
import json
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import wide_check_all_engine  # noqa: F401  must come before wide_check
import wide_check as wc
import a2cubed_rules as ru
import allorders_labels as lab
import top_recheck_cubic as tc

D = wc.D
A = np.array([[D, 0], [0, D], [-D, -D]])


def definition(key):
    if key.isdigit():
        d = json.loads((wc.DATA / "a2cubed_definitions.json").read_text(encoding="utf8"))
        m = d["models"][int(key)]
        return d["cases"][str(m["case"])], m
    m = lab.model(key)
    return json.loads((wc.DATA / "a2cubed_wide.json").read_text(encoding="utf8"))["cases"][m["case"]], m


wc.definition = definition


class Rules:
    def __init__(self, key, want):
        """want: Counter {left charge in the units of lr_check_engine: number of chiral states}: picks order, torsion and conjugation."""
        best = None
        for o, t in itertools.product((0, 1), range(3)):
            c = wc.Content(key, o, t)
            have = Counter(x["q"] for x in c.st)
            for s in (1, -1):
                w = Counter({tuple(s * v for v in q): n for q, n in want.items()})
                miss = sum(((have - w) + (w - have)).values())
                if best is None or miss < best[0]:
                    best = miss, (o, t), s, c
                if miss == 0:
                    break
            if best[0] == 0:
                break
        self.miss, self.at, self.sign, self.c = best
        e = self.c.e
        self.N = e.N[:28, :28]
        self.st = self.c.st
        # physical exponentials of the picture change
        self.roots = []
        for i in range(3):
            good = []
            for a in (*A, *-A):
                w = np.zeros(32, int)
                w[22 + 2 * i : 24 + 2 * i] = a
                w[29 + i] = D
                if e.member((w - e.v)[None], e.L)[0]:
                    v = np.zeros(28, int)
                    v[22 + 2 * i : 24 + 2 * i] = a
                    good.append(v)
            self.roots.append(good)
        self.reach = {}
        self.q = np.array([x["q"] for x in self.st])
        self.r = np.array([x["r"] for x in self.st])
        self.g = np.array([x["g"] for x in self.st])
        self.even = np.array([[*x["q"], *x["pr"]] for x in self.st])
        self.odd = [None if x["odd"] is None else np.array(x["odd"], int) for x in self.st]

    def steps(self, m, full):
        """All sums of m_i roots of plane i (or their part fixed by N, doubled)."""
        k = (*m, full)
        if k not in self.reach:
            s = {(0,) * 28}
            for i, n in enumerate(m):
                for _ in range(n):
                    s = {tuple((np.array(x) + (y if full else y + y @ self.N)).tolist()) for x in s for y in self.roots[i]}
            self.reach[k] = s
        return self.reach[k]

    def term(self, ids, old=False):
        ids = list(ids)
        g = self.g[ids].sum(0)
        if g[0] % 2 or g[1] % 3 or g[2] % 3 or self.q[ids].sum(0).any():
            return False
        m = (len(ids) - 2) * D // 2 - self.r[ids].sum(0)[1:]
        if (m % D).any() or m.min() < 0 or m.sum() != (len(ids) - 3) * D:
            return False
        if old:
            return True
        m = tuple((m // D).tolist())
        ev = self.even[ids].sum(0)
        if any(self.g[i][0] for i in ids):
            return tuple((-2 * ev).tolist()) in self.steps(m, False)
        have = {tuple((-ev).tolist())}
        for i in ids:
            if self.odd[i] is not None and self.odd[i].any():
                have = {tuple((np.array(x) + s * self.odd[i]).tolist()) for x in have for s in (1, -1)}
        return bool(have & self.steps(m, True))

    def cubics(self):
        by, n, old, out = defaultdict(list), len(self.st), 0, []
        for i, q in enumerate(self.q.tolist()):
            by[tuple(q)].append(i)
        for i, j in itertools.combinations_with_replacement(range(n), 2):
            for k in by.get(tuple((-self.q[i] - self.q[j]).tolist()), ()):
                if k >= j and self.term((i, j, k), True):
                    old += 1
                    if self.term((i, j, k)):
                        out.append((i, j, k))
        return old, out


def signature(q, r, s):
    return tuple(s * int(v) for v in q), tuple(int(v) for v in r)


def study(key):
    t0 = time.time()
    f, _ = tc.load(key)
    fl = ru.Fields(model=f.mod, frame=f.fr)
    want = Counter(tuple(2 * v for v in x.charge) for x in fl.f)
    c = Rules(key, want)
    # H of a2cubed_rules in sixths, r of the engine over D: H = 1/2 - r
    mine = [signature(x.charge, x.r, 2 * c.sign) for x in fl.f]
    his = [signature(q, 6 * (D // 2 - r[1:]) // D, 1) for q, r in zip(c.q, c.r, strict=True)]
    first = Counter(tuple(sorted(mine[i] for i in t)) for t in ru.cubic(fl))
    old, cub = c.cubics()
    second = Counter(tuple(sorted(his[i] for i in t)) for t in cub)
    s = c.c.sign
    pick = {n: [i for i, x in enumerate(c.c.lab.tolist()) if x == [s * v for v in w]] for n, w in tc.LAB.items()}
    top = [(i, j, k) for i in pick["Q"] for j in pick["u"] for k in pick["H"] if c.term((i, j, k))]
    r = {"states that differ": c.miss, "order, torsion, sign here": [*c.at, c.sign], "same H-momenta": Counter(mine) == Counter(his), "physical roots of the picture change per plane": [len(x) for x in c.roots],
         "cubics by charges, sectors, H": old, "cubics": len(cub), "cubics in one list only": sum(((first - second) + (second - first)).values()),
         "Q u H_u before, now": [sum(c.term((i, j, k), True) for i in pick["Q"] for j in pick["u"] for k in pick["H"]), len(top)], "seconds": round(time.time() - t0)}
    return json.loads(json.dumps(r, default=lambda x: x.item()))


if __name__ == "__main__":
    p = Path(sys.argv[1])
    res = json.loads(p.read_text()) if p.exists() else {}
    for k in sys.argv[2].split(","):
        if k not in res:
            res[k] = study(k)
            print(k, json.dumps(res[k]), flush=True)
            p.write_text(json.dumps(res) + "\n")

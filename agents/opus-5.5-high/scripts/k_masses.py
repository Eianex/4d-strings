# ruff: noqa: E501, E741
"""Which pairs that are massless in W to every degree can get a mass from the Kaehler potential K (task k-masses).  Selection rules only: no coefficient enters.

Every field has a class c in the finite group G = (charges) / (charges of the vevs and picture changes).  A term of W needs total class w (the class of W), a term of K needs total class 0,
conjugate fields counting with minus their class.  For a pair XY with class s = [X] + [Y]:
   s = w      mass from W;                       s = 0      K contains X Y f(vevs, conjugate vevs): mass of order m_susy (Giudice-Masiero);
   s = 2 w    neither: at tree level m_susy^2 / M at most, unless couplings among the light fields give it (`Vacuum.loops`);
   other s    a symmetry that supersymmetry breaking respects forbids the mass.
Sets: T1, X, A, P29 to P53 of T1 and T3 (t2_vacuum.Model tables), M1, M2, M4, M10 (label files of generic_count_labels.py, in the directory LABELS).
Run: python FILE LABELS OUT.json [NAME ...]
"""

import json
import sys
import time
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linear_sum_assignment, milp
from t2_vacuum import hnf, member

DATA = Path(__file__).resolve().parents[1] / "data"
KIND = {(0, 0, 0, 0): "N", (0, 0, 0, 3): "f", (0, 0, 0, -3): "f-", (0, 0, 1, 0): "D", (1, 0, 0, 1): "t", (0, 1, 0, -1): "tb", (1, 0, 1, 1): "Q", (0, 1, 1, -1): "Qb", (0, 1, 0, -4): "u", (1, 0, 0, 4): "ub",
        (0, 1, 0, 2): "d", (1, 0, 0, -2): "db", (0, 0, 1, -3): "L", (0, 0, 1, 3): "H", (0, 0, 0, 6): "e", (0, 0, 0, -6): "eb", (1, 1, 0, 0): "8", (0, 0, 2, 0): "W"}  # colour, colour, weak, 6 Y  # fmt: skip
PAIR = {"f": "f-", "D": "D", "t": "tb", "Q": "Qb", "u": "ub", "d": "db", "e": "eb", "L": "H", "8": "8", "W": "W"}
CUBIC = [("Q", "u", "H"), ("Q", "d", "L"), ("L", "L", "e"), ("u", "d", "d"), ("Qb", "ub", "L"), ("Qb", "db", "H"), ("H", "H", "eb"), ("ub", "db", "db"), ("f", "D", "L"), ("f-", "D", "H"), ("D", "D", "W"), ("L", "H", "W"), ("f", "f", "eb"), ("f-", "f-", "e"),
         ("t", "u", "f"), ("t", "d", "f-"), ("tb", "ub", "f-"), ("tb", "db", "f"), ("tb", "D", "Q"), ("t", "D", "Qb"), ("t", "t", "db"), ("tb", "tb", "d"), ("t", "t", "t"), ("tb", "tb", "tb"), ("t", "tb", "8"), ("Q", "Q", "db"), ("Q", "Qb", "W"), ("Q", "Q", "t"), ("Qb", "Qb", "d"), ("Qb", "Qb", "tb"),
         ("t", "db", "d"), ("ub", "t", "db"), ("Q", "Qb", "8"), ("u", "ub", "8"), ("d", "db", "8"), ("u", "db", "e"), ("ub", "d", "eb"), ("8", "8", "8")]  # fmt: skip


def sm_ok(kinds):
    """Hypercharge zero, colour triality zero, integer weak spin."""
    inv = {v: k for k, v in KIND.items()}
    x = [inv[k] for k in kinds]
    return sum(a[3] for a in x) == 0 and sum(a[0] - a[1] for a in x) % 3 == 0 and sum(a[2] for a in x) % 2 == 0


ANTI = {("L", "L", "e"), ("H", "H", "eb"), ("u", "d", "d"), ("ub", "db", "db"), ("D", "D", "N"), ("t", "t", "db"), ("tb", "tb", "d"), ("t", "t", "t"), ("tb", "tb", "tb")}
CUBIC = [c for c in CUBIC if sm_ok(c)] + [(a, b, "N") for a, b in PAIR.items()]


def echelon(rows):
    """Echelon basis of the lattice: [(pivot column, row)]."""
    h = hnf(rows)
    assert all(abs(x) < 1 << 40 for p in h for x in p)
    return [(next(j for j, x in enumerate(p) if x), np.array(p, dtype=np.int64)) for p in h]


def reduce(b, v):
    v = np.array(v, dtype=np.int64).reshape(-1, len(b[0][1]) if b else np.shape(v)[-1]).copy()
    for c, p in b:
        v -= (v[:, c] // p[c])[:, None] * p
    return v


class Vacuum:
    """x: {kind: integer vectors, colour and weak weights projected out}, gold: broken roots by kind, S: vectors of the vevs, R: relations (picture changes or moduli), w: vector of W."""

    def __init__(self, x, gold, S, R, w):
        self.x, self.gold, self.S, self.R, self.w = x, gold, np.array(S, np.int64), np.array(R, np.int64), np.array(w, np.int64)
        self.b = echelon([*self.S.tolist(), *self.R.tolist()])
        self.ids = {}
        self.zero, self.cw = self.cl(0 * self.w), self.cl(self.w)
        self.cw2 = self.cl(2 * self.w)
        self.order = next((n for n in range(1, 200) if self.cl(n * self.w) == self.zero), None)
        self.light = self.lightest()

    def cl(self, v):
        return tuple(reduce(self.b, v)[0].tolist())

    def add(self, *c):
        return self.cl(sum(np.array(a, np.int64) for a in c))

    def partner(self, c):
        return self.cl(self.w - np.array(c, np.int64))

    def lightest(self):
        """{kind: Counter(class)} of the fields that W leaves massless to every degree, eaten ones out."""
        n = {k: Counter(self.cl(v) for v in self.x.get(k, [])) for k in KIND.values()}
        for k, g in self.gold.items():
            for r in g:
                c = self.cl(r)
                n[k][c] = max(0, n[k][c] - 1)
        out = {}
        for k, m in n.items():
            other = {**PAIR, **{b: a for a, b in PAIR.items()}, "N": "N"}[k]
            o = {}
            for c, z in m.items():
                p = self.partner(c)
                o[c] = (z % 2 if k == "D" else 0) if other == k and p == c else max(0, z - n[other].get(p, 0))
            out[k] = +Counter(o)
        return out

    def name(self, s):
        return {self.cw: "W", self.zero: "K", self.cw2: "2W"}.get(s, "other")

    def match(self, k, want, light=None):
        """Largest number of pairs of kind k among the light fields whose class sum is in WANT."""
        light = light or self.light
        a, b = [c for c, n in light[k].items() for _ in range(n)], [c for c, n in light[PAIR[k]].items() for _ in range(n)]
        if not a or not b:
            return 0
        if PAIR[k] == k:  # one kind; doublets D pair by an antisymmetric matrix (counted in pairs), octets and triplets by a symmetric one (counted one by one)
            cnt, tot, seen = light[k], 0, set()
            for c, n in cnt.items():
                if c in seen:
                    continue
                for s in want:
                    p = self.cl(np.array(s) - np.array(c))
                    if p == c:
                        tot += n // 2 if k == "D" else n
                        break
                    if p in cnt and p not in seen:
                        tot += min(n, cnt[p]) * (1 if k == "D" else 2)
                        seen |= {c, p}
                        break
            return tot
        m = np.array([[self.add(x, y) in want for y in b] for x in a], int)
        r, c = linear_sum_assignment(-m)
        return int(m[r, c].sum())

    def pairs(self):
        out = {}
        for k, o in PAIR.items():
            nx, ny = sum(self.light[k].values()), sum(self.light[o].values())
            n = nx // 2 if k == "D" else min(nx, ny)
            if not n:
                continue
            ka, two = self.match(k, {self.zero}), self.match(k, {self.zero, self.cw2})
            out[k] = {"massless in W": n, "mass from K": ka, "class 2W": two - ka, "other class": n - two}
        return out

    def tau(self, kinds):
        """Class of the determinants of the mass matrices of the kinds (all fields, eaten ones out), as a multiple of w; None if it is no multiple."""
        t = 0 * self.w
        for k in kinds:
            v = [np.array(z, np.int64) for z in self.x.get(k, [])]
            g = [np.array(z, np.int64) for z in self.gold.get(k, [])]
            if PAIR[k] != k:
                v += [np.array(z, np.int64) for z in self.x.get(PAIR[k], [])]
                g += [np.array(z, np.int64) for z in self.gold.get(PAIR[k], [])]
            t = t + sum(v, 0 * self.w) - sum(g, 0 * self.w) - (len(v) - len(g)) // 2 * self.w
        c = self.cl(t)
        return next((n for n in range(self.order) if self.cl(n * self.w) == c), None)

    # -- lowest number of vevs of a term of K -------------------------------------------------------------------------------------------------------
    def balls(self):
        if "balls" in self.ids:
            return self.ids["balls"]
        b = echelon(self.R.tolist())
        key = np.random.default_rng(3).integers(-(2**62), 2**62, len(self.w), dtype=np.int64)
        step = np.vstack([self.S, -self.S])
        lev, seen = [np.zeros((1, len(self.w)), np.int64)], {0}
        for _ in range(3):
            if len(lev[-1]) * len(step) > 1500000:
                break
            new = []
            for p in range(0, len(step), 20):
                y = reduce(b, (lev[-1][:, None] + step[None, p : p + 20]).reshape(-1, len(self.w)))
                with np.errstate(over="ignore"):
                    h = y @ key
                _, i = np.unique(h, return_index=True)
                i = [j for j in i if int(h[j]) not in seen]
                seen |= {int(h[j]) for j in i}
                new.append(y[i])
            lev.append(np.vstack(new))
        with np.errstate(over="ignore"):
            hs = [np.sort(x @ key) for x in lev]
        self.ids["balls"] = b, key, lev, hs
        return self.ids["balls"]

    def degree(self, v, limit=20):
        """Fewest vevs and conjugate vevs whose classes cancel v exactly (picture changes free): (number, proved)."""
        b, key, lev, hs = self.balls()
        k = tuple(reduce(b, v)[0].tolist())
        if k in self.ids:
            return self.ids[k]
        t, r = np.array(k, np.int64), None
        for n in range(2 * len(lev) - 1):
            i = min(n, len(lev) - 1)
            j = n - i
            y = reduce(b, -t - lev[j])
            with np.errstate(over="ignore"):
                if np.isin(y @ key, hs[i]).any():
                    r = (n, True)
                    break
        if r is None:
            m, q = len(self.S), len(self.R)
            a = np.c_[self.S.T, -self.S.T, self.R.T].astype(float)
            s = milp(np.r_[np.ones(2 * m), np.zeros(q)], constraints=LinearConstraint(a, -t.astype(float), -t.astype(float)), integrality=np.ones(2 * m + q), bounds=Bounds(np.r_[np.zeros(2 * m), np.full(q, -400)], np.r_[np.full(2 * m, 40), np.full(q, 400)]), options={"time_limit": limit})
            r = (None, False)
            if s.x is not None:
                z = np.round(s.x).astype(np.int64)
                if (a.astype(np.int64) @ z == -t).all():
                    r = (int(z[: 2 * m].sum()), s.status == 0)
                else:
                    r = (2 * len(lev) - 1, False)  # at least this
        self.ids[k] = r
        return r

    def orders(self, k):
        """Lowest numbers of vevs in the K masses of the light pairs of kind k: over the fields of the light classes, smallest entry, and the degree at which the known rank is reached (lower bounds)."""
        o, ka = PAIR[k], self.match(k, {self.zero})
        a = [v for v in self.x[k] if self.cl(v) in self.light[k]]
        b = [v for v in self.x[o] if self.cl(v) in self.light[o]]
        d = np.full((len(a), len(b)), 99)
        for i, v in enumerate(a):
            for j, u in enumerate(b):
                if (o != k or i < j or (i == j and k != "D")) and self.add(v, u) == self.zero:
                    n, _ = self.degree(np.array(v) + np.array(u))
                    d[i, j] = 98 if n is None else n
                    if o == k:
                        d[j, i] = d[i, j]
        out = []
        for n in sorted(set(d.ravel().tolist()) - {99}):
            m = (d <= n).astype(int)
            r, c = linear_sum_assignment(-m)
            out.append([n, min(ka, int(m[r, c].sum()) // (2 if k == "D" else 1))])
        first = {}
        for n, r in out:
            for z in range(len(first), r):
                first[z] = n
        return [int(first[z]) for z in range(len(first))]

    # -- couplings of the light fields ------------------------------------------------------------------------------------------------------------------
    def loops(self):
        """Can the light fields alone give a mass to the pairs that K does not reach?  One phase for each class of each kind; kept phases = those of the cubic terms of W and of the
        masses from K (and, second number, of the Higgs vevs).  A bilinear X Y can appear, from soft terms and loops of light fields (or from Yukawas and Higgs vevs), only if it is an
        integer combination of those terms.  `a light neutral field on`: a neutral field massless in W, outside the set, that takes a vev or an F term of order m_susy.  Terms antisymmetric in two copies of one field are dropped."""
        l = self.light
        at = {(k, c): i for i, (k, c) in enumerate((k, c) for k, m in l.items() for c in m)}
        one = np.eye(len(at), dtype=int)
        rows, n = [], Counter()
        for t in CUBIC:
            a, b, c = (list(l.get(k, {})) for k in t)
            for x in a:
                for y in b:
                    z = self.partner(self.add(x, y))
                    if z not in c:
                        continue
                    f = [(t[0], x), (t[1], y), (t[2], z)]
                    if t in ANTI and any(f.count(g) > l[g[0]][g[1]] for g in f):
                        continue
                    rows.append(sum(one[at[g]] for g in f))
                    n[" ".join(t)] += 1
        cubic = len(rows)
        rows += [one[at[k, x]] + one[at[o, y]] for k, o in PAIR.items() for x in l[k] for y in l[o] if self.add(x, y) == self.zero and not (k == "D" and x == y and l[k][x] < 2)]
        hu, hd = self.higgs()
        two = [rows, rows + [one[at["H", c]] for c in hu] + [one[at["L", c]] for c in hd]]
        base, out = [hnf([[int(z) for z in v] for v in r]) for r in two], {}
        for k, o in PAIR.items():
            bad = {(x, y): self.name(self.add(x, y)) for x in l[k] for y in l[o] if self.name(self.add(x, y)) in ("2W", "other")}
            want = sum(l[k].values()) // (2 if k == "D" else 1)
            if not bad or not want or self.match(k, {self.zero}) == min(want, sum(l[o].values())):
                continue
            res = [{self.add(x, y) for (x, y) in bad if member(b, (one[at[k, x]] + one[at[o, y]]).tolist())} for b in base]
            good = [{(x, y) for (x, y) in bad if member(b, (one[at[k, x]] + one[at[o, y]]).tolist())} for b in base]
            loop = sorted(self.vertices(rows, cubic, one[at[k, x]] + one[at[o, y]]) // 2 for x, y in good[0])
            gate = {(x, y) for (x, y) in bad if self.partner(self.add(x, y)) in l["N"] or self.add(x, y) in l["N"]}
            out[k] = {"pairs with K or a light neutral field on": self.best(k, gate), "pairs with K, loops or a light neutral field on": self.best(k, gate | good[0]), "fewest loops of each class pair": loop, "classes reached by loops": sorted({self.name(z) for z in res[0]}), "with Higgs vevs": sorted({self.name(z) for z in res[1]}), "pairs with K": self.match(k, {self.zero}), "pairs with K or loops": self.best(k, good[0]), "pairs with K, loops or Higgs vevs": self.best(k, good[1])}
        return out, dict(n)

    @staticmethod
    def vertices(rows, cubic, want):
        """Fewest cubic vertices whose fields leave exactly the bilinear WANT, mass insertions from K free; two vertices for each loop."""
        a, n = np.array(rows, float).T, len(rows)
        s = milp(np.tile(np.r_[np.ones(cubic), np.zeros(n - cubic)], 2), constraints=LinearConstraint(np.c_[a, -a], want, want), integrality=np.ones(2 * n), bounds=Bounds(0, 20), options={"time_limit": 60})
        return int(round(s.fun))

    def best(self, k, good):
        """Largest matching of the light pairs of kind k with K masses or the class pairs of GOOD."""
        o = PAIR[k]
        a, b = ([c for c, n in self.light[z].items() for _ in range(n)] for z in (k, o))
        m = np.array([[(self.add(x, y) == self.zero or (x, y) in good) and not (k == "D" and i == j) for j, y in enumerate(b)] for i, x in enumerate(a)], int)
        r, c = linear_sum_assignment(-m)
        return int(m[r, c].sum()) // (2 if k == "D" else 1)

    def higgs(self):
        """Classes (H_u, H_d) of the choice with most Yukawas, those with a mu term from K first."""
        y = sorted(self.yukawas(), key=lambda r: (r["mu"] != "K", -r["up"][0], -(r["down"][0] + r["lepton"][0])))
        return ({y[0]["classes"][0]}, {y[0]["classes"][1]}) if y else (set(), set())

    def electroweak(self):
        """Charged half-integer fermions f and D: (number of Dirac pairs, with a mass from K, with a mass from K or a cubic coupling to a light Higgs)."""
        l = self.light
        hu, hd = self.higgs()
        up = [("f", c) for c, n in l["f"].items() for _ in range(n)] + [("D", c) for c, n in l["D"].items() for _ in range(n)]
        dn = [("f-", c) for c, n in l["f-"].items() for _ in range(n)] + [("D", c) for c, n in l["D"].items() for _ in range(n)]
        if not up:
            return None
        res = []
        for higgs in (False, True):
            m = np.zeros((len(up), len(dn)), int)
            for i, (a, x) in enumerate(up):
                for j, (b, y) in enumerate(dn):
                    s = self.add(x, y)
                    m[i, j] = s == self.zero and ((a, b) == ("f", "f-") or (a, b) == ("D", "D") and i != j) or higgs and (((a, b) == ("f", "D") and self.partner(s) in hd) or ((a, b) == ("D", "f-") and self.partner(s) in hu))
            r, c = linear_sum_assignment(-m)
            res.append(int(m[r, c].sum()))
        return [len(up), *res]

    def yukawas(self):
        """For each choice of the light H_u and H_d classes: ranks allowed by W and by W or K (class 0, or class [H*]: size m_susy / M)."""
        l = self.light
        flat = lambda k: [c for c, n in l[k].items() for _ in range(n)]  # noqa: E731

        def rank(a, b, h, hc):
            m = [[[self.add(x, y, h) in s or (hc is not None and len(s) > 1 and self.add(x, y) == hc) for y in b] for x in a] for s in ({self.cw}, {self.cw, self.zero})]
            out = []
            for z in m:
                z = np.array(z, int).reshape(len(a), len(b))
                r, c = linear_sum_assignment(-z)
                out.append(int(z[r, c].sum()))
            return out

        res = []
        for hu in l["H"]:
            for hd in l["L"]:
                ls = flat("L")
                ls.remove(hd)
                res.append({"classes": (hu, hd), "mu": self.name(self.add(hu, hd)), "up": rank(flat("Q"), flat("u"), hu, hd), "down": rank(flat("Q"), flat("d"), hd, hu), "lepton": rank(ls, flat("e"), hd, hu)})
        return sorted(res, key=lambda r: (-r["up"][0], -(r["down"][0] + r["lepton"][0]), r["mu"] != "K"))

    def report(self, orders=True):
        p = self.pairs()
        lo, cu = self.loops()
        y = [{k: z for k, z in r.items() if k != "classes"} for r in self.yukawas()]
        out = {"order of W": self.order, "light neutral classes": dict(Counter(self.name(c) for c in self.light["N"].elements())), "pairs": p, "half-charged fermions [all, K, K or Higgs]": self.electroweak(), "pairs without mass from K": lo, "cubic terms of the light fields": cu,
               "mu of the Higgs pairs": dict(Counter(r["mu"] for r in y)), "Yukawa ranks [W, W or K], best choices": [r for i, r in enumerate(y) if r not in y[:i]][:4]}
        if orders:
            for k, r in p.items():
                if r["mass from K"]:
                    r["vevs"] = self.orders(k)
        return out


def project(v, lab, ra, rb, rw):
    """6 v minus its colour and weak weight (lab = Dynkin labels)."""
    a, b, w = (int(z) for z in lab[:3])
    return [6 * x - 2 * (2 * a + b) * p - 2 * (a + 2 * b) * q - 3 * w * s for x, p, q, s in zip(v, ra, rb, rw, strict=True)]


def table_model(m, S):
    """Vacuum from a t2_vacuum.Model table (T1, T3)."""
    ra, rb, rw = ([int(6 * Fr(x)) for x in v] + [0] * 10 for v in m.d["colour and weak"])
    x, gold = {}, {}
    for v, l in zip(m.v, m.lab, strict=True):
        if min(l[:3]) >= 0:
            x.setdefault(KIND[int(l[0]), int(l[1]), int(l[2]), int(6 * l[3])], []).append(project(v, l, ra, rb, rw))
    for v, l in zip(m.gauge, m.glab, strict=True):
        if min(l[:3]) >= 0 and (any(l[:3]) or l[3]):
            k = (int(l[0]), int(l[1]), int(l[2]), int(6 * l[3]))
            if k in KIND and any(project(v, l, ra, rb, rw)):
                gold.setdefault(KIND[k], []).append(project(v, l, ra, rb, rw))
    return Vacuum(x, gold, [[6 * z for z in m.v[i]] for i in S], [[6 * z for z in r] for r in m.R], [6 * z for z in m.W])


TYPE = {"1": "N", "Q": "Q", "Qb": "Qb", "u": "u", "ub": "ub", "d": "d", "db": "db", "e": "e", "eb": "eb", "L": "L", "H": "H", "T1,1,0,0": "8", "T0,0,2,0": "W"}


def label_model(path, names, char=0):
    """Vacuum from a label file (A2^3 models)."""
    from generic_count_lib import Model
    from generic_count_sets import Count

    m = Model(str(path), char)
    ct = Count(m)
    x = {}
    for j, t in enumerate(m.type):
        x.setdefault(TYPE.get(t, "N?"), []).append(m.x[j].tolist())
    assert "N?" not in x, set(m.type) - set(TYPE)
    at = {n: j for j, n in enumerate(m.c.name)}
    gold = {TYPE[t]: [list(r) for r in g] for t, g in ct.gold.items()}
    return Vacuum(x, gold, m.x[[at[n] for n in names]].tolist(), m.mods, m.t.tolist())


def sets(labels, names=()):
    """name -> function that builds the vacuum."""
    from t2_vacuum import Model

    d = lambda f: json.loads((DATA / f).read_text())  # noqa: E731
    out = {"T1": lambda: table_model(Model(DATA / "k_masses_t1_table.json.gz"), d("t2_vacuum_sets.json")["T1-exact-75"])}
    t3 = Model(DATA / "t3_vacuum_table.json.gz")
    p = d("t3_vacuum_points.json")
    for k in ("X", "A"):
        key = next((z for z in p if z.split()[0] == k), None)
        if key:
            out[k] = lambda q=p[key]: table_model(t3, sorted(int(i) for i in (q.get("point", q) if isinstance(q, dict) else q) if str(i).isdigit()))
    for k, v in d("t3_point_vacua.json").items():
        out[k] = lambda v=v: table_model(t3, v["S"])
    for k, v in d("t3_point_sets.json").items():
        out["count: " + k] = lambda v=v: table_model(t3, v["S"])
    g, lab = d("generic_count_sets.json"), Path(labels)
    out["M1, 31 vevs"] = lambda: label_model(lab / "551D40AD725A.pkl", g["M1"]["31 vevs"])
    for k, f in (("M1, 35 vevs", "M1_35"), ("M1, 37 vevs", "M1_37"), ("M4, 32 vevs", "M4_32")):
        out[k] = lambda f=f, k=k: label_model(lab / ("551D40AD725A.pkl" if "M1" in k else "C14C91A0588D.pkl"), d(f"m1_m4_vacuum_{f}.json")["names"])
    out["M4, 49 vevs"] = lambda: label_model(lab / "C14C91A0588D.pkl", g["M4"]["49 vevs"])
    out["M2, 25 vevs"] = lambda: label_model(lab / "0D0A9B9832EE.pkl", g["M2"]["25 vevs"])
    out["M2, 42 vevs"] = lambda: label_model(lab / "0D0A9B9832EE.pkl", d("parity_ceiling.json")["protected Higgs in 0D0A9B9832EE"]["set found, in the field names of character 41, exact zeros up to degree 8 imposed"]["fields"], 41)
    for k in g["M10"]:
        out["M10, " + k] = lambda k=k: label_model(lab / "ADE85C047396t.pkl", g["M10"][k])
    return {k: v for k, v in out.items() if not names or k in names}


if __name__ == "__main__":
    t0, path = time.time(), Path(sys.argv[2])
    res = json.loads(path.read_text()) if path.exists() else {}
    for k, f in sets(sys.argv[1], sys.argv[3:]).items():
        v = f()
        r = v.report()
        r["vevs in the set"] = len(v.S)
        if v.light["f"] or v.light["D"] or "f" in v.x:
            r["tau(f) + tau(D), tau(f) + tau(t), tau(f) + 2 tau(D)"] = [v.tau(["f", "D"]), v.tau(["f", "t"]), v.tau(["f", "D", "D"])]
        res[k] = r
        print(k, f"{time.time() - t0:.0f} s", json.dumps(r), flush=True)
        path.write_text(json.dumps(res, indent=1))

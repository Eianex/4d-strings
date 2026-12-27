# ruff: noqa: E501
"""lr-check, points 2 and 3: D = 0, group left, protection and mass orders of the published vev sets. Own code; only the sets are taken over
(light_vector_sets.json @ 700fef38: 432 P_L of every vev and the exact |v|^2).

Mass orders: W contains A B v_1 ... v_k if sectors, all gauge charges, r (H-momentum) and right momenta allow it. A field in the theta^odd
sectors has only the N-even part of its momenta; without such a field the N-odd parts must cancel too, with one sign per field.
Run: python FILE SETS.json MODEL [KMAX]
"""

import itertools
import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Fr

import lr_check_engine as le
import lr_check_fields as lf
import numpy as np
from scipy.optimize import linprog

D = le.D


def roots_of_planes(m):
    """For planes 1, 2, 3 the momentum carried by a picture change: roots x with (x, e_i) neutral under the two Z3 shifts."""
    e, out = m.e, []
    for i in range(3):
        rows = []
        for x in [(1, 0), (0, 1), (-1, -1), (-1, 0), (0, -1), (1, 1)]:
            z = np.zeros(32, np.int64)
            z[22 + 2 * i : 24 + 2 * i] = np.array(x) * D
            z[29 + i] = D
            if not int(e.ip(z, e.UA)) % D**2 and not int(e.ip(z, e.UB)) % D**2:
                rows.append(x)
        assert len(rows) == 3 and not np.array(rows).sum(0).any(), rows
        out.append(np.array(rows) * D)
    return out


class Vacuum:
    def __init__(self, m, data):
        self.m, self.data = m, data
        self.by = defaultdict(list)
        for c in m.comp:
            self.by[c["q"]].append(c)
        self.vevs = [self.find(v) for v in data["vevs"]]
        self.v2 = [Fr(v["|v|^2 (exact, units of the FI term below)"]) for v in data["vevs"]]
        self.planes = roots_of_planes(m)
        self.basis = np.array(le.hnf([np.array(c["q"]) for c in m.comp]))

    def project(self, v):
        x = 2 * np.array(v["432 P_L"])
        y = x @ (np.eye(22, dtype=int) + self.m.e.nu)
        assert not (y % 2).any()
        return tuple((y // 2).tolist())

    def find(self, v):
        """My components with this charge and this sector pair; more than one is reported."""
        q = self.project(v)
        # the published charge may belong to another colour or weak weight: compare the part perpendicular to them
        g = [c for c in self.m.comp if self.perp(c["q"]) == self.perp(q)]
        assert g, "charge not in my spectrum"
        th, ph = v["sector (theta, phi)"]
        same = [c for c in g if c["g"][0] == th % 2 and c["g"][1] == th % 3]
        assert same, ("sector", th, ph, [c["g"] for c in g])
        pick = [c for c in same if c["g"][2] == ph] or same
        return pick

    def perp(self, q):
        m = self.m
        a, b, w = (m.lab(np.array(q), x) for x in (m.a, m.b, m.w))
        p = 6 * np.array(q) - 2 * (2 * a + b) * m.a - 2 * (a + 2 * b) * m.b - 3 * w * m.w
        return tuple(p.tolist())

    # ------------------------------------------------------------------ D terms
    def dflat(self):
        m = self.m
        q = np.array([np.array(v[0]["q"]) for v in self.vevs], dtype=object)
        t = np.array([s["q"] for s in m.states], dtype=object).sum(0)
        s = sum((x * y for x, y in zip(self.v2, q, strict=True)), np.zeros(22, dtype=object)) + t
        out = {"D = 0 exact": not any(s), "sum |v|^2": str(sum(self.v2)), "all vevs have type 1, 2T_R = 0, X = 0": all((v[0]["name"], v[0]["T3R2"], v[0]["X6"]) == ("1", 0, 0) for v in self.vevs)}
        # neutral under SU(2)_R as a whole: the component must be an R singlet, not the middle of a triplet
        out["2T_R of their multiplets"] = sorted({m.mult[v[0]["m"]]["dyn"][2][0] for v in self.vevs})
        roots = {tuple(r.tolist()) for r in m.roots}
        dif = [(i, j) for i in range(len(q)) for j in range(i) if tuple((q[i] - q[j]).tolist()) in roots]
        out["pairs of vevs joined by a root"] = [(i, j, [c["g"] for c in self.vevs[i]], [c["g"] for c in self.vevs[j]], [c["m"] for c in self.vevs[i]], [c["m"] for c in self.vevs[j]]) for i, j in dif]
        left = [r for r in m.roots if all(m.dot(r, x) == 0 for x in q)]
        rk = np.linalg.matrix_rank(np.array(q, float))
        out["roots left"] = len(left)
        out["kinds of roots left"] = dict(Counter(self.kind(r) for r in left))
        out["Cartan left"] = m.rank - int(rk)
        out["dimension of the group left"] = len(left) + m.rank - int(rk)
        return out

    def kind(self, r):
        m = self.m
        for f in m.fac:
            if any(m.dot(r, s) for s in f["simple"]):
                return f["kind"]
        return "?"

    # ------------------------------------------------------------------ protection
    def protect(self, target, partners, signs):
        """Integer y with y.v >= 0 on the vevs `signs` and y.(target + partner) > 0 for every partner: no term at any order."""
        rows = np.array([[self.m.dot(np.array(v), b) for b in self.basis] for v in signs], float)
        t = np.array([[self.m.dot(np.array(target) + np.array(p), b) for b in self.basis] for p in partners], float)
        sc = np.abs(rows).max()
        r = linprog(np.zeros(len(self.basis)), A_ub=np.vstack([-rows, -t]) / sc, b_ub=[0] * len(rows) + [-1] * len(t), bounds=[(-1e4, 1e4)] * len(self.basis), method="highs")
        if r.status:
            return None
        for k in range(1, 4000):
            y = np.round(r.x * k).astype(np.int64)
            a = [sum(int(y[i]) * self.m.dot(np.array(v), b) for i, b in enumerate(self.basis)) for v in signs]
            c = [sum(int(y[i]) * self.m.dot(np.array(target) + np.array(p), b) for i, b in enumerate(self.basis)) for p in partners]
            if min(a) >= 0 and min(c) > 0:
                return y.tolist()
        return "numerical only"

    # ------------------------------------------------------------------ mass orders
    def prepare(self, extra=()):
        """Distinct vev components (all fields with the vev's charge and sector)."""
        self.vv = [v[0] for v in self.vevs] + list(extra)

    def orders(self, a, b, kmax, extra_of=None):
        """Least k with an allowed term a b v^k (vevs self.vv, weights 1). None if there is none up to kmax."""
        for k in range(1, kmax + 1):
            if self.terms(a, b, k):
                return k
        return None

    def tables(self, kmax):
        """All multisets of k vevs keyed by total charge."""
        self.kmax = kmax
        n = len(self.vv)
        q = np.array([c["p"] for c in self.vv], dtype=np.int64)
        rng = np.random.default_rng(2)
        self.h = rng.integers(1, 2**40, 22)
        hv = q @ self.h
        self.tab = {}
        for k in range(1, kmax + 1):
            if k <= 3:
                idx = np.array(list(itertools.combinations_with_replacement(range(n), k)), dtype=np.int8)
                s = hv[idx].sum(1)
                o = np.argsort(s, kind="stable")
                self.tab[k] = (s[o], idx[o])

    def multisets(self, target, k):
        """Multisets of k vevs with total perpendicular charge `target` (hash, then exact)."""
        t = int(np.array(target, dtype=np.int64) @ self.h)
        if k <= 3:
            s, idx = self.tab[k]
            lo, hi = np.searchsorted(s, t, "left"), np.searchsorted(s, t, "right")
            return {tuple(int(x) for x in i) for i in idx[lo:hi]}
        s1, i1 = self.tab[k - 3]
        s2, i2 = self.tab[3]
        lo, hi = np.searchsorted(s2, t - s1, "left"), np.searchsorted(s2, t - s1, "right")
        out = set()
        for i in np.flatnonzero(hi > lo):
            for j in range(lo[i], hi[i]):
                out.add(tuple(sorted([*map(int, i1[i]), *map(int, i2[j])])))
        return out

    def terms(self, a, b, k):
        """True if some multiset of k vevs passes every rule with a, b."""
        tg = -(np.array(a["p"], dtype=np.int64) + np.array(b["p"], dtype=np.int64))
        return [ms for ms in self.multisets(tg, k) if self.allowed([a, b, *(self.vv[i] for i in ms)])]

    def allowed(self, f):
        m = self.m
        g = np.array([c["g"] for c in f]).sum(0)
        if g[0] % 2 or g[1] % 3 or g[2] % 3:
            return False
        rb = np.array([c["r"] for c in f], dtype=np.int64).sum(0) - len(f) * D // 2  # bosonic r = fermionic r + (1, -1, -1, -1)/2
        mi = -rb[1:] - D
        if (mi % D).any() or mi.min() < 0:
            return False
        mi = (mi // D).tolist()
        assert sum(mi) == len(f) - 3
        tw = any(c["g"][0] for c in f)
        pr = np.array([c["pr"] for c in f], dtype=np.int64).sum(0)
        del m
        goals = []
        for i in range(3):
            x = -pr[2 * i : 2 * i + 2]
            opts = {tuple((np.array(t) @ self.planes[i]).tolist()) for t in split(mi[i])}
            if i < 2:
                if not any(o[0] + o[1] == x[0] + x[1] for o in opts):
                    return False
                goals.append({(o[0] - o[1]) // 2 for o in opts if o[0] + o[1] == x[0] + x[1]} | {-(o[0] - o[1]) // 2 for o in opts if o[0] + o[1] == x[0] + x[1]})
            elif tuple(x.tolist()) not in opts:
                return False
        if tw:
            return True
        pos = {(0,) * 28}
        for n, c in enumerate(f):  # field 1 enters with the opposite colour and weak weight, so that the full charge adds up to zero
            new = set()
            assert c["oddlow"]
            for o in set(c["oddlow" if n == 1 else "odd"]):
                v = np.array(o)
                for p in pos:
                    new.add(tuple((np.array(p) + v).tolist()))
                    new.add(tuple((np.array(p) - v).tolist()))
            pos = new
        return any(not any(p[:22]) and p[22] in goals[0] and p[24] in goals[1] for p in pos)


def split(k):
    return [(a, b, k - a - b) for a in range(k + 1) for b in range(k + 1 - a)]


def rank_orders(order):
    """order: matrix with the least k or None. Effective orders by bottleneck-free assignment: for r = 1.. the least sum of k over
    r-matchings; the masses are the differences (tropical singular values)."""
    from scipy.optimize import linear_sum_assignment

    big = 10**6
    c = np.array([[big if x is None else x for x in r] for r in order], float)
    n, out, last = min(c.shape), [], 0.0
    nr, nc = c.shape
    for r in range(1, n + 1):
        # pad so that exactly r real entries are used
        s = np.zeros((nr + nc - r, nr + nc - r))
        s[:nr, :nc] = c
        s[nr:, nc:] = big * 10
        i, j = linear_sum_assignment(s)
        tot = s[i, j].sum()
        if tot >= big:
            break
        out.append(int(round(tot - last)))
        last = tot
    return out


def main(path, name, kmax=5):
    m = lf.Model(name)
    data = json.load(open(path, encoding="utf8"))[name]
    for n, s in enumerate(data["sets"]):
        v = Vacuum(m, s)
        print("== set", n, name, "vevs", len(v.vevs), "with several fields of the same charge and sector:", [i for i, x in enumerate(v.vevs) if len({c["m"] for c in x}) > 1])
        print(json.dumps(v.dflat(), default=str, indent=1), flush=True)
        nn = [v.find(s[k])[0] for k in ("H_u", "N' (its neutral partner)", "chi' (e-type component)", "N (other small vev, neutral member of its doublet)")]
        for k, x in zip(("Hu", "N'", "chi'", "N"), nn, strict=True):
            print(k, x["name"], "2T3R", x["T3R2"], "6X", x["X6"], "2T_R", m.mult[x["m"]]["dyn"][2][0], "g", x["g"], "m", x["m"], "r", x["rB"], "hid", x["hid"])
        hu, npr, _, nv = nn
        big = [x[0]["q"] for x in v.vevs]
        comp = lambda t: [c for c in m.comp if c["name"] == t]  # noqa: E731
        low = lambda c: tuple((np.array(c["q"]) - m.w).tolist())  # weak doublets: the other weight  # noqa: E731
        ys = [low(c) for c in comp("L")]
        print("H_u: vevs only", v.protect(hu["q"], ys, big), "| with N, N'", v.protect(hu["q"], ys, [*big, nv["q"], npr["q"]]))
        ne = [c for c in m.comp if c["name"] == "1" and c["X6"] == 3 and c["T3R2"] == -1]
        nb = [c for c in m.comp if c["name"] == "1" and c["X6"] == -3 and c["T3R2"] == 1]
        print("neutral members of the doublets: X = +1/2:", len(ne), "X = -1/2:", len(nb))
        print("chi' (X = -1/2) with every X = +1/2 doublet:", v.protect(npr["q"], [c["q"] for c in ne], big), "| with N, N'", v.protect(npr["q"], [c["q"] for c in ne], [*big, nv["q"], npr["q"]]))
        for label, extra in (("large vevs", ()), ("large and N, N'", (nv, npr))):
            v.prepare(extra)
            v.tables(min(3, kmax))
            for a, b in (("u", "ub"), ("d", "db"), ("L", "Lb"), ("e", "eb")):
                ca, cb = comp(a), comp(b)
                mat = [[v.orders(x, y, kmax) for y in cb] for x in ca]
                eff = rank_orders(mat) if cb and ca else []
                print(label, a, len(ca), "x", len(cb), "effective orders", eff, "massless", len(ca) - len(eff), len(cb) - len(eff), flush=True)
                if a in ("L", "d", "u") and not extra and "-v" in sys.argv:
                    for x, r in zip(ca, mat, strict=True):
                        print("   ", x["id"], x["m"], r)



if __name__ == "__main__":
    ar = [a for a in sys.argv[1:] if a != "-v"]
    main(ar[0], ar[1], *(int(a) for a in ar[2:]))

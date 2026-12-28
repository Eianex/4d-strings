# ruff: noqa: E501
r"""Leading balance of M15 with all its 51 vevs: which sizes of the vevs can close every F equation, D = 0 and the window at small vevs (task m15-window).

A zero under control needs, in each of the 28 equations, at least two terms of the largest size, none of them a multiple of the other (a multiple is the same term dressed with a neutral product, and 1 + small = 0 has no solution).
Unknowns: logarithms l of the 51 vevs.  Whole numbers: which terms are the largest ones.  No coefficient is drawn: size of a term = product of vevs x (GST LAM)^(degree - 3), equal within a factor SLACK.
D = 0 for all charges with the anomalous term (|v|^2 piecewise linear in l).  Dressings (neutral products) below R.  Forces with the sizes of the matched masses; floors for the effective masses of the dangerous fields.
Terms above the listed degree enter by columns: for every equation (and mass) the largest product that the charges allow at the current point (m13_point.largest, all degrees to 40) is added until nothing new is found.
A necessary condition, not a solution: m15_window.py solves the equations from here.
"""

import json
import sys
import time

import m15_window as mw
import numpy as np
import scipy.sparse as sp
from scipy.optimize import Bounds, LinearConstraint, milp

G = float(np.log(mw.GST * mw.mv.LAM))
GRID = np.array([-40, np.log(0.02), np.log(0.05), np.log(0.09), np.log(0.13), np.log(0.18), np.log(0.24), np.log(0.31), np.log(0.4)])


def minimal(e):
    """Rows of E that are not multiples of another row."""
    keep = []
    for x in e[np.argsort(e.sum(1), kind="stable")]:
        if not any((k <= x).all() for k in keep):
            keep.append(x)
    return np.array(keep).reshape(-1, e.shape[1])


class Tropical:
    def __init__(self, labels, deg_f, deg_m):
        self.p = mw.zero51(labels, deg_f, 1)
        self.m = mw.Masses(self.p, deg_m, 1)
        self.n, self.labels = self.p.t.n, labels
        self.nm = [self.p.t.c.name[j] for j in self.p.t.on]
        self.F = {self.p.t.c.name[j]: [tuple(x) for x in minimal(self.p.e[self.p.r == i]).astype(int)] for i, j in enumerate(self.p.rows)}
        self.E = {}
        for b, (r, c, e, _, _, sh) in self.m.terms.items():
            for i in range(sh[0]):
                for j in range(sh[1]):
                    s = (r == i) & (c == j)
                    self.E[b, i, j] = [tuple(x) for x in minimal(e[s]).astype(int)] if s.any() else []
        self.own = {}

    def program(self, r_dress, slack, floors, ms, roof, seconds, forces=True, fixed=None, need=None, gap=0.05):
        n, rows, var = self.n, [], self.n
        big = 80.0
        name = {}

        def new(k, lo, hi, integ=0):
            nonlocal var
            name[k] = var
            lows.append(lo)
            ups.append(hi)
            ints.append(integ)
            var += 1
            return var - 1
        lows, ups, ints = [GRID[0]] * n, [np.log(roof)] * n, [0] * n
        term = lambda e, k0: ([(i, float(e[i])) for i in np.flatnonzero(e)], (int(sum(e)) + 1 - k0) * G)  # noqa: E731
        # largest term M of every equation, at least two terms reach it
        for f, ms_ in self.F.items():
            top, zs = new(("M", f), -400, 5), []
            for a, e in enumerate(ms_):
                t, c = term(e, 3)
                rows.append(([*t, (top, -1)], -np.inf, -c))
                z = new(("z", f, a), 0, 1, 1)
                rows.append(([(top, 1), *((i, -v) for i, v in t), (z, big)], -np.inf, c + slack + big))
                zs.append((z, 1))
            rows.append((zs, 2, np.inf))
        # D = 0
        g = GRID[np.r_[True, GRID[1:] < np.log(roof) - 1e-9]]
        g = np.r_[g, np.log(roof)]
        pv = np.exp(2 * g)
        lam = {}
        for i in range(n):
            lam[i] = [new(("lam", i, b), 0, 1) for b in range(len(g))]
            sg = [new(("s", i, b), 0, 1, 1) for b in range(len(g) - 1)]
            rows += [([(v, 1) for v in lam[i]], 1, 1), ([(v, 1) for v in sg], 1, 1), ([(v, g[b]) for b, v in enumerate(lam[i])] + [(i, -1)], 0, 0)]
            for b, v in enumerate(lam[i]):
                rows.append(([(v, 1), *((sg[a], -1) for a in (b - 1, b) if 0 <= a < len(sg))], -np.inf, 0))
        q, d0 = self.p.q, self.p.d0
        for a, b in zip(q, d0, strict=True):
            if np.abs(a).max() > 1e-12:
                rows.append(([(v, a[i] * pv[k]) for i in np.flatnonzero(np.abs(a) > 1e-12) for k, v in enumerate(lam[i])], b - 2e-3, b + 2e-3))
        # dressings small
        for e in self.dress:
            t, _ = term(e, 1)
            rows.append((t, -np.inf, np.log(r_dress) - sum(e) * G))
        # masses
        det = {}
        for b, (_, r, c) in mw.BLOCKS.items():
            ent = {}
            for i in range(len(r)):
                for j in range(len(c)):
                    es = self.E[b, i, j]
                    if es:
                        x, zs = new(("E", b, i, j), -200, 5), []
                        for a, e in enumerate(es):
                            t, k = term(e, 2)
                            rows.append(([*t, (x, -1)], -np.inf, -k))
                            z = new(("y", b, i, j, a), 0, 1, 1)
                            rows.append(([(x, 1), *((v, -w) for v, w in t), (z, big)], -np.inf, k + big))
                            zs.append((z, 1))
                        rows.append((zs, 1, np.inf))
                        ent[i, j] = x
            det[b] = new(("det", b), -200, 9)
            cols = range(len(c)) if len(c) <= len(r) else range(len(r))
            swap = len(c) > len(r)
            import itertools
            zs = []
            for perm in itertools.permutations(range(len(c) if swap else len(r)), len(cols)):
                at = [(k, perm[k]) if swap else (perm[k], k) for k in cols]
                if all(a in ent for a in at):
                    rows.append(([(ent[a], 1) for a in at] + [(det[b], -1)], -np.inf, 0))
                    z = new(("p", b, perm), 0, 1, 1)
                    rows.append(([(det[b], 1), *((ent[a], -1) for a in at), (z, 3 * big)], -np.inf, 3 * big))
                    zs.append((z, 1))
            rows.append((zs, 1, np.inf))
            self.ent = getattr(self, "ent", {}) | {(b, *k): v for k, v in ent.items()}
        lg = float(np.log(mw.GST))
        for (b, side, i), m in floors.items():                                  # some entry of that row or column above the floor
            xs = [v for (bb, a, c), v in self.ent.items() if bb == b and (a, c)[side] == i and v < var and (("E", bb, a, c) in name)]
            zs = []
            for v in xs:
                z = new(("w", b, side, i, v), 0, 1, 1)
                rows.append(([(v, 1), (z, -big)], np.log(m / mw.MS) - lg - big, np.inf))
                zs.append((z, 1))
            rows.append((zs, 1, np.inf))
        for b, m in (need or {}).items():                                       # least determinant of a block (logarithm)
            rows.append(([(det[b], 1)], m, np.inf))
        miss = new("miss", 0, 60)
        x = new("x", 1, 14)
        if forces:
            s = mw.balance({}, ms)[0] + sum(mw.B[k] * min(len(r), len(c)) * lg for k, r, c in mw.BLOCKS.values())
            for a in range(3):
                t = [(det[b], float(mw.B[k][a])) for b, (k, *_) in mw.BLOCKS.items()] + [(x, -float(mw.rt.K[a]))]
                rows += [([*t, (miss, -1)], -np.inf, -s[a]), ([*t, (miss, 1)], -s[a], np.inf)]
        for i, v in (fixed or {}).items():
            lows[i], ups[i] = v
        R, C, V = zip(*((k, v, a) for k, (it, _, _) in enumerate(rows) for v, a in it), strict=True)
        c = np.zeros(var)
        c[miss] = 1
        out = milp(c, constraints=LinearConstraint(sp.csr_matrix((V, (R, C)), shape=(len(rows), var)), [a for _, a, _ in rows], [b for *_, b in rows]), integrality=np.array(ints), bounds=Bounds(lows, ups), options={"time_limit": seconds, "mip_rel_gap": gap})
        self.name = name
        return out, name

    def product(self, f, l, ban=()):  # noqa: E741
        """Largest product of vevs (exponents) that fills W with the fields F at the sizes L, all degrees to 40 vevs each; BAN: vevs not used."""
        m, on, n = self.p.ct.m, self.p.t.on, self.n
        c, mod = m.c, np.array(m.mod)
        k = np.flatnonzero(mod > 0)
        a = np.zeros((len(mod) + 3, n + len(k)))
        a[: len(mod), :n] = np.array(m.x[on]).T
        a[k, n + np.arange(len(k))] = mod[k]
        a[len(mod) :, :n] = c.r[on].T
        r, top = (m.t - m.x[list(f)].sum(0)).astype(float), -6 - c.r[list(f)].sum(0)
        up = np.full(n, 40.0)
        up[list(ban)] = 0
        s = milp(np.r_[-(np.minimum(l, -G - 0.05) + G), np.zeros(len(k))], constraints=LinearConstraint(a, np.r_[r, np.full(3, -np.inf)], np.r_[r, top]), integrality=np.ones(n + len(k)), bounds=Bounds(np.r_[np.zeros(n), np.full(len(k), -1e4)], np.r_[up, np.full(len(k), 1e4)]), options={"time_limit": 20})
        return None if s.x is None else tuple(np.round(s.x[:n]).astype(int).tolist())

    def deeper(self, l, near=1.0, record=None):  # noqa: E741
        """The largest product of every equation and entry at the sizes L, with all vevs and without the nine NEW ones; added when it is not a multiple of a listed one and is as large as the largest listed one less NEAR: number added."""
        c, k, new = self.p.t.c, 0, [self.nm.index(v) for v in NEW]
        val = lambda e: float(np.dot(e, l)) + sum(e) * G  # noqa: E731
        todo = [((c.name.index(f),), es, (f,)) for f, es in self.F.items()]
        todo += [((c.name.index(mw.BLOCKS[b][1][i]), c.name.index(mw.BLOCKS[b][2][j])), es, (b, i, j)) for (b, i, j), es in self.E.items() if mw_inside(self, b, i, j)]
        for f, es, tag in todo:
            top = max((val(e) for e in es), default=-300)
            for ban in ((), new):
                e = self.product(f, l, ban)
                if e and val(e) > top - near and not any((np.array(x) <= np.array(e)).all() for x in es):
                    es.append(e)
                    k += 1
                    if record is not None:
                        record.append((*tag, e))
        return k


DRESS = ("68.0 69.0", "33.2 41.0 81.0", "33.0 41.0 81.2", "8.0 9.0 67.0 68.0", "41.0 69.0 87.0 100.0", "9.0 24.0 37.0 41.0 87.0", "9.0 37.0 41.0 67.0 68.0 110.0", "41.0 41.0 100.0 103.0 104.0 113.0", "8.0 9.0 41.0 67.0 87.0 100.0", "0.2 9.0 26.0 41.0 67.0 68.0 74.1")
NEW = ("12.0", "13.0", "56.1", "80.0", "86.0", "90.0", "99.1", "105.1", "114.2")


def mw_inside(t, b, i, j):
    """May the pair have a mass at some degree by classes."""
    from generic_count_lib import inside

    if not hasattr(t, "lat"):
        t.lat, t.ok = t.p.ct.m.lattice(t.p.t.on), {}
    if (b, i, j) not in t.ok:
        n = t.p.t.c.name.index
        t.ok[b, i, j] = inside(t.lat, t.p.ct.m.t - t.p.ct.m.x[n(mw.BLOCKS[b][1][i])] - t.p.ct.m.x[n(mw.BLOCKS[b][2][j])])
    return t.ok[b, i, j]


def main(labels, deg_f, deg_m, r_dress, roof, ms, seconds, rounds, out, forces="1"):
    t0 = time.time()
    t = Tropical(labels, int(deg_f), int(deg_m))
    inv = [np.bincount([t.nm.index(v) for v in e.split()], minlength=t.n) for e in DRESS]
    t.dress = inv
    print("terms F", sum(map(len, t.F.values())), "masses", sum(map(len, t.E.values())), f"{time.time() - t0:.0f} s", flush=True)
    z = json.load(open(mw.DATA / "relations3_zero3d.json"))
    for d in z["draws"]:                                                    # sources of the late equations at the three stored zeros of 42 vevs
        v = dict(zip(z["on"], np.array(d["then"][-1]["vevs"])[:, 0], strict=True))
        print("columns", t.deeper(np.array([v.get(a, -20.0) for a in t.nm])), f"{time.time() - t0:.0f} s", flush=True)
    for f in ("35.0", "102.1"):
        print(f, [(sum(e) + 1, " ".join(t.nm[a] for a in np.repeat(np.arange(t.n), e))) for e in t.F[f]])
    res = []
    for it in range(int(rounds)):
        o, name = t.program(float(r_dress), np.log(3), FLOORS, float(ms), float(roof), float(seconds), forces=forces == "1")
        if o.x is None:
            print(it, "no solution:", o.message, f"{time.time() - t0:.0f} s", flush=True)
            res.append({"round": it, "status": int(o.status)})
            break
        x = o.x
        l = x[: t.n]  # noqa: E741
        det = {b: round(float(x[name["det", b]] + len(mw.BLOCKS[b][2] if b != "Hu" else mw.BLOCKS[b][1]) * np.log(mw.GST)), 1) for b in mw.BLOCKS}
        k = t.deeper(l)
        res.append({"round": it, "status": int(o.status), "miss": float(x[name["miss"]]), "bound": float(o.mip_dual_bound), "x": float(x[name["x"]]), "log det": det, "vevs": {v: float(f"{np.exp(z):.2g}") for v, z in zip(t.nm, l, strict=True)}, "added": k})
        print(res[-1], f"{time.time() - t0:.0f} s", flush=True)
        json.dump(res, open(out, "w"), indent=0)
        if not k:
            break


FLOORS = {("T", 0, 1): 4e14, ("Tb", 1, 1): 1.3e15}


if __name__ == "__main__":
    main(*sys.argv[1:])

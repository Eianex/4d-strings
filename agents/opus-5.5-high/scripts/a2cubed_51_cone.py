# ruff: noqa: E501
r"""Is there a vacuum set with the discrete symmetry kept, no mu term of the top's H_u at any order, all extra pairs massive and
rank-3 Yukawas? One mixed integer programme over all sets of neutral components (a2cubed-51).

A term F1 F2 (F3) v_1 ... v_k needs sum q = 0 and -sum r_B - 1 = m_i >= 0 for the three planes. For a covector (y, n), n_i >= 0, put
Y(F) = y.q_F + n.r_F and w = n_1 + n_2 + n_3. If Y(v) >= 0 for every vev, a term can exist only if Y(F1) + Y(F2) (+ Y(F3)) + w <= 0.
Conditions: D = 0 with the Fayet-Iliopoulos term, one component for each multiplet; mu forbidden (> 0) in a block of zeros of
the H_u L matrix; masses and Yukawas by complete matchings of the enlarged matrices, every entry allowed (<= 0) and even.
`free` L of the matching = the light H_d; leptons are matched together with e, ebar, H_u.
Needs on the path: a2cubed_check_*, a2cubed_rank_*, a2cubed_proton_{sym,vacuum}.py (branches named in the report).
"""

import itertools
import json
import time

import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import a2cubed_proton_vacuum as pv
import a2cubed_rank_fields as rf
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

DATA = "agents/opus-5.5-high/data/"
Q, U, D, L, E, HU, ONE = ps.Q, ps.U, ps.D, ps.L, ps.E, ps.HU, ps.ONE
W3 = (0, 0, 2, 0)


def load(row):
    k = ps.rows(DATA + "a2cubed_check.jsonl")[row]
    f = rf.load(DATA + "a2cubed_definitions.json", row, *k[:2])
    for m in f.mult:
        assert len(set(m["types"])) == 1
        m["type"] = m["types"][0]
    return f, ps.Group(f)


class Model:
    def __init__(self, row, gens=None):
        self.row, (self.f, self.g) = row, load(row)
        f, g = self.f, self.g
        self.basis, self.gram = np.round(6 * f.lat.I).astype(int).astype(object), f.spec.gram
        p = np.array([f.mult[i]["perp"][c] for i, c in g.comp]).astype(object)
        self.q = p @ self.gram @ self.basis.T  # exact integers, one row for each component
        self.t = 6 * (np.array(f.t, dtype=object) @ self.gram @ self.basis.T)
        self.r = np.array([f.mult[i]["rB"] for i, _ in g.comp])  # 6 r_B
        self.set, self.neutral = g.set, list(g.s)
        a = np.vstack([self.q, self.t]).astype(float)
        self.col = []  # independent columns are enough
        base = np.zeros((0, len(a)))
        for c in range(a.shape[1]):
            v = a[:, c] / (np.abs(a[:, c]).max() or 1)
            v = v - base.T @ (base @ v)
            v = v - base.T @ (base @ v)
            if np.linalg.norm(v) > 1e-6:
                self.col.append(c)
                base = np.vstack([base, v / np.linalg.norm(v)])
        s = np.abs(a[:, self.col]).max(0)
        self.sc = s
        self.qf, self.tf = a[:-1, self.col] / s, a[-1, self.col] / s
        self.rf = self.r / 6.0
        self.symmetry(gens or [])

    def symmetry(self, gens):
        self.gens = gens
        if gens:
            x, w, _, mod = self.g.phases(gens)
        else:
            x, w, mod = [()] * len(self.g.comp), (), []
        self.ph, self.w, self.mod = x, w, mod
        self.vev = [i for i in self.neutral if self.q[i].any() and all(v == 0 for v in x[i])]

    def ok(self, *ids):
        """Even under the kept group?"""
        return all((sum(self.ph[i][k] for i in ids) - self.w[k]) % n == 0 for k, n in enumerate(self.mod))

    def name(self, i):
        return "{}.{}".format(*self.g.comp[i])

    def cubic_up(self):
        """[(Q, u, H_u)] of the couplings without vevs, all rules."""
        st = pv.rt.Study(self.f, 0)
        at = {tuple(c): i for i, c in enumerate(self.g.comp)}
        tr = st.triples(st.comps(Q), st.comps(U), st.comps(HU))
        return [tuple(at[tuple(z)] for z in k) for k in tr]


class Programme:
    def __init__(self, m, big=300.0, delta=0.01, low=1e-3):
        self.m, self.big, self.delta = m, big, delta
        self.ri, self.ci, self.va, self.lo, self.hi = [], [], [], [], []
        self.l, self.u, self.int, self.cost = [], [], [], []
        nv, r = len(m.vev), m.qf.shape[1]
        self.ys = []
        self.s = self.var(nv, 0, 1, 1)
        self.x = self.var(nv, 0, big)
        z = self.var(1, low, np.inf)
        for k in range(nv):
            self.add([self.x[k], self.s[k]], [1, -big], -np.inf, 0)
            self.add([self.x[k], self.s[k]], [1, -1], 0, np.inf)
        for c in range(r):
            self.add([*self.x, *z], [*m.qf[m.vev, c], m.tf[c]], 0, 0)
        by = {}
        for k, i in enumerate(m.vev):
            by.setdefault(m.g.comp[i][0], []).append(self.s[k])
        for v in by.values():
            if len(v) > 1:
                self.add(v, 1, 0, 1)

    def var(self, n, a, b, i=0, c=0.0):
        k = len(self.l)
        self.l += [a] * n
        self.u += [b] * n
        self.int += [i] * n
        self.cost += [c] * n
        return list(range(k, k + n))

    def add(self, at, val, a, b):
        val = [val] * len(at) if np.isscalar(val) else val
        self.ri += [len(self.lo)] * len(at)
        self.ci += list(at)
        self.va += list(map(float, val))
        self.lo.append(a)
        self.hi.append(b)

    def covector(self, block):
        """One covector: >= 0 on the vevs, > 0 on H_u + L for the pairs of `block`."""
        m = self.m
        y = [*self.var(m.qf.shape[1], -1, 1), *self.var(3, 0, 1)]
        self.ys.append(y)
        for k, i in enumerate(m.vev):
            v = np.r_[m.qf[i], m.rf[i]]
            b = np.abs(m.qf[i]).sum() + np.clip(-m.rf[i], 0, None).sum()
            self.add([*y, self.s[k]], [*v, -b], -b, np.inf)
        for h, j in block:
            self.add(y, np.r_[m.qf[h] + m.qf[j], m.rf[h] + m.rf[j] + 1], self.delta, np.inf)

    def entry(self, ids):
        """Binary: the term made of `ids` and any number of vevs is not forbidden by any covector."""
        m = self.m
        e = self.var(1, 0, 1, 1)[0]
        v = np.r_[sum(m.qf[i] for i in ids), sum(m.rf[i] for i in ids) + 1]
        b = np.abs(v[:-3]).sum() + np.clip(v[-3:], 0, None).sum()
        for y in self.ys:
            self.add([*y, e], [*v, b], -np.inf, b)
        return e

    def matching(self, rows, cols, terms, want):
        """`want` disjoint entries; terms(row, column) = list of tuples of fields (alternatives). False if impossible by symmetry."""
        rr, cc, every = {}, {}, []
        for a, b in itertools.product(rows, cols):
            for ids in terms(a, b):
                if self.m.ok(*ids):
                    e = self.entry(ids)
                    rr.setdefault(a, []).append(e)
                    cc.setdefault(b, []).append(e)
                    every.append((e, ids))
        for g in (*rr.values(), *cc.values()):
            self.add(g, 1, 0, 1)
        if want and not every:
            return False
        if want:
            self.add([e for e, _ in every], 1, want, np.inf)
        return every

    def solve(self, seconds=60, gap=0.5):
        a = milp(np.array(self.cost), integrality=np.array(self.int), bounds=Bounds(self.l, self.u), options={"time_limit": seconds, "mip_rel_gap": gap},
                 constraints=LinearConstraint(coo_matrix((self.va, (self.ri, self.ci)), shape=(len(self.lo), len(self.l))).tocsr(), self.lo, self.hi))
        self.sol = a.x
        if a.x is None:
            return {2: "impossible", 1: "time"}.get(a.status, a.message), None
        return "found", [i for k, i in enumerate(self.m.vev) if a.x[self.s[k]] > 0.5]


def sets(m, i):
    return m.set.get(i, [])


def programme(m, h, zero_rows, zero_cols, hd=None, masses=(), up=True, down=True, lepton=True, separate=False, **kw):
    """mu block zero_rows x zero_cols forbidden; h in zero_rows is the H_u of the top; hd in zero_cols the light H_d (Yukawas)."""
    p = Programme(m, **kw)
    block = [(a, b) for a in zero_rows for b in zero_cols if m.ok(a, b)]
    for c in ([[b] for b in block] if separate else [block]) if block else []:
        p.covector(c)
    pair = lambda a, b: [(a, b)]  # noqa: E731
    p.ent = {}

    def need(name, *a):
        e = p.matching(*a)
        p.ent[name] = e
        return e is not False

    good = True
    hus, ls = sets(m, HU), sets(m, L)
    for t in masses:
        a, b = sets(m, ps.bar(t)), sets(m, t)
        if t == L:
            good &= need("L", [x for x in hus if x != h], [x for x in b if x != hd], pair, len(hus) - 1)
        elif t == ps.bar(t):  # symmetric: every row has an entry (necessary)
            for x in b:
                e = [p.entry((x, y)) for y in b if m.ok(x, y)]
                good &= bool(e)
                if e:
                    p.add(e, 1, 1, np.inf)
        else:
            good &= need(str(t), a, b, pair, min(len(a), len(b)))
    if up:
        bars = set(sets(m, ps.bar(U)))
        qb = sets(m, ps.bar(Q))
        good &= need("up", [*sets(m, Q), *bars], [*sets(m, U), *qb], lambda a, b: ([] if b in qb else [(a, b)]) if a in bars else ([(a, b)] if b in qb else [(a, b, h)]),
                     len(sets(m, Q)) + len(bars))
    if down:
        bars, qb = set(sets(m, ps.bar(D))), sets(m, ps.bar(Q))
        good &= need("down", [*sets(m, Q), *bars], [*sets(m, D), *qb], lambda a, b: ([] if b in qb else [(a, b)]) if a in bars else ([(a, b)] if b in qb else [(a, b, hd)]),
                     len(sets(m, Q)) + len(bars))
    if lepton:
        bars, hr = set(sets(m, ps.bar(E))), [x for x in hus if x != h]
        good &= need("lepton", [*(x for x in ls if x != hd), *bars], [*sets(m, E), *hr], lambda a, b: ([] if b in hr else [(a, b)]) if a in bars else ([(a, b)] if b in hr else [(a, b, hd)]),
                     len(ls) - 1 + len(bars))
    p.good = good
    return p


def run(m, h, zr, zc, hd, seconds=60, **kw):
    t0 = time.time()
    p = programme(m, h, zr, zc, hd, **kw)
    if not p.good:
        return "impossible by the discrete symmetry", None, p, 0
    s, on = p.solve(seconds)
    return s, on, p, round(time.time() - t0, 1)


def vacua(path):
    return [json.loads(x) for x in open(path, encoding="utf8")]


def positions(m, r):
    at = {tuple(c): j for j, c in enumerate(m.g.comp)}
    return [m.g.s.index(at[tuple(c)]) for c in r["set"]]


def main(path, line, seconds=60):
    r = vacua(path)[int(line)]
    m = Model(r["row"])
    gens = pv.kept(m.g, positions(m, r))
    m.symmetry(gens)
    cub = m.cubic_up()
    print("content", m.row, "group", [n for _, n in gens], "even neutral components", len(m.vev), "charges", m.qf.shape[1], "cubic up", [[m.name(i) for i in c] for c in cub], flush=True)
    allm = [ps.bar(D), D, U, E, Q, W3, L]
    allm = [t for t in (D, U, E, Q, W3) if t in m.set and ps.bar(t) in m.set]
    for h in sorted({c[2] for c in cub}):
        ls = [j for j in sets(m, L) if m.ok(h, j)]
        print("H_u", m.name(h), m.ph[h], "L it may pair with", [m.name(j) for j in ls])
        for sep in (False, True):
            print("  protected only", "one covector" if not sep else "one for each L", run(m, h, [h], ls, None, float(seconds), up=False, down=False, lepton=False, separate=sep)[::3], flush=True)
        for t in allm:
            print("  + masses", pv.rt.name(t), run(m, h, [h], ls, None, float(seconds), masses=(t,), up=False, down=False, lepton=False)[::3], flush=True)
        print("  + all coloured, e and weak triplets", run(m, h, [h], ls, None, float(seconds), masses=allm, up=False, down=False, lepton=False)[::3], flush=True)
        print("  + up", run(m, h, [h], ls, None, float(seconds), down=False, lepton=False)[::3], flush=True)
        for hd in ls:
            print("  H_d", m.name(hd), "| L masses", run(m, h, [h], ls, hd, float(seconds), masses=(L,), up=False, down=False, lepton=False)[::3],
                  "| down", run(m, h, [h], ls, hd, float(seconds), up=False, lepton=False)[::3], "| lepton", run(m, h, [h], ls, hd, float(seconds), up=False, down=False)[::3],
                  "| all", run(m, h, [h], ls, hd, 3 * float(seconds), masses=(*allm, L))[::3], flush=True)
    print(round(cm.memory()), "MB")


if __name__ == "__main__":
    import sys

    main(*sys.argv[1:])

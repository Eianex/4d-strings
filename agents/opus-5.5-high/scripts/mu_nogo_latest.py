# ruff: noqa: E501
"""Latest order of mu with every pair allowed a mass, ranks (3, 3, 3) and D = 0: annealing over sets of vevs (mu-nogo, second part).

M(H_u, L) has entries of least order k. F = cost of its best complete matching, c(h) = the same with h left alone. The light H_u contains h with
size v^a, a = c(h) - min c, and mu has effective order F - min c. The H_u of the cubic top must have a = 0. `pure`: the up matrix uses that H_u
only; `mixed`: any H_u of finite a. The light H_d is a column that completes the best matching. Orders: charges, torsion, m_i >= 0.
D = 0: Cartan part, one component for each multiplet, |v|^2 > 0 on all of them, every U(1) broken.
The annealing uses real numbers of vevs (linear programmes: lower bounds of the orders, upper bounds of the ranks); every record is then
computed again with whole numbers and torsion (exact). Moves: take out, put in or change one vev. A search: it gives examples, not a maximum.
Run: python FILE DEFINITIONS CHECK|KEYS CONTENT OUT.jsonl pure|mixed SECONDS SEED [H_u [SETS.jsonl]]
"""

import json
import sys
import time
from collections import defaultdict

import a2cubed_51_cone as co
import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import mu_nogo_maximal as mm
import mu_nogo_program as mp
import numpy as np
from mu_nogo_sizes import Products
from scipy.optimize import Bounds, LinearConstraint, linear_sum_assignment, linprog, milp

BIG = 1e4


class Real:
    """Least real number of vevs. The dual of each programme says for which other sets the value still holds."""

    def __init__(self, m):
        self.m, self.w, self.calls = m, np.array(m.vev), 0
        self.a, self.b = m.qf[m.vev].T, m.r[m.vev].T / 6.0
        self.known = {}
        q = len(self.a)
        self.slack = np.c_[np.r_[np.eye(q), np.zeros((3, q))], np.r_[-np.eye(q), np.zeros((3, q))], np.r_[np.zeros((q, 3)), -np.eye(3)]]

    def use(self, v):
        self.on = np.isin(self.w, list(v))

    def least(self, ids, exact=True):
        ids = tuple(sorted(ids))
        if ids in self.known:
            ok, sup, val = self.known[ids]
            hit = np.flatnonzero(~((~ok & self.on).any(1) | (sup & ~self.on).any(1))) if exact else np.flatnonzero(~(sup & ~self.on).any(1) & (val < 500))
            if len(hit):
                return None if val[hit[0]] > 500 else val[hit[0]]
            if not exact:
                hit = np.flatnonzero(~((~ok & self.on).any(1) | (sup & ~self.on).any(1)))
                if len(hit):
                    return None
        self.calls += 1
        q, c = len(self.a), np.flatnonzero(self.on)
        cols = np.c_[np.r_[self.a, self.b][:, c], self.slack]
        cost = np.r_[np.ones(len(c)), np.full(self.slack.shape[1], 1e4)]
        e = -sum(self.m.qf[i] for i in ids)
        r = -1 - sum(self.m.r[i] for i in ids) / 6.0
        z = linprog(cost, A_eq=cols[:q], b_eq=e, A_ub=cols[q:], b_ub=r, method="highs")
        n = len(c)
        val = 1e3 if z.x[n:].sum() > 1e-6 else z.fun
        ok = 1 - z.eqlin.marginals @ self.a - z.ineqlin.marginals @ self.b >= -1e-7
        ok[c] = True
        sup = np.zeros(len(self.w), bool)
        sup[c[z.x[:n] > 1e-9]] = True
        new = ok[None], sup[None], np.array([val])
        self.known[ids] = new if ids not in self.known else tuple(np.concatenate([a, b])[-80:] for a, b in zip(self.known[ids], new, strict=True))
        return None if val > 500 else val


class Cache:
    """least(ids) for changing sets: (W, order, support) holds for every v inside W that contains the support."""

    def __init__(self, m, g):
        self.p = Products(m, g, list(m.vev))
        self.m, self.g, self.w = m, g, np.array(m.vev)
        self.known, self.calls, self.slow = defaultdict(list), 0, 0

    def use(self, v):
        self.v = frozenset(v)
        self.on = np.isin(self.w, list(v)).astype(float)

    def least(self, ids, exact=True):
        ids = tuple(sorted(ids))
        up = min((k for _, k, s in self.known[ids] if k is not None and s <= self.v), default=None)
        for w, k, s in reversed(self.known[ids]):
            if k is None:
                if self.v <= w:
                    return None
            elif s <= self.v and (not exact or self.v <= w):
                return k
        m, g, p, t = self.m, self.g, self.p, len(self.p.tor)
        self.calls += 1
        e = -sum(m.qf[i] for i in ids)
        s = [int(g.w[k]) - sum(int(g.co[i][k]) for i in ids) for k in p.tor]
        r = -1 - sum(m.r[i] for i in ids) / 6.0
        lo, hi = np.r_[e, s, [-np.inf] * 3], np.r_[e, s, r]
        c = np.flatnonzero(np.r_[self.on, np.ones(t)] > 0)
        nv = int(self.on.sum())
        a, q = p.a[:, c[:nv]], len(e)
        z = linprog(np.ones(nv), A_eq=a[:q], b_eq=e, A_ub=a[-3:], b_ub=r, method="highs")  # lower bound, torsion left out
        if z.status == 2:
            self.known[ids].append((self.v, None, None))
            return None
        if up is not None and z.status == 0 and np.ceil(z.fun - 1e-6) >= up:
            s = next(s for _, k, s in self.known[ids] if k == up and s <= self.v)
            self.known[ids].append((self.v, up, s))
            return up
        z = milp(np.r_[np.ones(nv), np.zeros(t)], integrality=np.ones(nv + t), constraints=LinearConstraint(p.a[:, c], lo - 1e-6, hi + 1e-6),
                 bounds=Bounds(np.r_[np.zeros(nv), np.full(t, -200)], np.r_[np.full(nv, 30), np.full(t, 200)]), options={"time_limit": 3})  # fmt: skip
        if z.x is None:
            self.slow += z.status != 2
            self.known[ids].append((self.v, None, None))
            return None
        k, on = int(round(z.x[:nv].sum())), self.w[c[:nv]]
        self.known[ids].append((self.v, k, frozenset(int(i) for i, x in zip(on, z.x[:nv], strict=True) if x > 0.5)))
        if len(self.known[ids]) > 40:
            del self.known[ids][:10]
        return k


def generic(c, rows, cols, term):
    """Generic rank by allowed entries."""
    a = np.ones((len(rows), len(cols)))
    for i, x in enumerate(rows):
        for j, y in enumerate(cols):
            if any(c.least(ids, False) is not None for ids in term(x, y)):
                a[i, j] = 0
    r, k = linear_sum_assignment(a)
    return int((a[r, k] == 0).sum())


def light(c, hus, ls):
    """Effective order of mu, a(h) for every H_u, columns that may be the light H_d; order None: massless at every order."""
    a = np.array([[BIG if (k := c.least((x, y))) is None else k for y in ls] for x in hus], float)
    cost = {}
    for i, x in enumerate(hus):
        b = np.delete(a, i, 0)
        r, k = linear_sum_assignment(b)
        cost[x] = b[r, k].sum(), i, k
    low = min(z[0] for z in cost.values())
    size = {x: z[0] - low for x, z in cost.items()}
    if low >= BIG:
        return None, size, [], False  # a second pair is massless
    i, k = next(z[1:] for z in cost.values() if z[0] == low)
    full = {}
    for j in range(len(ls)):
        if j not in k:
            b = a[:, [*k, j]]
            r, q = linear_sum_assignment(b)
            full[ls[j]] = b[r, q].sum()
    best = min(full.values())
    return (None if best >= BIG else float(best - low)), size, [j for j, z in full.items() if z < best + 1e-6], True


class Case:
    def __init__(self, m, g, h, mixed):
        self.m, self.g, self.h, self.mixed, self.c = m, g, h, mixed, None
        st = lambda t: co.sets(m, t)  # noqa: E731
        self.hus, self.ls = st(co.HU), st(co.L)
        self.real, self.whole = Real(m), Cache(m, g)
        self.full = int(np.linalg.matrix_rank(m.qf[m.vev], tol=1e-8))
        self.pairs = [t for t in m.set if t not in (ps.ONE, co.HU, co.L) and ps.bar(t) in m.set and (t in ps.FAM or t == ps.bar(t) or t[0] == 2)]

    def ranks(self, size, hds):
        c, st, out = self.c, lambda t: co.sets(self.m, t), {}
        ups = [x for x in self.hus if size[x] < BIG / 2] if self.mixed else [self.h]
        out["up"] = self.enlarged(co.U, ups)
        bars, hs, best = set(st(ps.bar(co.E))), {x for x in self.hus if x != self.h}, None
        for hd in hds:  # the same H_d for down and leptons
            rows, cols = [*(x for x in self.ls if x != hd), *bars], [*st(co.E), *hs]
            f = lambda x, z: ([] if z in hs else [(x, z)]) if x in bars else ([(x, z)] if z in hs else [(x, z, hd)])  # noqa: E731, B023
            d, e = self.enlarged(co.D, [hd]), (generic(c, rows, cols, f), len(rows))
            if best is None or d[0] + e[0] > best[0]:
                best = d[0] + e[0], hd
                out["down"], out["lepton"] = d, e
        self.hd = best[1]
        for t in self.pairs:
            a, b = st(ps.bar(t)), st(t)
            out[str(t)] = generic(c, a, b, lambda x, z: [(x, z)]), min(len(a), len(b))
        return out

    def enlarged(self, b, hs):
        """Quark Yukawas with the Higgs fields hs, together with the masses of the pairs of Q and of b."""
        st = lambda t: co.sets(self.m, t)  # noqa: E731
        bars, qb = set(st(ps.bar(b))), set(st(ps.bar(co.Q)))
        rows, cols = [*st(co.Q), *bars], [*st(b), *qb]
        f = lambda x, z: ([] if z in qb else [(x, z)]) if x in bars else ([(x, z)] if z in qb else [(x, z, k) for k in hs])  # noqa: E731
        return generic(self.c, rows, cols, f), len(rows)

    def value(self, v, exact=False, beat=-1.0):
        """(energy, record) or None if D = 0 fails or a U(1) stays."""
        if np.linalg.matrix_rank(self.m.qf[v], tol=1e-8) < self.full or not mm.flat(self.m, v):
            return None
        self.c = self.whole if exact else self.real
        self.c.use(v)
        k, size, hds, one = light(self.c, self.hus, self.ls)
        if not one:
            return 99.0, {"order": None}
        if exact and k is not None and (k <= beat or size[self.h] > 0):
            return 99.0, {"order": k, "a of the top": size[self.h]}
        if not hds:
            hds = self.ls[:1]
        d = self.ranks(size, hds)
        miss = sum(n - r for r, n in d.values())
        a = size[self.h]
        o = 14 if k is None and miss else 30 if k is None else k
        return 5.0 * miss + 3 * min(a, 5) - min(o, 14 if miss else 99), {"order": k, "a of the top": a, "missing": miss, "H_d": self.m.name(self.hd), "ranks": {t: z for t, z in d.items() if z[0] < z[1]},
                "a": {self.m.name(x): z for x, z in size.items() if z < BIG / 2}, "vevs": len(v)}  # fmt: skip


def main(defs, check, name, out, mode, seconds, seed, top="", sets=""):
    m, _, g = mp.model(defs, check, name)
    at, rng, t0 = {m.name(i): i for i in range(len(g.comp))}, np.random.default_rng(int(seed)), time.time()
    tops = sorted({c[2] for c in m.cubic_up()})
    h = at[top] if top else tops[0]
    assert h in tops
    case = Case(m, g, h, mode == "mixed")
    of = {i: g.comp[i][0] for i in m.vev}
    start = []
    if sets:
        start = [[at[x] for x in r["names"]] for r in map(json.loads, open(sets, encoding="utf8")) if r["content"] == name and r.get("H_u") == m.name(h) and "names" in r]
    best, runs, tried, seen = None, 0, 0, set()
    while time.time() - t0 < float(seconds):
        if runs < len(start):
            v = list(start[runs])
        else:
            v, used, size = [], set(), int(rng.integers(40, 80))
            for i in rng.permutation(m.vev):
                if of[int(i)] not in used and len(v) < size:
                    v.append(int(i))
                    used.add(of[int(i)])
        now, first, mark = case.value(v), time.time(), 1e9
        runs += 1
        if now is None:
            continue
        span = float(seconds) / max(5, len(start))
        while time.time() - first < span and time.time() - t0 < float(seconds):
            w, z = list(v), rng.random()
            if z < 0.6 and len(w) > 8:
                w.pop(rng.integers(len(w)))
            if z > 0.45:
                i = int(rng.choice(m.vev))
                w = [x for x in w if of[x] != of[i]] + [i]
            if set(w) == set(v):
                continue
            tried += 1
            new = case.value(w)
            if new is None:
                continue
            heat = 0.1 + 0.9 * max(0.0, 1 - (time.time() - first) / (0.8 * span))
            gain = now[0] - new[0] + 0.01 * (len(v) - len(w))
            if gain < 0 and rng.random() > np.exp(gain / heat):
                continue
            v, now = w, new
            if now[0] < mark - 0.24 and now[1].get("missing") == 0 and now[1]["a of the top"] < 0.7 and frozenset(v) not in seen and (best is None or now[1]["order"] is None or now[1]["order"] > 0.6 * best):
                mark = now[0]
                seen.add(frozenset(v))
                _, e = case.value(v, True, best or 0)
                late = 99 if e["order"] is None else e["order"]
                if e.get("missing", 1) == 0 and e["a of the top"] == 0 and late > (best or 0):
                    best = late
                    r = {"content": name, "H_u": m.name(h), "mode": mode, **e, "real": now[1]["order"], "seed": int(seed)}
                    with open(out, "a", encoding="utf8") as fo:
                        fo.write(json.dumps(r | {"names": [m.name(i) for i in v]}, default=float) + "\n")
                    print(json.dumps(r, default=float), round(time.time() - t0), "s", f"{cm.memory():.0f} MB", flush=True)
            if cm.memory() > 190:
                case.real.known.clear()
                case.whole.known.clear()
        print("run", runs, "tried", tried, "calls", case.real.calls, case.whole.calls, "undecided", case.whole.slow, "now", round(now[0], 2), {k: z for k, z in now[1].items() if k != "a"},
              round(time.time() - t0), "s", f"{cm.memory():.0f} MB", flush=True)  # fmt: skip


if __name__ == "__main__":
    main(*sys.argv[1:])

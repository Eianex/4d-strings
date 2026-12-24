# ruff: noqa: E501
r"""Test P of wide-tests: no mu term of the top's H_u at any perturbative order, on the same set of vevs as tests 4 and 5.

A set S of vevs (one component of each multiplet) is protected if an integer covector y has y.q >= 0 for all vevs and
y.(H_u + L) > 0 for every L: then no product H_u L v_1 ... v_k is neutral. One mixed integer program runs over all S at once:
s_i = 1 needs y.q_i >= 0 and |v_i|^2 >= 1; sum |v|^2 q = -z Tr q; y.(H_u + L) >= DELTA; idea of a2cubed_5_cov.py (a2cubed-5).
Its solutions give the covector; every set that is kept is rechecked with exact integers (`certificate`).
Then tests 4 and 5 of a2cubed_rank_tests.py (712eb02b, not copied here) on subsets of the sets found. A sample, not a proof.
Run: python FILE DEFINITIONS.json OUT.jsonl SECONDS SEEDS ROW:TORSION:ORDER ...
"""

import itertools
import json
import sys
import time
from collections import Counter
from fractions import Fraction as Fr
from math import gcd, lcm

import a2cubed_check_models as cm
import a2cubed_rank_fields as rf
import a2cubed_rank_tests as rt
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import coo_matrix

L, UP = (0, 0, 1, -3), (0, 0, 1, 3)
SHY = ((), ((0, 0, 2, 0), (0, 1, 1, 1), (1, 1, 0, 0)), ((1, 0, 0, 2), L), ((0, 1, 1, 1), L))  # types that may prefer to be light, by seed


def charges(st, comps):
    """Integer charges (basis b = 6 I, units 1/2592) of the part neutral under SU(3) x SU(2)."""
    p = np.array([st.f.mult[i]["perp"][c] for i, c in comps]).astype(object)
    q = p @ st.gram @ st.basis.T
    return q  # 6 times the units of st.A


def singlets(st):
    return [(i, c) for i, c in st.by[rt.ONE] if st.f.mult[i]["high"][c].any()]


class Cover:
    def __init__(self, st):
        self.st, self.vev = st, singlets(st)
        self.q = charges(st, self.vev)
        self.scale = np.abs(self.q).max(0).astype(float)
        self.scale[self.scale == 0] = 1
        self.t = 6 * st.trace

    def mu(self, h):
        return charges(self.st, [h]) + charges(self.st, self.st.comps(L))

    def terms(self, kmax=3, most=40):
        """{(type, row, column): [(k, support)]}: mass terms with at most kmax vevs, over all singlet components, all rules, without
        the redundant ones (a smaller support at the same or a lower order). `every`: all of them; `tm`: at most `most` for each entry."""
        st = self.st
        st.set_vevs(self.vev)
        tm = st.mass_terms(kmax)
        rng, self.tm, self.every = np.random.default_rng(0), {}, {}
        for t in list(tm):
            a = tm.pop(t)[2]
            got = {}
            for r, c, *v, k in a.tolist():
                s = got.setdefault((r, c), {})
                x = frozenset(v[:k])
                s[x] = min(k, s.get(x, 9))
            del a
            for e, s in got.items():
                sub = lambda x, s=s: any(s.get(frozenset(y), 9) <= s[x] for n in range(len(x)) for y in itertools.combinations(x, n))  # noqa: E731
                keep = sorted(((k, x) for x, k in s.items() if not sub(x)), key=lambda z: (z[0], len(z[1]), sorted(z[1])))
                self.every[t, *e] = keep
                if len(keep) > most:  # the shortest ones and a random part of the rest
                    i = sorted(rng.permutation(np.arange(most // 2, len(keep)))[: most // 2].tolist())
                    keep = keep[: most // 2] + [keep[j] for j in i]
                if t != rt.bar(t) or e[0] <= e[1]:
                    self.tm[t, *e] = keep
        st.terms = {}

    def solve(self, h, seed=0, seconds=60, delta=0.01, big=300.0, separate=False, light=True, masses=False, shy=(), need=None, first=False, weak=False, force=()):
        """(status, vevs, y). light=False: only D = 0 (one component of each multiplet), no covector.
        separate=True: a different covector for every L. masses=True: also a complete matching of the coloured pairs by terms with
        <= 3 vevs that are on (`terms`), as many colourless pairs as possible, low orders preferred; shy: types that prefer high orders.
        need: instead, complete matchings of these types only; first=True: any solution (no objective).
        weak=True: instead of an allowed term, only y.(q_i + q_j) <= 0, which a term with any number of vevs needs. force: vevs that must be on."""
        st, nv, r = self.st, len(self.vev), self.q.shape[1]
        col = (self.q / self.scale).astype(float)
        mu = (self.mu(h) / self.scale).astype(float) if light else np.zeros((0, r))
        ng = (len(mu) if separate else 1) if light else 0
        low, up, integ, cost = [], [], [], []
        ri, ci, va, lo, hi = [], [], [], [], []
        rng = np.random.default_rng(seed)

        def var(n, a, b, i=0, c=0.0):
            k = len(low)
            low.extend([a] * n)
            up.extend([b] * n)
            integ.extend([i] * n)
            cost.extend([c] * n if np.isscalar(c) else c)
            return list(range(k, k + n))

        def add(at, val, a, b):
            val = [val] * len(at) if np.isscalar(val) else val
            ri.extend([len(lo)] * len(at))
            ci.extend(at)
            va.extend(map(float, val))
            lo.append(a)
            hi.append(b)

        ys = [var(r, -1, 1) for _ in range(ng)]
        s = var(nv, 0, 1, 1, (-(0.1 if masses else 1.0) * rng.random(nv)).tolist())
        x = var(nv, 0, big)
        z = var(1, 1e-3, np.inf)
        for g, y in enumerate(ys):
            for k in range(nv):
                m = np.abs(col[k]).sum()
                add([*y, s[k]], [*col[k], -m], -m, np.inf)
            for j, w in enumerate(mu):
                if not separate or j == g:
                    add(y, w, delta, np.inf)
        for k in range(nv):
            add([x[k], s[k]], [1, -1], 0, np.inf)
            add([x[k], s[k]], [1, -big], -np.inf, 0)
        for c in range(r):
            add([*x, *z], [*col[:, c], float(self.t[c] / self.scale[c])], 0, 0)
        by = {}
        for k, (i, _) in enumerate(self.vev):
            by.setdefault(i, []).append(s[k])
        for k in by.values():
            if len(k) > 1:
                add(k, 1, 0, 1)
        if masses:
            hs = st.comps(UP)
            for t in st.types() if need is None else need:
                rows, cols, every = {}, {}, []
                if weak:
                    qr, qc = (charges(st, st.comps(u)) / self.scale for u in (t, rt.bar(t)))
                    table = {(t, i, j): ((1, qr[i] + qc[j]),) for i in range(len(qr)) for j in range(len(qc)) if t != rt.bar(t) or i <= j}
                else:
                    table = self.tm
                for (t2, i, j), sup in table.items():
                    if t2 != t or (t == L and hs[j] == h):
                        continue
                    for k in sorted({k for k, _ in sup}):
                        rew = -8.0 + (k if t not in shy else -2.0 * k)
                        e = var(1, 0, 1, 1, rew + rng.random())[0]
                        every.append(e)
                        if t == rt.bar(t) and i != j:  # a symmetric matrix: the entry fills both rows
                            rows.setdefault(i, []).append(e)
                            rows.setdefault(j, []).append(e)
                        else:
                            rows.setdefault(i, []).append(e)
                            cols.setdefault(j, []).append(e)
                        if weak:
                            q = sup[0][1].astype(float)
                            m = np.abs(q).sum()
                            add([*ys[0], e], [*q, m], -np.inf, m)
                            continue
                        w = var(sum(n == k for n, _ in sup), 0, 1)
                        add([e, *w], [1, *[-1] * len(w)], -np.inf, 0)
                        for v, m in zip(w, (m for n, m in sup if n == k), strict=True):
                            for q in m:
                                add([v, s[q]], [1, -1], -np.inf, 0)
                want = min(len(st.comps(t)), len(st.comps(rt.bar(t))) - (t == L)) - st.eaten[t]
                if t == rt.bar(t) and (need or t[0]):  # necessary: every copy has some entry
                    if len(rows) < want:
                        return 2, None, None
                    for g in rows.values():
                        add(g, 1, 1, np.inf)
                    continue
                for g in (*rows.values(), *cols.values()):
                    add(g, 1, 0, 1)
                if t[0] or t[1] or need:
                    if want > 0 and not every:
                        return 2, None, None
                    if t != rt.bar(t) and want > 0:
                        add(every, 1, want, np.inf)
        for k in force:
            low[s[k]] = 1
        a = milp(np.array(cost) * (not first), constraints=LinearConstraint(coo_matrix((va, (ri, ci)), shape=(len(lo), len(low))).tocsr(), lo, hi),
                 integrality=np.array(integ), bounds=Bounds(low, up), options={"time_limit": seconds, "mip_rel_gap": 0.1 if masses else 0.3})  # fmt: skip
        if a.x is None:
            return a.status, None, None
        return a.status, [k for k in range(nv) if a.x[s[k]] > 0.5], a.x[: r * ng].reshape(ng, r)

    def certificate(self, h, on):
        """Exact integer y with y.q >= 0 on the vevs `on` and y.(H_u + L) > 0 for all L, or None."""
        q = np.array([self.q[k] for k in on])
        mu = self.mu(h)
        cols = [k for k in range(q.shape[1])]
        qf, mf = (q / self.scale).astype(float), (mu / self.scale).astype(float)
        n = len(cols)
        a = np.vstack([np.hstack([-qf, np.zeros((len(q), 1))]), np.hstack([-mf, np.ones((len(mu), 1))])])
        r = linprog(np.r_[np.zeros(n), -1], A_ub=a, b_ub=np.zeros(len(a)), bounds=[(-1, 1)] * n + [(0, None)], method="highs")
        if r.status or r.x[-1] < 1e-7:
            return None
        y0 = r.x[:n] / self.scale
        zero = [list(map(int, q[i])) for i in np.flatnonzero(np.abs(qf @ r.x[:n]) < 1e-8)]
        base, piv = echelon(zero, n)
        free = [k for k in range(n) if k not in piv]
        for den in (10**3, 10**5, 10**7, 10**9):
            m = float(np.abs(y0).max())
            y = [Fr(0)] * n
            for k in free:
                y[k] = Fr(float(y0[k] / m)).limit_denominator(den)
            for row, p in zip(base, piv, strict=True):
                y[p] = -sum((row[k] * y[k] for k in free), Fr(0))
            big = lcm(*(v.denominator for v in y))
            z = [int(v * big) for v in y]
            g = gcd(*z) or 1
            z = [v // g for v in z]
            if self.verify(z, q, mu):
                return z
        return None

    @staticmethod
    def verify(z, q, mu):
        return all(sum(a * int(b) for a, b in zip(z, v, strict=True)) >= 0 for v in q) and all(
            sum(a * int(b) for a, b in zip(z, v, strict=True)) > 0 for v in mu
        )


def echelon(rows, n):
    """Reduced rows (exact) and pivots."""
    base, piv = [], []
    for r in rows:
        v = [Fr(x) for x in r]
        for b, p in zip(base, piv, strict=True):
            if v[p]:
                k = v[p]
                v = [x - k * w for x, w in zip(v, b, strict=True)]
        p = next((k for k in range(n) if v[k]), None)
        if p is None:
            continue
        k = v[p]
        v = [x / k for x in v]
        for j, b in enumerate(base):
            if b[p]:
                k = b[p]
                base[j] = [x - k * w for x, w in zip(b, v, strict=True)]
        base.append(v)
        piv.append(p)
    return base, piv


def tuned(rt_orders):
    """(chosen + light copies, chosen, light) for the forces within 0.5."""
    n, res = rt.forces(rt_orders, 99, caps=())
    light = sum(k is None for ks in rt_orders.values() for k in ks)
    return (99 if n is None else n + light, 99 if n is None else n, light), res


def colour_missing(st, rk):
    eat = {rt.name(t): n for t, n in st.eaten.items()}
    return sum(max(0, m - z[-1] - eat.get(q, 0)) for q, (m, z) in rk.items() if q not in ("L", "e", "W"))


def explore(st, cov, h, on, rng, tries, seen, rec):
    """Tests 4 and 5 on `on` and on random subsets of it (a subset of a protected set is protected)."""
    st.set_vevs([cov.vev[k] for k in on])
    full = st.flat(range(len(on)))
    if full is None:
        rec["not flat"] += 1
        return
    st.mass_terms()
    now = full
    for n in range(tries):
        if n == 0:
            s, x = full
        else:
            drop = rng.choice(now[0], min(len(now[0]) - 1, int(rng.integers(1, 6))), replace=False)
            r = st.flat([i for i in now[0] if i not in drop])
            if r is None or not r[0]:
                rec["subset not flat"] += 1
                now = full if rng.random() < 0.3 else now
                continue
            s, x = r
        if st.left(s) != (4, 0):
            rec["larger group left"] += 1
            now = full if rng.random() < 0.3 else now
            continue
        rk, _ = st.ranks(s, x)
        miss = colour_missing(st, rk)
        if miss:
            rec["colour pair without mass"] += 1
            rec[f"least colour missing {miss}"] += 1
            now = full if rng.random() < 0.3 else now
            continue
        sv = st.light_top(h, s, x)
        if not (sv[0] >= 0.3 and (len(sv) == 1 or sv[1] < 1e-6)):
            rec["top lost"] += 1
            now = full if rng.random() < 0.3 else now
            continue
        rec["pass 4 and P"] += 1
        now = s, x
        od = st.orders(rk)
        key = str(sorted((rt.name(t), k) for t, k in od.items()))
        if key not in seen:
            seen[key] = {"h": h, "vevs": [st.v[i] for i in s], "x": [float(v) for v in x], "orders": od, "light up": sv}


def spread(seen, number, rng):
    """Some of the sets, those with few massless copies first."""
    light = lambda e: sum(k is None for ks in e["orders"].values() for k in ks)  # noqa: E731
    keys = sorted(seen)
    keys = [keys[i] for i in rng.permutation(len(keys))]
    return sorted(keys, key=lambda k: light(seen[k]))[:number]


def main(defs, out, seconds, seeds, *models):
    for m in models:
        t0 = time.time()
        row, tor, o = map(int, m.split(":"))
        st = rt.Study(rf.load(defs, row, o, tor))
        st.content()
        up = st.up()
        cov, seen, stat = Cover(st), {}, Counter()
        rec = {"model": m, "H_u": {}}
        rng = np.random.default_rng(7)
        a = cov.solve(None, light=False, seconds=float(seconds))
        rec["D = 0 with one component of each multiplet"] = "yes" if a[1] else ("impossible" if a[0] == 2 else "undecided")
        if a[1]:
            cov.terms()
        for i in st.top if a[1] else ():
            h, r = st.H[i], Counter()
            s, on, _ = cov.solve(h, 0, float(seconds))
            r["covector: " + ("found" if on else "impossible" if s == 2 else "undecided")] += 1
            if on is None:
                s, on, _ = cov.solve(h, 0, 3 * float(seconds), separate=True)
                r["one covector for each L: " + ("found" if on else "impossible" if s == 2 else "undecided")] += 1
                rec["H_u"][f"{h[0]}.{h[1]}"] = dict(r)
                continue
            for seed in range(int(seeds)):
                s, on, _ = cov.solve(h, seed, float(seconds), masses=True, shy=SHY[seed % len(SHY)])
                r["with coloured masses: " + ("found" if on else "impossible" if s == 2 else "undecided")] += 1
                if on:
                    explore(st, cov, h, on, rng, 40, seen, r)
                elif s == 2:
                    break
            rec["H_u"][f"{h[0]}.{h[1]}"] = dict(r)
        best = None
        for k in spread(seen, 12, rng):
            e = seen[k]
            c = tuned(e["orders"])
            if best is None or c[0] < best[0]:
                best = c[0], k, c[1], e
        rec["different mass orders"] = len(seen)
        if best:
            e = best[3]
            on = [cov.vev.index(tuple(v)) for v in e["vevs"]]
            y = cov.certificate(e["h"], on)
            st.set_vevs(e["vevs"])
            ex = st.exact(list(range(len(on))), np.array(e["x"]))
            rec["best"] = {"copies (all, chosen, light)": best[0], "orders": {rt.name(t): k for t, k in e["orders"].items()}, "forces": best[2],
                           "H_u": e["h"], "vevs": e["vevs"], "covector": y, "exact |v|^2": [str(v) for v in ex] if ex else None, "light up": e["light up"]}  # fmt: skip
        rec["seconds"], rec["peak MB"] = round(time.time() - t0), round(cm.memory())
        with open(out, "a", encoding="utf8") as fo:
            fo.write(json.dumps(rec, default=lambda v: v.item()) + "\n")
        b = rec.get("best", {})
        print(m, "H_u ranks", up["H_u by rank"], rec["D = 0 with one component of each multiplet"], rec["H_u"], "| sets", len(seen), "| copies", b.get("copies (all, chosen, light)"),
              b.get("orders"), b.get("forces", {}).get("least number", {}).get("tuned"), "exact", bool(b.get("covector")), bool(b.get("exact |v|^2")), rec["seconds"], "s", rec["peak MB"], "MB", flush=True)  # fmt: skip


if __name__ == "__main__":
    main(*sys.argv[1:])

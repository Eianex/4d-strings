# ruff: noqa: E501
r"""Search for the best vacuum pattern of a content by annealing over sets of vevs (task wide-tests): tests 3, 4, P and 5 together.

State: a set S of vevs, one component of each multiplet, always D-flat (linear program) and protected: a covector y with y.q >= 0 on S and
y.(H_u + L) > 0 for all L (linear program). Moves: one to three vevs on or off. Cost: pairs without mass; larger group left; the top lost from the massless Q and u; least miss of the
three forces with at most N chosen copies, every other copy at 1.4e18 GeV x eps^k with its true least order k (minimum assignment over the allowed terms).
Every good set is measured again with the functions of a2cubed_rank_tests.py (712eb02b) and exact certificates. A sample: "not found" is no proof.
Run: python FILE DEFINITIONS.json OUT.jsonl KMAX N SECONDS SEEDS [yukawa] [only=LLQ ...] ROW:TORSION:ORDER ...
"""

import itertools
import json
import sys
import time
from math import log, pi, sqrt

import a2cubed_check_models as cm
import a2cubed_rank_fields as rf
import a2cubed_rank_tests as rt
import numpy as np
import wide_tests_heavy as wh
import wide_tests_protect as wp
import wide_tests_yukawa as wy
from scipy.optimize import linear_sum_assignment, linprog

L0 = log(5.27e17 * sqrt(4 * pi / 12) / rt.MZ)
DE = log(wh.UNIT / (5.27e17 * sqrt(4 * pi / 12)))  # vevs are in units of 1/sqrt(alpha') = 1.4e18 GeV
NONE = 99
QT, UT = (0, 1, 1, 1), (1, 0, 0, -4)
TYPE = {v: k for k, v in rt.NAME.items()}


class Forces:
    """Least miss for given orders and at most n chosen copies; M_s(x) linear around 1/alpha_st = 12 (checked later without this)."""

    def __init__(self, only=()):
        self.memo, self.lp = {}, {}
        self.only = [tuple(sorted(TYPE[x] for x in o)) for o in only]  # the types of the chosen copies, e.g. LLQ; empty: every choice

    def one(self, sums, num, chosen, light, tops):
        """sums: total order of the natural copies of each type; num: (copies, copies of order 1) of each type; tops: floors."""
        key = tuple(sorted(sums.items())), tuple(sorted(num.items())), chosen, light, tops
        if key not in self.lp:
            self.lp[key] = min(self.half(sums, num, chosen, light, tops, small) for small in (False, True))
        return self.lp[key]

    def half(self, sums, num, chosen, light, tops, small):
        """small: E = log 1/eps below DE, where a copy of order 1 sits above M_s and does not count."""
        free = [(t, 0) for t in chosen] + [(t, 5) for t in light]
        n = len(free)
        a = np.zeros((3, n + 4))  # free masses, E, su, x, miss
        const = np.zeros(3)
        for i, (t, _) in enumerate(free):
            a[:, i] = rt.db(t) / 2 / pi
        for t, k in sums.items():  # log(M_s / M) = k E - DE - (x - 12) / 24
            m1 = num[t][1] if small else 0
            d = rt.db(t) / 2 / pi
            a[:, n] += d * (k - m1)
            a[:, n + 2] -= d * (num[t][0] - m1) / 24
            const -= d * (num[t][0] - m1) * (DE - 0.5)
        sb, b = rt.SUSY / 2 / pi, rt.SM / 2 / pi
        a[:, n + 1] = -sb
        a[:, n + 2] += rt.K - (sb + b) / 24
        const = const + sb * (L0 + log(rt.MZ / 1e3) + 0.5) + b * (L0 + 0.5) - rt.INV
        m = np.zeros((3, n + 4))
        m[:, -1] = 1
        ub, rhs = [*(a - m), *(-a - m)], [*(-const), *const]
        for i, (_, k) in enumerate(free):
            if k:
                w = np.zeros(n + 4)
                w[n], w[i] = k, -1
                ub.append(w)
                rhs.append(DE)
        cap = min((L0 + log(rt.MZ / rt.floor(t, False)) + DE - 0.05) / k for t, k in tops)  # no natural copy below its floor
        lo, up = (log(2), min(DE, cap)) if small else (DE, min(cap, log(20)))
        if up < lo:
            return 99.0
        top = [(0, L0 + log(rt.MZ / rt.floor(t, False))) for t, _ in free]
        c = np.zeros(n + 4)
        c[-1] = 1
        r = linprog(c, A_ub=np.array(ub), b_ub=rhs, bounds=[*top, (lo, up), (0, log(10)), (5, 25), (0, None)], method="highs")
        return float(r.x[-1]) if r.status == 0 else 99.0

    def choices(self, orders, light, m):
        """The copies of the given types with the highest or the lowest orders."""
        for o in self.only:
            if len(o) - len(light) != m or any(o.count(t) < light.count(t) for t in light):
                continue
            num = {t: o.count(t) - light.count(t) for t in set(o)}
            per = []
            for t, k in num.items():
                ks = sorted(x for x in orders.get(t, ()) if x != NONE)
                if len(ks) < k:
                    break
                per.append({tuple((t, x) for x in ks[:k]), tuple((t, x) for x in ks[len(ks) - k :])} if k else {()})
            else:
                for c in itertools.product(*per):
                    yield tuple(sorted(x for g in c for x in g))

    def least(self, orders, n):
        key = tuple((t, tuple(k)) for t, k in sorted(orders.items())), n
        if key in self.memo:
            return self.memo[key]
        light = tuple(t for t, ks in orders.items() for k in ks if k == NONE)
        copies = sorted({(t, k) for t, ks in orders.items() for k in ks if k != NONE})
        best = 99.0 + 5 * max(0, len(light) - n)
        for m in range(n - len(light) + 1):
            for c in self.choices(orders, light, m) if self.only else itertools.combinations_with_replacement(copies, m):
                if any(orders[t].count(k) < c.count((t, k)) for t, k in c):
                    continue
                sums = {t: sum(k for k in ks if k != NONE) for t, ks in orders.items()}
                num = {t: [len(ks) - ks.count(NONE), ks.count(1)] for t, ks in orders.items()}
                for t, k in c:
                    sums[t] -= k
                    num[t][0] -= 1
                    num[t][1] -= k == 1
                num = {t: tuple(v) for t, v in num.items()}
                tops = []
                for t, ks in sorted(orders.items()):
                    rest = [k for k in ks if k != NONE]
                    for u, k in c:
                        if u == t:
                            rest.remove(k)
                    if rest and t in ((1, 0, 0, 2), (1, 0, 0, -4)):
                        tops.append((t, max(rest)))
                best = min(best, self.one(sums, num, tuple(t for t, _ in c), light, tuple(tops or [((0, 0, 0, 6), 1)])))
        self.memo[key] = best
        return best


class Anneal:
    def __init__(self, st, cov, h, kmax, n, forces, seed):
        self.st, self.cov, self.h, self.kmax, self.n, self.F = st, cov, h, kmax, n, forces
        self.rng = np.random.default_rng(seed)
        self.col = (cov.q / cov.scale).astype(float)
        self.mu = (cov.mu(h) / cov.scale).astype(float)
        self.same = {}
        for k, (i, _) in enumerate(cov.vev):
            self.same.setdefault(i, []).append(k)
        self.sup, hs = {}, st.comps(wp.UP)
        for t in st.types():
            R, C = st.comps(t), st.comps(rt.bar(t))
            cols = [j for j in range(len(C)) if not (t == wp.L and C[j] == h)]
            want = min(len(R), len(cols)) - st.eaten[t]
            if want > 0:
                at = {j: a for a, j in enumerate(cols)}
                rows = [(i, at[j], k, m) for (t2, i, j), s in cov.every.items() if t2 == t and j in at for k, m in s if k <= kmax]
                a = np.zeros((len(rows), len(cov.vev)), bool)
                for x, r in enumerate(rows):
                    a[x, list(r[3])] = True
                self.sup[t] = (len(R), len(cols), want, np.array([r[:3] for r in rows], int).reshape(-1, 3), a)
        y = st.Y[hs.index(h)]
        self.Y = y / np.abs(y).max()
        self.phase = {t: np.exp(2j * pi * self.rng.random(v[:2])) for t, v in self.sup.items()}
        st.set_vevs(cov.vev)
        self.best, self.yuk = {}, None

    def yukawas(self, terms):
        """Supports of the block matrices of wide_tests_yukawa.py; a complete matching is necessary for rank 3 on the massless families."""
        st, hds, self.yuk = self.st, self.st.comps(wp.L), []
        nv, B = len(self.cov.vev), wy.blocks(st, self.h)
        for name, t in (("up", wy.U), ("down", wy.D), ("lepton", wy.E)):
            rows, cols, _, f, na, nb = B[name]
            ent, sup = [], []
            for (i, x), (j, y) in itertools.product(enumerate(rows), enumerate(cols)):
                a, b = i < na, j < nb
                for n, l in enumerate(hds if a and b and name != "up" else [None]):
                    g = f(x, y, a, b, l)
                    if g is None:
                        continue
                    for _, m in terms(*g):
                        z = np.zeros(nv, bool)
                        z[list(m)] = True
                        ent.append((i, j, n if l is not None else -1))
                        sup.append(z)
            size = len(cols) - st.eaten[t]
            self.yuk.append((name, len(rows), len(cols), size, np.array(ent, int).reshape(-1, 3), np.array(sup, bool).reshape(-1, nv)))

    def deficit(self, on):
        """Missing entries of the matchings: up, and down plus lepton for the best H_d."""
        off = np.ones(len(self.cov.vev), bool)
        off[on] = False
        n = len(self.st.comps(wp.L))
        lack = np.zeros((3, n), int)
        for a, (_, nr, nc, size, e, s) in enumerate(self.yuk):
            ok = e[~(s & off).any(1)]
            base = np.zeros((nr, nc))
            k = ok[:, 2] < 0
            base[ok[k, 0], ok[k, 1]] = 1
            for hd in range(n if a else 1):
                m = base.copy()
                k = ok[:, 2] == hd
                m[ok[k, 0], ok[k, 1]] = 1
                i, j = linear_sum_assignment(-m)
                lack[a, hd if a else slice(None)] = max(0, size - int(m[i, j].sum()))
        return int(lack.sum(0).min())

    def protected(self, on):
        n = self.col.shape[1]
        a = np.vstack([np.hstack([-self.col[on], np.zeros((len(on), 1))]), np.hstack([-self.mu, np.ones((len(self.mu), 1))])])
        r = linprog(np.r_[np.zeros(n), -1], A_ub=a, b_ub=np.zeros(len(a)), bounds=[(-1, 1)] * n + [(0, None)], method="highs")
        return r.status == 0 and r.x[-1] > 1e-4

    def orders(self, on):
        off = np.ones(len(self.cov.vev), bool)
        off[on] = False
        out, light = {}, {}
        for t, (nr, nc, want, e, a) in self.sup.items():
            ok = ~(a & off).any(1)
            m = np.full((nr, nc), 50.0)
            np.minimum.at(m, (e[ok, 0], e[ok, 1]), e[ok, 2])
            if t in (QT, UT):
                light[t] = rt.null(np.where(m < 50, self.phase[t] * 0.3 ** np.minimum(m, 9.0), 0))
            i, j = linear_sum_assignment(m)
            ks = sorted(m[i, j].astype(int).tolist())[:want]
            out[t] = [k if k < 50 else NONE for k in ks]
        y = self.Y
        if QT in light:
            y = light[QT].T @ y
        if UT in light:
            y = y @ light[UT]
        self.top = float(np.linalg.svd(y, compute_uv=False)[0]) if y.size else 0.0  # weight of the top on the massless Q and u
        return out

    def cost(self, on):
        od = self.orders(on)
        left = self.st.left(on)
        c = 6.0 * sum(k == NONE for t, ks in od.items() if t[0] or t[1] for k in ks) + 2.0 * (left[0] - 4 + left[1])
        c += 6.0 * max(0.0, 0.4 - self.top)
        if self.yuk:
            c += 1.0 * self.deficit(on)
        od2 = {t: [k for k in ks if not (k == NONE and (t[0] or t[1]))] for t, ks in od.items()}
        f = self.F.least(od2, self.n)
        return c + min(f, 30.0), od, f

    def run(self, on, seconds):
        t0, moves = time.time(), 0
        now = sorted(on)
        c, od, f = self.cost(now)
        while time.time() - t0 < seconds:
            moves += 1
            T = 0.6 * (1 - (time.time() - t0) / seconds) + 0.03
            new = set(now)
            for _ in range(int(self.rng.integers(1, 4))):
                if self.rng.random() < 0.5 and len(new) > 1:
                    new.discard(int(self.rng.choice(sorted(new))))
                else:
                    k = int(self.rng.integers(len(self.cov.vev)))
                    new -= set(self.same[self.cov.vev[k][0]])
                    new.add(k)
            r = self.st.flat(sorted(new))
            if r is None or not r[0]:
                continue
            new = [int(k) for k in r[0]]
            if new == now or not self.protected(new):
                continue
            c2, od2, f2 = self.cost(new)
            if c2 <= c or self.rng.random() < np.exp((c - c2) / T):
                now, c, od, f = new, c2, od2, f2
                key = str(sorted((rt.name(t), k) for t, k in od.items()))
                if c < 0.5 and key not in self.best:
                    self.best[key] = c, now, od
                    if len(self.best) >= 12:
                        break
        return moves, c, od


def start(st, cov, h, seed):
    """A protected flat set with a mass for all pairs, or for the coloured ones, or for none; seeds > 0 force a random vev on."""
    ts = [t for t in st.types() if min(len(st.comps(t)), len(st.comps(rt.bar(t))) - (t == wp.L)) > st.eaten[t]]
    rng = np.random.default_rng(seed)
    a = None
    for need in (tuple(ts), tuple(t for t in ts if t[0] or t[1]), ()):
        for _ in range(3 if seed else 1):
            f = (int(rng.integers(len(cov.vev))),) if seed else ()
            a, on, y = cov.solve(h, 0, 60, first=True, masses=bool(need), need=need, force=f)
            if on:
                return a, on, y
    return (a if not seed else 1), None, None


def measure(st, cov, h, on, n=4):
    """Tests 3, 4, P, 5 of the set with random coefficients and exact fractions."""
    v = [cov.vev[k] for k in on]
    st.set_vevs(v)
    s, x = st.flat(range(len(on)))
    st.mass_terms()
    rk, _ = st.ranks(s, x)
    od, ex = st.orders(rk), st.exact(s, x)
    light = sum(k is None for ks in od.values() for k in ks)
    f = wh.least(od, (1e3, 3e3, 1e4), max(n, light))
    c = max(f) if f[max(f)][0] <= 0.5 else 99
    c = c, c - light if c < 99 else 99, light
    out = {"H_u": h, "vevs": [v[i] for i in s], "left (Cartan, roots)": st.left(s), "colour pairs without mass": wp.colour_missing(st, rk), "light up": st.light_top(h, s, x),
           "orders": {rt.name(t): k for t, k in od.items()}, "exact |v|^2": [str(e) for e in ex] if ex else None, "covector": cov.certificate(h, [on[i] for i in s]),
           "copies (all, chosen, light)": c, "forces": f}  # fmt: skip
    sv = out["light up"]
    out["passes 3, 4, P"] = bool(ex and out["covector"] and out["left (Cartan, roots)"] == (4, 0) and not out["colour pairs without mass"] and sv[0] >= 0.3 and (len(sv) == 1 or sv[1] < 1e-6))
    st.set_vevs(cov.vev)
    return out


def main(defs, out, kmax, n, seconds, seeds, *models):
    yuk = "yukawa" in models
    only = [m[5:] for m in models if m.startswith("only=")]
    for m in (m for m in models if ":" in m):
        t0 = time.time()
        row, tor, o = map(int, m.split(":"))
        st = rt.Study(rf.load(defs, row, o, tor))
        st.content()
        st.up()
        cov, F = wp.Cover(st), Forces(only)
        cov.terms(int(kmax), 10**6)
        terms = wy.Terms(st, cov, int(kmax)) if yuk else None
        rec, best = {"yukawa": yuk, "model": m, "kmax": int(kmax), "chosen at most": int(n), "runs": []}, None
        for i in st.top:
            h = st.H[i]
            for seed in range(int(seeds)):
                a, on, _ = start(st, cov, h, seed)
                if on is None:
                    rec["runs"].append({"H_u": h, "covector": {2: "impossible"}.get(a, "undecided")})
                    print("  ", m, h, rec["runs"][-1], flush=True)
                    if a == 2:
                        break
                    continue
                st.set_vevs(cov.vev)
                an = Anneal(st, cov, h, int(kmax), int(n), F, seed)
                if yuk:
                    an.yukawas(terms)
                moves, c, od = an.run([int(k) for k in st.flat(on)[0]], float(seconds))
                run = {"H_u": h, "seed": seed, "moves": moves, "last cost": round(c, 2), "sets": len(an.best), "orders": {rt.name(t): k for t, k in od.items()}}
                got = []
                for _, on2, _ in sorted(an.best.values(), key=lambda b: b[0])[:6]:
                    r = measure(st, cov, h, on2, int(n))
                    got.append((r["passes 3, 4, P"], r["copies (all, chosen, light)"], r["light up"]))
                    if r["passes 3, 4, P"]:
                        rec.setdefault("sets", []).append(r)
                    if r["passes 3, 4, P"] and (best is None or r["copies (all, chosen, light)"] < best["copies (all, chosen, light)"]):
                        best = r
                run["measured"] = got
                rec["runs"].append(run)
                print("  ", m, run, round(time.time() - t0), "s", flush=True)
        rec["best"] = best
        rec["seconds"], rec["peak MB"] = round(time.time() - t0), round(cm.memory())
        with open(out, "a", encoding="utf8") as fo:
            fo.write(json.dumps(rec, default=lambda v: v.item()) + "\n")
        print(m, "BEST", best and (best["copies (all, chosen, light)"], best["orders"], best["forces"]), rec["seconds"], "s", rec["peak MB"], "MB", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])

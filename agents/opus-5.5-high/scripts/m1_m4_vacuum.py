# ruff: noqa: E501
"""A zero of F and D on an R-symmetric set with the exact coefficients of degree 3 and 4 (5 in M1) and one number per hidden invariant above (task m1-m4-lists).

W = sum of a . v(monomial); v from e62f_set_rules.Content.vector (whole numbers over a power of 12: made exact fractions here), so that hidden invariance is exact and Newton can go on
in 60 digits.  The exact coefficients are in the frame of the vertex operators: one sign per component, found from the stored generators, takes them to the frame of Content; the
residual of the fit to invariants is a check.  Units: polynomial coefficient = GST^(k-3) Lambda^(k-3) r / (factorials), r = 1 times a random phase for the drawn ones (law U of the older tasks).
Run: python FILE LABELS.pkl SETS.json KEY DEGREE STARTS OUT.json [SEED] [MORE] [H,H:L,L] [ZEROS]     MORE: degrees added afterwards, one by one, by continuation; H:L the class whose doublet pair is tuned light (or -);
     then FIELDS.pkl,CACHE.json,MOST: exact zeros of the coefficients put in to degree MOST (coefficient_rule_pictures through generic_count_zeros.Rule)
"""

import json
import sys
import time
from collections import Counter, defaultdict
from fractions import Fraction
from math import factorial
from pathlib import Path

import generic_count_rank as gr
import m1_m4_score as sc
import mpmath as mp
import numpy as np
from generic_count_lib import Model
from generic_count_sets import Count
from scipy.optimize import least_squares

DATA = Path(__file__).resolve().parents[1] / "data"
QUARTIC = {"551D40AD725A": "chosen_551d_quartic.json", "C14C91A0588D": "c14c_chosen_quartic.json", "0D0A9B9832EE": "m2_exact_quartic.json"}
GST, LAM, FI = 1.12, 2.235260532105804, 1 / (48 * np.pi**2)


def tidy(v):
    """Whole numbers over 12^k as the nearest doubles of the fractions (checked)."""
    out = []
    for x in v:
        f = Fraction(float(x)).limit_denominator(20736)
        assert abs(float(f) - x) < 1e-11 * max(1, abs(x)), x
        out.append(f)
    return out


class Exact:
    """Known coefficients of W in the frame of Content: value(fields) -> polynomial coefficient, None if not known."""

    def __init__(self, c, key):
        q = json.loads((DATA / QUARTIC[key]).read_text())
        fl = json.loads((DATA / f"a2cubed_{key}_fields.json").read_text())["fields"]
        at = {(*x["charge"], *x["r"]): i for i, x in enumerate(fl)}
        self.no = [at.get((*c.q[j].tolist(), *(-c.r[j]).tolist())) for j in range(len(c.q))]
        self.ex = {tuple(sorted(t)): z for t, z in q["C3"]} | {tuple(sorted(t)): GST * z for t, z in q["lambda"]}
        self.top = 4
        if key == "551D40AD725A":
            high = json.loads((DATA / "structure_551d_degree5.json").read_text())
            val = {tuple(sorted(r["fields"])): r["mu"] for r in high["rows"]}
            for r in json.loads((DATA / "coefficient_rule_five_551d.json").read_text())["rows"]:
                val[tuple(sorted(r["fields"]))] = r["mu"] if abs(r["mu"]) > 1e-9 else 0.0
            self.five = {k: GST**2 * v for k, v in val.items()}
        else:
            self.five = {}
        # signs: stored generator[j, i] = kappa s_j s_i E[i -> j] with kappa > 0 for the simple roots
        gens = {}
        for r, m in q["generators"]:
            gens[tuple(r)] = {(int(j), int(i)): x for j, i, x, _ in m}
            gens[tuple(-z for z in r)] = {(int(i), int(j)): x for j, i, x, _ in m}
        self.s = np.zeros(len(c.q))
        back = {n: j for j, n in enumerate(self.no) if n is not None}
        link = defaultdict(list)
        self.scale = Counter()
        for i in range(len(c.d["mult"])):
            for e in c.raising(i):
                for a, b in zip(*np.nonzero(e), strict=True):
                    x, y = c.at[i, int(a)], c.at[i, int(b)]  # x -> y
                    g = gens.get(tuple((c.q[y] - c.q[x]).tolist()))
                    if g is None or (z := g.get((self.no[y], self.no[x]))) is None:
                        continue
                    self.scale[round(abs(z), 6), round(abs(e[a, b]), 6)] += 1
                    k = np.sign(z) * np.sign(e[a, b])
                    link[x].append((y, k))
                    link[y].append((x, k))
        for j in range(len(c.q)):
            if self.s[j]:
                continue
            self.s[j], todo = 1, [j]
            while todo:
                x = todo.pop()
                for y, k in link[x]:
                    if not self.s[y]:
                        self.s[y] = k * self.s[x]
                        todo.append(y)
                    assert self.s[y] == k * self.s[x], "signs do not close"
        self.back = back

    def __call__(self, f):
        n = [self.no[j] for j in f]
        if None in n or len(f) > 5:
            return None
        k = tuple(sorted(n))
        t = self.ex if len(f) <= 4 else self.five
        if k not in t:
            return None if len(f) > 4 else "missing"
        return t[k] * np.prod(self.s[list(f)]) / np.prod([factorial(z) for z in Counter(k).values()])


class Zero:
    """F of the fields that W reaches and D of every hidden generator on one set of vevs."""

    def __init__(self, labels, names, top, seed=1, use=True, zero=None, light=None):
        """light: (names of the H, names of the L, draw) of one class; a null vector of their mass matrix is added as unknowns: the pair tuned light."""
        self.ct = ct = Count(Model(labels))
        self.t = t = gr.Terms(labels, 0, names)
        c = t.c
        self.on = [list(ct.neu).index(j) for j in t.on]
        self.off = sc.feed(ct, ct.m, self.on, ct.m.lattice(t.on))
        self.ex = ex = Exact(c, c.d["key"])
        self.top, self.use = top, use
        mons, _ = sc.system(t, top, self.off)
        by = defaultdict(list)
        self.stat = Counter()
        for m in mons:
            fl = [m[1], *(t.on[i] for i in np.repeat(np.arange(t.n), m[2]))]
            if zero and zero(fl):
                self.stat[m[0], "zero by the rule"] += 1
                by[m[3]].append((m, fl, True))
            else:
                by[m[3]].append((m, fl, False))
        rng = np.random.default_rng(seed)
        self.k, self.f, self.e, self.c, self.worst, self.free = [], [], [], [], 0.0, 0
        self.known = []
        self.zero = zero
        for ids in sorted(by, key=lambda i: (len(i), i)):
            rows = by[ids]
            v = np.array([[float(z) for z in tidy(m[4])] for m, _, _ in rows])
            k = rows[0][0][0]
            sym = np.array([np.prod([factorial(int(z)) for z in np.unique(np.array(fl), return_counts=True)[1]]) for _, fl, _ in rows], float)
            val = [ex(fl) if use else None for _, fl, _ in rows]
            if any(isinstance(z, str) for z in val):
                self.stat[k, "allowed, not in the list of exact terms"] += sum(isinstance(z, str) for z in val)
                val = [0.0 if isinstance(z, str) else z for z in val]
            hard = [(i, z) for i, z in enumerate(val) if z is not None] + [(i, 0.0) for i, r in enumerate(rows) if r[2] and val[i] is None]
            a, base = np.zeros(v.shape[1], complex), np.eye(v.shape[1])
            if hard:
                ix = [i for i, _ in hard]
                a = np.linalg.pinv(v[ix], rcond=1e-9) @ np.array([z for _, z in hard], complex)
                self.worst = max(self.worst, np.abs(v[ix] @ a - np.array([z for _, z in hard])).max())
                _, s, w = np.linalg.svd(v[ix])
                base = w[int((s > 1e-9).sum()) :].T
            if base.shape[1] and np.abs(v @ base).max() > 1e-9:
                z = base @ (rng.normal(size=base.shape[1]) + 1j * rng.normal(size=base.shape[1]))
                z = z / np.abs((v @ z) * sym).max() * (GST * LAM) ** (k - 3)
                a, self.free = a + z, self.free + np.linalg.matrix_rank(v @ base, tol=1e-9)
                self.stat[k, "drawn"] += len(rows)
            else:
                self.stat[k, "known"] += len(rows)
            for (m, _, _), row in zip(rows, v, strict=True):
                if abs(row @ a) > 1e-9:
                    self.k.append(k)
                    self.f.append(m[1])
                    self.e.append(m[2])
                    self.c.append([(complex(z), Fraction(float(y)).limit_denominator(20736)) for z, y in zip(a, row, strict=True) if y])
                    self.known.append(bool(hard) and not (base.shape[1] and np.abs(row @ base).max() > 1e-9))
        self.aux = 0
        if light:
            self.tune(light, top)
        self.k, self.e = np.array(self.k), np.array(self.e, float).reshape(-1, t.n + self.aux)
        rows = sorted(set(self.f))
        self.rows, self.r = rows, np.array([rows.index(z) for z in self.f], int)
        self.ne = len(rows)
        self.val = np.array([sum(a * float(y) for a, y in z) for z in self.c])
        self.w = np.ones(len(self.k))  # weight of every term (continuation)
        self.q, self.d0 = ct.dq[self.on].T, ct.dt * FI
        gen = ct.generators()
        self.g = [np.rint(e[np.ix_(self.on, self.on)]) for _, e in gen if np.abs(e[np.ix_(self.on, self.on)]).max(initial=0) > 1e-9]
        self.whole = [np.rint(e) for _, e in gen]

    def tune(self, light, top):
        import m1_m4_physics as ph

        t, c = self.t, self.t.c
        hs, ls = ([c.name.index(z) for z in side] for side in light[:2])
        ph = self.ph = ph.Physics(None, None, None, light[2], self.use, self)
        self.aux = len(ls) - 1
        self.e = [np.r_[e, np.zeros(self.aux)] for e in self.e]
        for h in hs:
            for i, z in enumerate(ls):
                for k in range(1, top - 1):
                    for r in t.rows([h, z], k):
                        f = [h, z, *(t.on[q] for q in r)]
                        co = ph.coef(f, 2)
                        if abs(co) < 1e-12:
                            continue
                        a, v = ph.a[tuple(sorted(c.comp[j][0] for j in f))], c.vector(f)
                        self.k.append(k + 2)
                        self.f.append(-1 - h)
                        self.e.append(np.r_[np.bincount(r, minlength=t.n), [float(q + 1 == i) for q in range(self.aux)]])
                        self.c.append([(complex(x), Fraction(float(w)).limit_denominator(20736)) for x, w in zip(a, v, strict=True) if w])
                        self.known.append(k <= 2)

    def d(self, y):
        n = len(y) // 2
        m = self.t.n
        r, j = self.d_(np.r_[y[:m], y[n : n + m]])
        return r, np.c_[j[:, :m], np.zeros((len(r), n - m)), j[:, m:], np.zeros((len(r), n - m))]

    def d_(self, y):
        n = len(y) // 2
        x = np.exp(y[:n] + 1j * y[n:])
        r, j = [self.q @ np.abs(x) ** 2 - self.d0], [np.c_[self.q * 2 * np.abs(x) ** 2, np.zeros((len(self.d0), n))]]
        if self.g:
            o = np.array([x.conj() @ (e @ x) for e in self.g], complex)
            a, b = np.array([x.conj() * (e @ x) for e in self.g]), np.array([(x.conj() @ e) * x for e in self.g])
            k = np.c_[a + b, 1j * (b - a)]
            r, j = [*r, o.real, o.imag], [*j, k.real, k.imag]
        return np.concatenate(r), np.vstack(j)

    def every(self, y):
        """F over the sum of the moduli of its terms, D times 30, with the Jacobian in (log |x|, phase)."""
        n = len(y) // 2
        w = np.exp(self.e @ (y[:n] + 1j * y[n:])) * self.val * self.w
        f, s = np.zeros(self.ne, complex), np.bincount(self.r, np.abs(w), self.ne) + 1e-300
        np.add.at(f, self.r, w)
        a, b = np.zeros((self.ne, n), complex), np.zeros((self.ne, n))
        np.add.at(a, self.r, w[:, None] * self.e)
        np.add.at(b, self.r, np.abs(w)[:, None] * self.e)
        u, v = a / s[:, None] - (f / s**2)[:, None] * b, 1j * a / s[:, None]
        d, j = self.d(y)
        f = f / s
        return np.r_[f.real, f.imag, 30 * d], np.vstack([np.c_[u.real, v.real], np.c_[u.imag, v.imag], 30 * j])

    def solve(self, starts, seed=1, up=0.0, log=True, low=1e-6):
        """Zeros from random starts: [(largest vev, y)] and what stopped the others."""
        rng, n, out, t0, m = np.random.default_rng(seed), self.t.n + self.aux, [], time.time(), self.t.n
        for s in range(starts):
            y = np.r_[np.log(rng.uniform(0.02, 0.4, n)), rng.uniform(-np.pi, np.pi, n)]
            r = least_squares(lambda z: self.every(z)[0], y, lambda z: self.every(z)[1], xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=600, bounds=(np.r_[np.full(n, -16), np.full(n, -60)], np.r_[np.full(m, up), np.full(n - m, 5), np.full(n, 60)]))
            x = np.exp(r.x[:m])
            ok = 2 * r.cost < 1e-20 and x.min() > low
            if log:
                print("  start", s, f"{2 * r.cost:.1e} | vevs {x.min():.2g} to {x.max():.3g}, median {np.median(x):.3g}", "ZERO" if ok else "", f"{time.time() - t0:.0f} s", flush=True)
            if ok:
                out.append((float(x.max()), r.x))
        return sorted(out, key=lambda z: z[0])

    def small(self, y, steps=80, rate=0.3, least=3e-3):
        """Along the zeros towards smaller vevs (least sum of |x|^p of the large ones), Newton after every step."""
        n, best = len(y) // 2, y
        m = self.t.n
        size = lambda z: np.log(np.sum(np.exp(8 * z[:m]))) / 8 + 0.01 * np.sum(np.maximum(np.log(least) - z[:m], 0) ** 2)  # noqa: E731
        for _ in range(steps):
            _, j = self.every(best)
            u, s, w = np.linalg.svd(j)
            null = w[int((s > 1e-8 * s[0]).sum()) :]
            big = np.exp(8 * (best[:m] - best[:m].max()))
            g = np.r_[big / big.sum() - 0.02 * np.maximum(np.log(least) - best[:m], 0), np.zeros(2 * n - m)]
            d = null.T @ (null @ g)
            if np.abs(d).max() < 1e-4:
                break
            new = self.newton(best - rate * d / np.abs(d).max())
            if new is None or size(new) > size(best) - 1e-5 or new[:m].min() < np.log(1e-6):
                rate /= 2
                if rate < 1e-3:
                    break
                continue
            best = new
        return best

    def newton(self, y, steps=30):
        for _ in range(steps):
            f, j = self.every(y)
            if np.abs(f).max() < 1e-13:
                return y
            d = np.linalg.lstsq(j, -f, rcond=1e-10)[0]
            if not np.isfinite(d).all() or np.abs(d).max() > 3:
                return None
            y = y + d
        return y if np.abs(self.every(y)[0]).max() < 1e-11 else None

    def sharp(self, y, digits=70, steps=14):
        """Newton in many digits, invariants as exact fractions, charges as whole numbers: (V, y)."""
        mp.mp.dps, n = digits, len(y) // 2
        z = [mp.mpc(a, b) for a, b in zip(y[:n], y[n:], strict=True)]
        u = float(self.ct.m.c.d["U"])
        q = np.rint(self.q * u).astype(int)
        assert np.abs(q - self.q * u).max() < 1e-9
        tr = [Fraction(float(v)).limit_denominator(10**4) for v in self.ct.m.c.d["trace"]]
        d0 = [-mp.mpf(a.numerator) / a.denominator / (48 * mp.pi**2) for a in tr]
        c = [mp.fsum(mp.mpc(a) * f.numerator / f.denominator for a, f in v) * mp.mpf(float(w)) for v, w in zip(self.c, self.w, strict=True)]
        terms = [[(i, int(e)) for i, e in enumerate(r) if e] for r in self.e]
        inv, hist = np.linalg.pinv(self.every(y)[1], rcond=1e-9), []
        for _ in range(steps + 1):
            f, s = [mp.mpc(0)] * self.ne, [mp.mpf(0)] * self.ne
            for v, r, k in zip(c, self.r, terms, strict=True):
                w = v * mp.exp(sum(e * z[i] for i, e in k))
                f[r] += w
                s[r] += abs(w)
            x = [mp.exp(a) for a in z[: self.t.n]]
            d = [mp.fsum(int(a) * abs(b) ** 2 for a, b in zip(row, x, strict=True) if a) / int(u) - t / int(u) for row, t in zip(q, d0, strict=True)]
            o = [mp.fsum(int(e[i, j]) * mp.conj(x[i]) * x[j] for i, j in np.argwhere(e)) for e in self.g]
            hist.append(mp.fsum(abs(a) ** 2 for a in [*f, *d, *o]))
            if len(hist) > steps or hist[-1] < mp.mpf(10) ** (-2 * digits + 25):
                break
            res = [a / b for a, b in zip(f, s, strict=True)]
            res = [mp.re(a) for a in res] + [mp.im(a) for a in res] + [30 * a for a in d] + [30 * mp.re(a) for a in o] + [30 * mp.im(a) for a in o]
            big = max(abs(a) for a in res)
            dy = inv @ np.array([float(a / big) for a in res])
            z = [a - big * mp.mpc(dy[i], dy[n + i]) for i, a in enumerate(z)]
        self.last = z
        return hist[-1], np.r_[[float(mp.re(a)) for a in z], [float(mp.im(a)) for a in z]]

    def flat(self, y):
        """(real flat directions, real rank of the conditions, broken generators inside the set, unbroken hidden generators, is every F condition independent of the others up to gauge)."""
        n = len(y) // 2
        s = np.linalg.svd(self.every(y)[1], compute_uv=False)
        r = int((s > 1e-8 * s[0]).sum())
        x = np.zeros(len(self.ct.neu), complex)
        x[self.on] = np.exp(y[: self.t.n] + 1j * y[n : n + self.t.n])
        g = [1j * a * x for a in self.ct.dq.T]
        for e in self.whole:
            g += [e @ x - e.T @ x, 1j * (e @ x + e.T @ x)]
        g = np.array(g)
        off = np.setdiff1d(np.arange(len(x)), self.on)
        real = lambda a: np.c_[a.real, a.imag]  # noqa: E731
        tot = np.linalg.matrix_rank(real(g), tol=1e-7)
        ins = tot - (np.linalg.matrix_rank(real(g[:, off]), tol=1e-7) if len(off) else 0)
        return int(2 * n - r - ins), r, int(ins), int(tot), float(s[r - 1] / s[0]), float(s[r] / s[0]) if r < len(s) else 0.0


def export(p, z, digits=70):
    """Everything a second program needs to check the zero z (vevs in many digits, from Zero.sharp) without this one."""
    n, u = p.t.n, int(p.ct.m.c.d["U"])
    word = lambda a: [mp.nstr(mp.re(a), digits), mp.nstr(mp.im(a), digits)]  # noqa: E731
    on = np.flatnonzero(p.w > 0)
    return {"charges (rows) times": u, "charges": np.rint(p.q * u).astype(int).tolist(), "D: sum |v|^2 charge = -trace / (48 pi^2 times)": [str(Fraction(float(v)).limit_denominator(10**4)) for v in p.ct.m.c.d["trace"]],
            "raising operators on the vevs": [[[int(i), int(j), int(e[i, j])] for i, j in np.argwhere(e)] for e in p.g], "log vevs (then log of the unknowns of the null vector)": [word(a) for a in z], "vevs": n,
            "terms of F (equation, exponents, coefficient)": [[int(p.r[i]), [[int(k), int(p.e[i][k])] for k in np.flatnonzero(p.e[i])], word(mp.fsum(mp.mpc(a) * f.numerator / f.denominator for a, f in p.c[i])), bool(p.known[i])] for i in on],
            "fields of the equations": [p.t.c.name[j] if j >= 0 else "null vector of the row " + p.t.c.name[-1 - j] for j in p.rows]}


def grow(p, y, log=True):
    """Terms of the new degree (weight 0 now) switched on step by step, Newton after each: y or None, and the weight reached."""
    new, w, h = p.w == 0, 0.0, 0.05
    while w < 1:
        p.w[new] = min(1, w + h)
        z = p.newton(y)
        if z is None or np.abs(z - y).max() > 1.0:
            h /= 2
            if h < 1e-4:
                p.w[new] = w
                return None, w
            continue
        y, w, h = z, min(1, w + h), min(0.25, h * 1.5)
    return y, 1.0


def main(labels, sets, key, top, starts, out, seed=1, more=0, light=None, zeros=None):
    names, top, more = json.load(open(sets))[key], int(top), int(more)
    t0 = time.time()
    rule, zero = None, None
    if zeros:
        from generic_count_zeros import Rule

        fields, cache, most = zeros.split(",")
        rule = Rule(fields, cache)
        q = Model(labels).c.q
        zero = lambda fl: len(fl) <= int(most) and len(fl) > 4 and rule([tuple(q[j].tolist()) for j in fl]) == "zero"  # noqa: E731
    light = [light.split(":")[0].split(","), light.split(":")[1].split(","), 100] if light and light != "-" else None
    p = Zero(labels, names, top + more, int(seed), zero=zero, light=light)
    if rule:
        rule.save()
    n, m = p.t.n + p.aux, p.t.n
    p.w = (p.k <= top).astype(float)
    print(key, "vevs", n, "| F", p.ne, "| terms by degree", {k: v for k, v in sorted(Counter(p.k.tolist()).items())}, "| status", {f"{a} {b}": v for (a, b), v in sorted(p.stat.items())}, "| misfit of the exact terms", f"{p.worst:.1e}", "| moduli of generators", dict(p.ex.scale), f"{time.time() - t0:.0f} s", flush=True)
    z = p.solve(int(starts), 7)
    rec = {"set": key, "names": names, "degree": top, "seed": int(seed), "starts": int(starts), "light": light, "zeros": len(z), "points": []}
    for _, y in z[:3]:
        y = p.small(y)
        V, y = p.sharp(y)
        x = np.exp(y[:m])
        fl = p.flat(y)
        print(f"  V = {mp.nstr(V, 3)} | vevs {x.min():.3g} to {x.max():.3g}, median {np.median(x):.3g} | real flat directions {fl[0]} (conditions {fl[1]}, gauge directions on the set {fl[2]}, broken generators {fl[3]}, gap {fl[4]:.0e} {fl[5]:.0e})", flush=True)
        if not rec["points"]:
            rec["check"] = export(p, p.last)
        r = {"degree": top, "V": mp.nstr(V, 5), "vevs": [[float(y[i]), float(y[n + i])] for i in range(m)], "largest": float(x.max()), "median": float(np.median(x)), "flat": fl[0], "then": []}
        w = y
        for k in range(top + 1, top + more + 1):
            p.w = (p.k < k).astype(float)
            p.w[p.k == k] = 0
            keep = p.k <= k
            if (p.k == k).any():
                u, s = grow_only(p, w, keep)
            else:
                u, s = w, 1.0
            if u is None:
                print(f"    degree {k}: lost at weight {s:.3g} of the new terms", flush=True)
                r["then"].append({"degree": k, "lost at weight": s})
                break
            V, u = p.sharp(u)
            v = np.exp(u[:m])
            print(f"    degree {k}: V {mp.nstr(V, 3)} | largest change of a vev, factor {np.exp(np.abs(u[:m] - w[:m]).max()):.3g} | vevs up to {v.max():.3g} | real flat {p.flat(u)[0]}", flush=True)
            r["then"].append({"degree": k, "V": mp.nstr(V, 5), "largest factor": float(np.exp(np.abs(u[:m] - w[:m]).max())), "largest": float(v.max()), "flat": p.flat(u)[0]})
            w = u
        rec["points"].append(r)
        p.w = (p.k <= top).astype(float)
    json.dump(rec, open(out, "w"))
    print(f"  {len(z)} zeros of {starts} starts, {time.time() - t0:.0f} s")


def grow_only(p, y, keep):
    """grow() with the terms above the new degree left out."""
    full = p.k, p.f, p.e, p.c, p.r, p.val, p.w
    ix = np.flatnonzero(keep)
    p.k, p.f, p.e, p.c, p.r, p.val, p.w = p.k[ix], [p.f[i] for i in ix], p.e[ix], [p.c[i] for i in ix], p.r[ix], p.val[ix], p.w[ix]
    u, s = grow(p, y)
    w = p.w
    p.k, p.f, p.e, p.c, p.r, p.val, p.w = full
    p.w = np.zeros(len(full[0]))
    p.w[ix] = w
    return u, s


if __name__ == "__main__":
    main(*sys.argv[1:])

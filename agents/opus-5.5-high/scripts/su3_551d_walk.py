# ruff: noqa: E501
"""Walk along F = D = 0 of a content with a hidden SU(3) kept, and W_0 and the dilaton there (task 551d-su3, steps 2 and 3).

Everything is b565_walk.py restricted to the fields neutral under the hidden SU(3) (vevs and N), plus the 7 x 7 mass matrix of the SU(3) triplets (tensor M3).
F = 0 for all even SU(3)-neutral fields; the F and D equations of the triplets hold at triplets = 0. Units 1/sqrt(alpha').
W_0 = sum of all terms at the vevs, in M_P^3 (canonical fields, coefficients of order one, U = 1/sqrt(alpha') = 1.36e18 GeV), in quadruple precision (fine), error sqrt(V) |v|max; P = |det M3|^(1/3) of the vacuum.
Dilaton: hidden_condense_min.py, one condensate SU(3) level 1; x solves W_0 / P = single(x); no x if |W_0| / P is out of reach.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE table CLASSES.json CLASS OUT.pkl [KW KM KC KD KN]
     ... python FILE scan TABLE.pkl OUT.json SEEDS(a-b) SECONDS K [SETS.jsonl]        solved vacua of many draws of W, before any walk
     ... python FILE seek TABLE.pkl OUT.json SEEDS(a-b) SECONDS K [SETS.jsonl]        vacua with W_0 not zero, any size of the vevs
     ... python FILE generic TABLE.pkl OUT.json SEEDS(a-b) SECONDS K        vacua with every field on, W_0 not zero
     ... python FILE table12 TABLE.pkl WALK.json OUT.json
     ... python FILE exact TABLE.pkl WALK.json OUT.json
     ... python FILE higher TABLE.pkl SCAN.json OUT.json TOP SECONDS [SEEDS]         the vacua of a scan with the terms of the next degrees
     ... python FILE walk TABLE.pkl OUT.json SEED SECONDS K TOP [SETS.jsonl] [SCAN SECONDS]     b565_walk.walk with the triplets of SU(3) in the cost, then terms up to degree TOP
"""

import json
import sys
import time
from collections import Counter
from math import pi
from pathlib import Path

import a2cubed_28_joint_walk as wk
import a2cubed_alist_walk as aw
import a2cubed_b8_walk as bw
import b565_walk as bz
import hidden_condense_min as hm
import numpy as np
import su3_551d_classes as cl
from scipy.optimize import brentq, least_squares
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import lsmr

U3 = (1.36e18 / hm.MP) ** 3


def single(c):
    s, _ = cl.su3(c)
    lab = cl.labels(c, s)
    return lambda k: not lab[c.neutral[k]].any()


def more(km):
    def add(c, x, fill):
        s, _ = cl.su3(c)
        lab = cl.labels(c, s)
        up, dn = ([(k, i) for k, i in c.neutral.items() if tuple(lab[i]) == t] for t in ((1, 0), (-1, 0)))
        assert len(up) == len(dn)
        fill("T3", (up, dn), 1, km)                                      # not called M..: b565_walk reads the M tensors as visible pairs
    return add


def table(source, cls, out, kw=8, km=6, kc=4, kd=3, kn=4):
    bz.W10 = max(10, int(kw))
    bz.table(source, cls, out, kw, km, kc, kd, kn, single, more(int(km)))



class Phys(bz.Phys):
    def numbers(self, v, full=False):
        out = super().numbers(v, full)
        i = self.d["names"].index("T3")
        k = self.d["ten"] == i
        w = self.c1(v)[k]
        m = (np.bincount(self.d["ent"][k], w.real, 49) + 1j * np.bincount(self.d["ent"][k], w.imag, 49)).reshape(7, 7)
        out["T3"] = np.sort(np.linalg.svd(m, compute_uv=False))
        out["P"] = float(np.exp(np.log(np.maximum(out["T3"], 1e-30)).sum() / 3))
        return out


def judge(r, plain=bz.judge):
    c = plain(r)
    c["triplets of SU(3)"] = 0.5 * sum(min(max(0, -11 - float(np.log10(x + 1e-30))), 8) for x in r["T3"])
    return c


def setup(path, k):
    bz.Phys, bz.judge = Phys, judge
    return bz.setup(path, k)


def sharp(m):
    """Coefficients of W made invariant under the unbroken-before-vevs hidden SU(2) to 1e-30: the draw projects in double precision, and the 1e-16 left over puts a floor of
    about 1e-20 under F and W in the classes with a hidden root (14 generators)."""
    n, c = np.asarray(m.x), np.asarray(m.c).astype(np.clongdouble)
    if not m.op:
        return c
    at, r, q, w = {}, [], [], []
    for a, o in enumerate(m.op):
        for t, e in enumerate(n):
            for i in np.flatnonzero(e):
                for j in np.flatnonzero(o[:, i]):
                    y = e.copy()
                    y[i] -= 1
                    y[j] += 1
                    r.append(at.setdefault((a, y.tobytes()), len(at)))
                    q.append(t)
                    w.append(e[i] * o[j, i])
    if not r:
        return c
    r, q, w = np.array(r), np.array(q), np.array(w)
    big = csr_matrix((w.astype(float), (r, q)), shape=(len(at), len(n)))
    for _ in range(4):
        f = np.zeros(len(at), np.clongdouble)
        np.add.at(f, r, w.astype(np.longdouble) * c[q])
        z = np.abs(f).max()
        if z < 1e-31:
            break
        g = (f / z).astype(complex)
        c = c - z * (lsmr(big, g.real, atol=1e-14, btol=1e-14)[0] + 1j * lsmr(big, g.imag, atol=1e-14, btol=1e-14)[0]).astype(np.clongdouble)
    print("    invariance left", float(np.abs(f).max()), flush=True)
    return c


def fine(m, v, k, steps=12, cut=1e-13, coef=None):
    """F = D = 0 once more with 113-bit numbers (np.longdouble on aarch64), steps from the double pseudoinverse: (v, V, W by degree, largest mass scale skipped).
    Fields at zero stay at zero. In double precision W is known only to about 1e-17, which is larger than the W_0 that matters when P is small."""
    assert np.finfo(np.longdouble).nmant > 100
    x = np.asarray(m.x)
    x, c = x[x.sum(1) <= k], np.asarray(m.c if coef is None else coef)[x.sum(1) <= k].astype(np.clongdouble)
    on = np.flatnonzero(np.abs(v) > 1e-9)
    keep = x[:, np.setdiff1d(np.arange(m.n), on)].sum(1)
    x1, c1 = x[keep <= 1], c[keep <= 1]                                  # terms with two fields at zero give nothing to F
    pos = np.array([np.r_[np.repeat(np.arange(m.n), r), np.full(k - r.sum(), m.n)] for r in x1], dtype=int).reshape(-1, k)
    qq, xi, ops = m.Q.astype(np.longdouble), np.asarray(m.xi).astype(np.longdouble), [np.asarray(o).astype(np.longdouble) for o in m.op]
    s = np.sqrt(np.longdouble(0.5))
    y = np.where(np.abs(v) > 1e-9, v, 0).astype(np.clongdouble)

    def res(y):
        e = np.append(y, 1)[pos]
        f = np.zeros(m.n + 1, np.clongdouble)
        for a in range(k):                                               # product without the a-th factor
            np.add.at(f, pos[:, a], c1 * np.delete(e, a, 1).prod(1))
        d = s * ((np.abs(y) ** 2) @ qq - xi)
        o = [np.array([z.real, z.imag]) for z in (y.conj() @ a @ y for a in ops)]
        return np.concatenate([f[:-1].real, f[:-1].imag, d, *o]), e

    best = None
    for _ in range(steps):
        r, e = res(y)
        V = float((r**2).sum())
        if best is None or V < best[1]:
            best = y, V, e
        if V < 1e-58:
            break
        _, j = m.residual(np.r_[y.real, y.imag].astype(float), k)
        n = np.where(np.abs(j) > 1e-60, j, 0)[:, np.r_[on, on + m.n]]
        try:
            a, b, h = np.linalg.svd(n, full_matrices=False)
        except np.linalg.LinAlgError:
            break
        g = b > cut * b[0]
        z = max(np.abs(r).max(), np.longdouble(1e-60))
        dz = (h[g].T @ ((a[:, g].T @ (r / z).astype(float)) / b[g])).astype(np.longdouble) * z
        if np.abs(dz).max() > 0.02:
            break
        y = y.copy()
        y[on] -= dz[: len(on)] + 1j * dz[len(on):]
    y, V, e = best
    t, d = c1 * e.prod(1), x1.sum(1)
    w = {int(q): complex(t[d == q].sum()) for q in np.unique(d)}
    return y, V, w, float(abs(t.sum()))


def lost(x, on, k):
    """Terms made only of the fields ON, and the degree at which they lose a common weight."""
    d = x.sum(1)
    made, out = (x[:, ~on].sum(1) == 0) & (d <= k), None
    for j in range(3, k + 1):
        s = x[made & (d <= j)][:, on].astype(float)
        if len(s):
            w = np.linalg.lstsq(s, np.ones(len(s)), rcond=None)[0]
            if np.abs(s @ w - 1).max() > 1e-8:
                return int(made.sum()), j
    return int(made.sum()), out


def w0(m, v, k=None):
    """W at the vevs (quadruple precision), by degree, and the degree at which the terms made of them lose a common weight."""
    k = k or m.k
    y, V, by, w = fine(m, v, k)
    n, j = lost(np.asarray(m.x), np.abs(v) > 1e-9, k)
    return {"|W| (string units)": w, "error": float(np.sqrt(V) * np.abs(v).max()), "V": V, "moved": float(np.abs(y - v).max()), "by degree": {q: abs(z) for q, z in by.items()}, "terms made of the vevs": n, "common weight lost at degree": j}


def dilaton(w, p):
    """Minimum of S for |W_0| (string units) and P: x = 1/alpha of the string, m_3/2, or why not."""
    r = w * U3 / max(p, 1e-300)
    f = lambda x: np.log(abs(hm.single(x, 1, 3)[0]) / r)  # noqa: E731
    if r <= 0 or f(0.3) < 0 or f(400) > 0:
        return {"W0 / P": r, "x": None}
    x = brentq(f, 0.3, 400)
    return {"W0 / P": r, "x": float(x), "m_3/2 (GeV)": float(hm.single(x, 1, 3)[1] * p)}


def look(p, m, v, seeds=range(100, 105)):
    """W_0 of the vacuum and medians over draws of the masses."""
    w, rows = w0(m, v), []
    for s in seeds:
        p.draw(np.random.default_rng(s))
        rows.append(p.numbers(v))
    med = lambda f: float(np.median([f(r) for r in rows]))  # noqa: E731
    P = med(lambda r: r["P"])
    low = {k: int(np.median([(np.array(r[k]) < 1e-12).sum() for r in rows])) for k in (*p.kinds, "T3")}
    a, b = m.broken(np.where(np.abs(v) > aw.TINY, v, 0))
    return {"W": w, "P": P, "S": dilaton(w["|W| (string units)"], P) if w["|W| (string units)"] > 100 * w["error"] else None, "massless": {k: z for k, z in low.items() if z}, "mu (GeV)": med(lambda r: r["mu"]) * aw.MS, "top weight": med(lambda r: r["top weight"]), "yu": [med(lambda r, i=i: r["yu"][i]) for i in (0, 1, 2)],
            "yd": [med(lambda r, i=i: r["yd"][i]) for i in (0, 1, 2)], "ye": [med(lambda r, i=i: r["ye"][i]) for i in (0, 1, 2)], "forces": med(lambda r: float(np.min(r["forces"]))), "T3": [med(lambda r, i=i: r["T3"][i]) for i in range(7)],
            "generators broken": [a, b], "largest vev": float(np.abs(v).max()), "vevs on": int((np.abs(v) > 1e-9).sum())}


def supports(path, cls):
    out = []
    if path:
        for r in map(json.loads, open(path, encoding="utf8")):
            if r["class"] == cls and "|v|^2" in r:
                out.append((r["on"], np.array(r["|v|^2"]), 6))
    return out


def scan(path, out, seeds, seconds, k, sets=""):
    d, m, p = setup(path, int(k))
    a, b = map(int, seeds.split("-"))
    f = Path(out)
    for seed in range(a, b + 1):
        m.draw(np.random.default_rng(seed))
        rng = np.random.default_rng(seed + 10**6)
        vac, stat = bz.scan(m, p, rng, float(seconds), supports(sets, d["line"]))
        rec = []
        for _, v, _ in vac:
            z = look(p, m, v)
            rec.append(z | {"v": [[float(x.real), float(x.imag)] for x in v]})
        old = json.loads(f.read_text()) if f.exists() else {}
        old[f"class {d['line']}, seed {seed}, degree {m.k}"] = {"scan": stat, "vacua": rec}
        f.write_text(json.dumps(old, separators=(",", ":"), default=float) + "\n")
        for z in rec[:4]:
            print("   ", seed, "W", f"{z['W']['|W| (string units)']:.1e} +- {z['W']['error']:.0e}", "lost", z["W"]["common weight lost at degree"], "P", f"{z['P']:.1e}", "S", z["S"], "massless", z["massless"], "mu", f"{z['mu (GeV)']:.0e}", "top", round(z["top weight"], 2), f"{z['yu'][2]:.1e}", "on", z["vevs on"], "gen", z["generators broken"], flush=True)



def line(z):
    s = z["S"]
    return " ".join([f"cost {z['cost']:.1f}" if "cost" in z else "", f"W {z['W']['|W| (string units)']:.1e} +- {z['W']['error']:.0e}", "lost", str(z["W"]["common weight lost at degree"]), f"P {z['P']:.1e}", f"x {s['x']:.1f} m32 {s['m_3/2 (GeV)']:.1e}" if s and s["x"] else f"no minimum {s}", "massless",
                     str(z["massless"]), f"mu {z['mu (GeV)']:.0e} topw {z['top weight']:.2f}", *(f"{k} " + "/".join(f"{x:.0e}" for x in z[k][::-1]) for k in ("yu", "yd", "ye")), f"forces {z['forces']:.1f} on {z['vevs on']} gen {z['generators broken']} vmax {z['largest vev']:.2f}"])


def lift(m, p, v, top, show=True):
    """The same vacuum with the terms of degree m.k + 1 ... top added one degree at a time."""
    out, k0 = [], m.k
    for j in range(k0 + 1, top + 1):
        m.k = j
        try:
            x, V = wk.project(m, v, j, 80, wk.CUT / 100)
            if V > 1e-30:
                x = m.solve(v, j, None, 300)[0]
                x, V = wk.project(m, x, j, 80, wk.CUT / 100)
        except np.linalg.LinAlgError:
            V = 1.0
        if V > 1e-30 or np.abs(x).max() > 0.6:
            out.append({"degree": j, "V": V, "lost": True})
            if show:
                print("      degree", j, "lost, V", V, flush=True)
            break
        z = look(p, m, x) | {"degree": j, "largest shift": float(np.abs(np.abs(x) - np.abs(v)).max()), "v": [[float(a.real), float(a.imag)] for a in x]}
        out.append(z)
        if show:
            print("      degree", j, "shift", f"{z['largest shift']:.1e}", line(z), flush=True)
        v = x
    m.k = k0
    return out


def seek(path, out, seeds, seconds, k, sets=""):
    """Vacua with W_0 not zero, whatever the size of the vevs: starts with |v| from 1e-3 to 1 (random, or the sets), full W of degree K from the first step.
    Counts every solution of F = D = 0 by (common weight lost, W_0 beyond 100 errors, largest vev) and keeps those with W_0."""
    d, m, p = setup(path, int(k))
    a, b = map(int, seeds.split("-"))
    sup, f = supports(sets, d["line"]), Path(out)
    for seed in range(a, b + 1):
        m.draw(np.random.default_rng(seed))
        rng, t0, tab, rec = np.random.default_rng(seed + 10**6), time.time(), Counter(), []
        while time.time() - t0 < float(seconds):
            tab["starts"] += 1
            on, big = None, rng.choice([0.1, 0.3, 0.6])
            if sup and rng.random() < 0.6:
                on = sup[rng.integers(len(sup))][0]
            size = big * np.exp(rng.choice([0.3, 1, 2]) * rng.normal(size=m.n))
            v = np.minimum(size, 1.2) * np.exp(2j * pi * rng.random(m.n))
            if on:
                v[np.setdiff1d(np.arange(m.n), on)] = 0
            try:
                v = m.solve(v, m.k, on, 300)[0]
                v, V = wk.project(m, v, m.k, 60, wk.CUT / 100)
            except np.linalg.LinAlgError:
                continue
            if V > 1e-30 or np.linalg.matrix_rank(m.Q[np.abs(v) > aw.TINY], 1e-6) < m.Q.shape[1]:
                tab["no vacuum"] += 1
                continue
            w, top = w0(m, v), float(np.abs(v).max())
            yes = w["V"] < 1e-40 and w["|W| (string units)"] > 100 * w["error"] and w["|W| (string units)"] > 1e-28
            tab[f"weight {'lost' if w['common weight lost at degree'] else 'kept'}, W0 {'not zero' if yes else 'zero'}, vevs {'up to 0.3' if top < 0.3 else '0.3 to 0.6' if top < 0.6 else 'above 0.6'}"] += 1
            if yes:
                z = look(p, m, v)
                rec.append(z | {"v": [[float(x.real), float(x.imag)] for x in v]})
        print("  class", d["line"], "seed", seed, "degree", m.k, dict(tab), flush=True)
        for z in sorted(rec, key=lambda z: z["largest vev"])[:5]:
            print("     ", line(z), flush=True)
        old = json.loads(f.read_text()) if f.exists() else {}
        old[f"class {d['line']}, seed {seed}, degree {m.k}"] = {"count": dict(tab), "vacua": rec}
        f.write_text(json.dumps(old, separators=(",", ":"), default=float) + "\n")


class Log:
    """Vacua with every field of ON at a finite value, unknowns x = log v. Equations: sum_t n_ti T_t = 0 for the fields of ON (T_t = terms of W) and sum of the terms linear in i
    for every other field i, each divided by the sum of the sizes of its terms, so that small vevs are no solution; plus D = 0.
    If the exponents have a common weight, W_0 = sum_t T_t = 0 follows; if not, W_0 != 0 is allowed."""

    def __init__(self, m, k, on=None):
        n = np.asarray(m.x)
        self.on = on = np.arange(m.n) if on is None else np.asarray(on)
        off = np.setdiff1d(np.arange(m.n), on)
        ok = (n.sum(1) <= k) & (n[:, off].sum(1) <= 1)
        n = n[ok].astype(float)
        self.m, self.k, self.n, self.c = m, k, n[:, on], np.asarray(m.c)[ok]
        e = np.vstack([np.where(n[:, off].sum(1) > 0, 0, 1) * n[:, on].T, n[:, off].T])
        self.e = e[e.any(1)]
        self.lonely = int((np.count_nonzero(self.e, axis=1) == 1).sum())  # equations with one term: no solution
        self.q, self.op = m.Q[on], [np.asarray(o)[np.ix_(on, on)] for o in m.op]

    def parts(self, z):
        m, h = self.m, len(self.on)
        x = z[:h] + 1j * z[h:]
        e = np.log(self.c) + self.n @ x
        t = np.exp(e - e.real.max())
        a = np.abs(t)
        num, den = self.e @ t, np.maximum(self.e @ a, 1e-300)
        r = num / den
        jx = (self.e * t) @ self.n / den[:, None]                        # d num / d x
        jr = -r[:, None] * ((self.e * a) @ self.n / den[:, None])        # d den / d Re x
        a1, a2 = jx + jr, 1j * jx
        y = np.exp(2 * x.real)
        w = 1 / np.abs(m.xi).max()
        rows, jac = [r.real, r.imag, 3 * w * (y @ self.q - m.xi)], [np.c_[a1.real, a2.real], np.c_[a1.imag, a2.imag], np.c_[6 * w * (y[:, None] * self.q).T, np.zeros((self.q.shape[1], h))]]
        v = np.exp(x)
        for o in self.op:
            q, u, b = v.conj() @ o @ v, v.conj() * (o @ v), (v.conj() @ o) * v
            j1, j2 = u + b, 1j * (b - u)
            rows.append(w * np.array([q.real, q.imag]))
            jac.append(w * np.array([np.r_[j1.real, j2.real], np.r_[j1.imag, j2.imag]]))
        return np.concatenate(rows), np.vstack(jac)

    def solve(self, x, nfev=200):
        h = len(self.on)
        o = least_squares(lambda z: self.parts(z)[0], np.r_[x.real, x.imag], lambda z: self.parts(z)[1], method="trf", x_scale=1.0, max_nfev=nfev, ftol=1e-13, xtol=1e-13, gtol=1e-14)
        v = np.zeros(self.m.n, complex)
        v[self.on] = np.exp(np.minimum(o.x[:h], 5) + 1j * o.x[h:])
        return v, 2 * o.cost


def generic(path, out, seeds, seconds, k, sets=""):
    """Vacua with every even SU(3)-neutral field on, or those of a set (class Log), then checked and refined with the plain equations in quadruple precision."""
    d, m, p = setup(path, int(k))
    a, b = map(int, seeds.split("-"))
    f, sup = Path(out), supports(sets, d["line"])
    for seed in range(a, b + 1):
        m.draw(np.random.default_rng(seed))
        qs = [Log(m, m.k), *(Log(m, m.k, s[0]) for s in sup)]
        good = [q for q in qs if not q.lonely and lost(q.n.astype(int), np.ones(len(q.on), bool), m.k)[1]]
        rng, t0, tab, rec = np.random.default_rng(seed + 10**6), time.time(), Counter(), []
        tab["supports, usable"] = f"{len(qs)}, {len(good)}"
        while good and time.time() - t0 < float(seconds):
            q = good[0] if rng.random() < 0.5 else good[rng.integers(len(good))]
            y = bw.flat_point(q.q, m.xi, rng.choice([0.01, 0.05, 0.3]) * np.exp(rng.choice([1, 2, 3]) * rng.normal(size=len(q.on))))
            if y is None:
                tab["no D = 0 start"] += 1
                continue
            tab["starts"] += 1
            v, c = q.solve(np.log(np.sqrt(np.maximum(y, 1e-12))) + 2j * pi * rng.random(len(q.on)))
            if c > 1e-22:
                tab["no solution"] += 1
                continue
            if np.abs(v[q.on]).min() < 1e-9:
                tab["a vev below 1e-9"] += 1
                continue
            w, top = w0(m, v), float(np.abs(v).max())
            yes = w["V"] < 1e-40 and w["|W| (string units)"] > 100 * w["error"]
            tab[f"W0 {'not zero' if yes else 'not decided'}, vevs {'up to 0.3' if top < 0.3 else '0.3 to 0.6' if top < 0.6 else 'above 0.6'}"] += 1
            if yes:
                rec.append(look(p, m, v) | {"v": [[float(z.real), float(z.imag)] for z in v]})
        print("  class", d["line"], "seed", seed, "degree", m.k, dict(tab), "largest vevs", sorted(round(z["largest vev"], 2) for z in rec), flush=True)
        for z in sorted(rec, key=lambda z: z["largest vev"])[:3]:
            print("     ", line(z), "V", f"{z['W']['V']:.0e}", flush=True)
        old = json.loads(f.read_text()) if f.exists() else {}
        old[f"class {d['line']}, seed {seed}, degree {m.k}"] = {"count": dict(tab), "vacua": rec}
        f.write_text(json.dumps(old, separators=(",", ":"), default=float) + "\n")


def higher(path, source, out, top, seconds, seeds=""):
    """The vacua of a scan with the terms of the next degrees up to TOP: the best first (massless pairs, SU(3) triplets, top), as many as fit in SECONDS."""
    d, m, p = setup(path, 7)
    big, f, t0, todo = aw.Pot(d, int(top)), Path(out), time.time(), []
    a, b = map(int, seeds.split("-")) if seeds else (0, 10**9)
    for name, r in json.loads(Path(source).read_text()).items():
        if name.startswith(f"class {d['line']},") and a <= int(name.split("seed ")[1].split(",")[0]) <= b:
            todo += [(sum(z["massless"].values()) + 2 * z["massless"].get("T3", 0) + 2 * (z["top weight"] < 0.9), name, i, z) for i, z in enumerate(r["vacua"])]
    todo.sort(key=lambda z: z[0])
    old = json.loads(f.read_text()) if f.exists() else {}
    for bad, name, i, z in todo:
        if time.time() - t0 > float(seconds):
            break
        seed, k = int(name.split("seed ")[1].split(",")[0]), int(name.split("degree ")[1])
        big.draw(np.random.default_rng(seed))
        big.k = k
        v = np.array([complex(*q) for q in z["v"]])
        r = lift(big, p, v, int(top), False)
        old[f"{name}, vacuum {i}"] = r
        print("  ", name, i, "badness", bad, "vevs", z["vevs on"], "->", r[-1]["degree"], "lost" if r[-1].get("lost") else line(r[-1]), flush=True)
    f.write_text(json.dumps(old, separators=(",", ":"), default=float) + "\n")


def table12(path, source, out):
    """Points 2 to 13 of b565_walk.points for the walked vacua, at the degree of the walk and at the last degree where they are still solved: 12 new draws of masses and Yukawas."""
    d, m, p = setup(path, 7)
    f = Path(out)
    old = json.loads(f.read_text()) if f.exists() else {}
    for name, r in json.loads(Path(source).read_text()).items():
        if not name.startswith(f"class {d['line']},"):
            continue
        for i, z in enumerate(r["vacua"]):
            m.draw(np.random.default_rng(0))
            last = [y for y in z["higher"] if not y.get("lost")]
            for y in [z, *last[-1:]]:
                rows = bz.rows_of(p, np.array([complex(*a) for a in y["v"]]))
                q = np.array([a["points"] for a in rows])
                med = lambda g, rows=rows: float(f"{np.median([g(a) for a in rows]):.2g}")  # noqa: E731
                old[f"{name}, vacuum {i}, at degree {y['degree']}"] = e = {"median of points 2 to 13": np.median(q, 0).tolist(), "fraction that pass": (q == 2).mean(0).round(2).tolist(), "mu (GeV)": med(lambda a: a["mu"] * aw.MS), "top weight": med(lambda a: a["top weight"]), "forces": med(lambda a: np.min(a["forces"])),
                    "log10 m_S for dim 5": med(lambda a: 10 + a["p5, p6"][0] / 2), "log10 dim 6 over limit": med(lambda a: a["p5, p6"][1]), "y_t": med(lambda a: a["yu"][2]), "charm/top": med(lambda a: a["yu"][1] / a["yu"][2]), "up/top": med(lambda a: a["yu"][0] / a["yu"][2]),
                    "bottom/top": med(lambda a: a["yd"][2] / a["yu"][2]), "tau/bottom": med(lambda a: a["ye"][2] / a["yd"][2]), "nu3 eV": med(lambda a: a["neutrinos, eV"][2]), "Dirac eV": med(lambda a: a["Dirac, eV"]), "massless": y["massless"], "|W_0|": y["W"]["|W| (string units)"], "P": y["P"]}
                print("  ", name, i, "degree", y["degree"], [int(a) for a in e["median of points 2 to 13"]], "pass", sum(a == 2 for a in e["median of points 2 to 13"]), {k: a for k, a in e.items() if k[:3] not in ("med", "fra")}, flush=True)
    f.write_text(json.dumps(old, separators=(",", ":"), default=float) + "\n")


def exact(path, source, out):
    """W_0 of the walked vacua once more, with coefficients that are invariant to 1e-30 and smaller cuts of the pseudoinverse; and the sizes of the terms made of the vevs."""
    d, m, p = setup(path, 11)
    f = Path(out)
    old = json.loads(f.read_text()) if f.exists() else {}
    for name, r in json.loads(Path(source).read_text()).items():
        if not name.startswith(f"class {d['line']},"):
            continue
        m.draw(np.random.default_rng(int(name.split("seed ")[1].split(",")[0])))
        m.c = sharp(m)                                                   # the double steps read it as complex below
        c = m.c
        for i, z in enumerate(r["vacua"]):
            y = [z, *(q for q in z["higher"] if not q.get("lost"))][-1]
            v, k = np.array([complex(*a) for a in y["v"]]), y["degree"]
            best = None
            for cut in (1e-9, 1e-11, 1e-13, 1e-15, 1e-17):
                m.c = c.astype(complex)
                e = fine(m, v, k, 25, cut, coef=c)
                if best is None or e[1] < best[1]:
                    best = e
            u, V, by, w = best
            made, j = lost(np.asarray(m.x), np.abs(u) > 1e-9, k)
            m.k = k
            q = look(p, m, np.where(np.abs(u) > 1e-9, u, 0).astype(complex))
            m.k = 11
            old[f"{name}, vacuum {i}, at degree {k}"] = e = {"|W_0|": w, "error": float(np.sqrt(V) * np.abs(v).max()), "V": V, "moved": float(np.abs(u - v).max()), "by degree": {a: abs(b) for a, b in by.items()}, "common weight lost at degree": j, "terms made of the vevs": made, "P": y["P"], "massless before": y["massless"],
                                                               "after": {b: q[b] for b in ("massless", "P", "mu (GeV)", "top weight", "forces", "vevs on", "generators broken")}, "v": [[float(a.real), float(a.imag)] for a in u]}
            print("  ", name, i, "degree", k, "W0", f"{w:.1e} +- {e['error']:.0e}", "moved", f"{e['moved']:.0e}", "lost", j, {a: f"{b:.0e}" for a, b in e["by degree"].items()}, "massless before", y["massless"], "after", q["massless"], "P", f"{y['P']:.1e} -> {q['P']:.1e}", "vevs", y["vevs on"], "->", q["vevs on"], "top", round(q["top weight"], 2), flush=True)
    f.write_text(json.dumps(old, separators=(",", ":"), default=float) + "\n")


def walk(path, out, seed, seconds, k, top, sets="", first=60):
    """One draw of W: scan, walk at degree K, then the terms up to degree TOP."""
    d, m, p = setup(path, int(k))
    seconds, f = float(seconds), Path(out)
    m.draw(np.random.default_rng(int(seed)))                             # the draw goes degree by degree: the same low coefficients for any K
    rng = np.random.default_rng(int(seed) + 10**6)
    vac, stat = bz.scan(m, p, rng, float(first), supports(sets, d["line"]))
    if not vac:
        return
    ends = [aw.walk(m, p, z[1], seconds / 8, rng, show=False) for z in vac[:4]]
    ends.sort(key=lambda z: z[0])
    c, v, _ = aw.walk(m, p, ends[0][1], seconds / 2, rng, show=False)
    big, res = aw.Pot(d, int(top)), []
    big.draw(np.random.default_rng(int(seed)))
    assert (np.abs(big.f(v, m.k)[0] - m.f(v, m.k)[0])).max() < 1e-12
    big.k = m.k
    for cost, x in [(c, v), *((e[0], e[1]) for e in ends[1:3])]:
        z = look(p, m, x) | {"cost": cost, "degree": m.k, "v": [[float(a.real), float(a.imag)] for a in x]}
        print("  class", d["line"], "seed", seed, "degree", m.k, line(z), flush=True)
        z["higher"] = lift(big, p, x, int(top))
        res.append(z)
    old = json.loads(f.read_text()) if f.exists() else {}
    old[f"class {d['line']}, seed {seed}, degree {k}"] = {"scan": stat, "vacua": res}
    f.write_text(json.dumps(old, separators=(",", ":"), default=float) + "\n")


if __name__ == "__main__":
    {"table": table, "scan": scan, "walk": walk, "higher": higher, "seek": seek, "generic": generic, "table12": table12, "exact": exact}[sys.argv[1]](*sys.argv[2:])
    _ = pi, bw

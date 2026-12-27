# ruff: noqa: E402, E501, I001
r"""Zeros of F and D of M15 with everything calculated to degree 7, moved along their flat directions to where the series of W is under control (task m15-exact).

rho       the growth of the series does not depend on the largest vev but on the products of vevs without any charge: rho = min over the shifts s that leave all products of W alike of max_j g_st Lambda |v_j| e^(q_j s).
          A linear programme; its dual is the neutral product with the largest geometric mean, over all degrees.  A term with k more fields is smaller by rho^k at least.
control   steps in the tangent space of the zeros that lower rho (one linear programme in the step, s and rho together), Newton after each step
Run: python FILE LABELS.pkl FIELDS.pkl CACHE.json DEGREE SEED OUT.json [SECONDS]
"""

import json
import sys
import time
from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement, product
from math import factorial

import m15_exact as mx  # before controlled_sets_zero, which puts an empty table in the place of the exact coefficients
import controlled_sets_zero as cz
import m1_m4_vacuum as mv
import numpy as np
from scipy.optimize import linprog

ZEROS = mx.mc.rx.DATA / "relations4_full.json"


def scaled(p):
    """D of the hidden generators over the sum of its moduli, as the F are, and Newton that accepts a null step (as in m15_window_branch.py)."""
    g = np.array(p.g)

    def every(y):
        n = len(y) // 2
        f, j = type(p).every(p, y)
        x = np.exp(y[:n])
        m = np.array([x @ np.abs(e) @ x for e in g]) * 30
        dm = np.array([x * (np.abs(e) @ x) + (x @ np.abs(e)) * x for e in g]) * 30
        for b in (2 * p.ne + len(p.d0), 2 * p.ne + len(p.d0) + len(g)):
            v = f[b : b + len(g)] / m
            j[b : b + len(g)] = j[b : b + len(g)] / m[:, None] - np.c_[v[:, None] * dm / m[:, None], 0 * dm]
            f[b : b + len(g)] = v
        return f, j

    def newton(y, steps=60):
        for _ in range(steps):
            f, j = every(y)
            if np.abs(f).max() < 1e-13:
                return y
            d = np.linalg.lstsq(j, -f, rcond=1e-9)[0]
            m = np.abs(d).max()
            if not np.isfinite(m):
                return None
            y = y + d * min(1, 0.7 / max(m, 1e-300))
            if m < 1e-10:
                return y if np.abs(every(y)[0]).max() < 1e-7 else None
        return None

    p.every, p.newton = every, newton
    return p


def null(p, y):
    _, s, w = np.linalg.svd(p.every(y)[1])
    return w[int((s > 1e-9 * s[0]).sum()) :].T


class Rho:
    def __init__(self, p):
        m = p.ct.m
        x = np.array(m.x[p.t.on], float)[:, np.array(m.mod) == 0]
        self.a = np.linalg.svd(x, full_matrices=False)[0][:, : np.linalg.matrix_rank(x)]   # charges of the vevs, a basis
        self.g, self.n = float(np.log(mv.GST * mv.LAM)), p.t.n

    def __call__(self, l):
        """(log rho, exponents of the strongest neutral product, sum 1)."""
        n, k = self.a.shape
        s = linprog(np.r_[np.zeros(k), 1], A_ub=np.c_[self.a, -np.ones(n)], b_ub=-(l + self.g), bounds=[(None, None)] * (k + 1), method="highs")
        self.even = -(l + self.g) - self.a @ s.x[:k]                       # costs -log of the vevs after the shift: all at least -log rho
        return float(s.fun), -s.ineqlin.marginals

    def step(self, l, nul, width, low, roof, slack=0.0):
        n, k = self.a.shape
        q = nul.shape[1]
        z = np.zeros((n, 1))
        rows = [np.c_[nul[:n], self.a, z - 1], np.c_[-nul[:n], np.zeros((n, k)), z], np.c_[nul[:n], np.zeros((n, k)), z]]
        rhs = [-(l + self.g), np.maximum(l - low, 0), np.maximum(roof - l, 0)]
        for sg in (1, -1):
            rows.append(np.c_[sg * nul, np.zeros((2 * n, k + 1))])
            rhs.append(np.full(2 * n, width))
        s = linprog(np.r_[np.zeros(q + k), 1], A_ub=np.vstack(rows), b_ub=np.concatenate(rhs), bounds=[(None, None)] * (q + k + 1), method="highs")
        return None if s.x is None else nul @ s.x[:q]


def control(p, y, seconds=300, width=0.6, low=np.log(1e-12), roof=np.log(0.6), goal=-9.0):
    """Zeros with smaller and smaller rho: [(log rho, y)]."""
    r, t0, n = Rho(p), time.time(), p.t.n
    now, path = r(y[:n])[0], []
    while time.time() - t0 < seconds and width > 1e-3 and now > goal:
        d = r.step(y[:n], null(p, y), width, low, roof)
        z = None if d is None else p.newton(y + d)
        if z is not None and (v := r(z[:n])[0]) < now - 1e-4:
            y, now, width = z, v, min(1.0, 1.4 * width)
            path.append((now, y))
        else:
            width /= 2
    return now, y, path


def variants(p, f):
    """All products with the multiplets of F: one field that has an equation, the others vevs, allowed and with a hidden invariant."""
    c, on, off = p.t.c, set(p.t.on), set(p.rows)
    ids = Counter(c.comp[j][0] for j in f)
    pick = lambda i, s: [c.at[i, h] for h in range(len(c.d["mult"][i]["high"])) if c.at[i, h] in s]  # noqa: E731
    out = []
    for i in ids:
        for x in pick(i, off):
            for rest in product(*(combinations_with_replacement(pick(k, on), n - (k == i)) for k, n in ids.items())):
                g = [x, *(j for r in rest for j in r)]
                if not c.hidden[g].sum(0).any() and c.allowed(g) and (v := c.vector(g)) is not None and np.abs(v).max(initial=0) > 1e-9:
                    out.append((g, v))
    return out


def add(p, terms, seed=1):
    """Terms [(field of the equation, exponents)] of any degree above the listed one put into P with whole hidden invariants, coefficients drawn as in m1_m4_vacuum: number of new terms."""
    c, n = p.t.c, p.t.n
    have = {(int(r), tuple(e.astype(int).tolist())) for r, e in zip(p.r, p.e, strict=True)}
    k, r, e, w, cc = [], [], [], [], []
    for f, x in terms:
        if (p.rows.index(c.name.index(f)), tuple(x)) in have:
            continue
        fl = [c.name.index(f), *(p.t.on[a] for a in np.repeat(np.arange(n), np.array(x, int)))]
        vs = variants(p, fl)
        ids = sorted(c.comp[j][0] for j in fl)
        rng = np.random.default_rng([seed, *ids])
        d = len(vs[0][1])
        a = rng.normal(size=d) + 1j * rng.normal(size=d)
        sym = [np.prod([float(factorial(z)) for z in Counter(g).values()]) for g, _ in vs]
        a = a / max(abs(np.dot(v, a)) * s for (_, v), s in zip(vs, sym, strict=True)) * (mv.GST * mv.LAM) ** (len(fl) - 3)
        for g, v in vs:
            ex = np.bincount([p.t.on.index(j) for j in g[1:]], minlength=n)
            key = p.rows.index(g[0]), tuple(ex.tolist())
            if key not in have:
                have.add(key)
                k.append(len(fl))
                r.append(key[0])
                e.append(ex)
                w.append(complex(np.dot(v, a)))
                cc.append([(complex(z), Fraction(float(u)).limit_denominator(20736)) for z, u in zip(a, v, strict=True) if u])
    if k:
        p.k, p.r, p.e = np.r_[p.k, k], np.r_[p.r, r], np.vstack([p.e, np.array(e, float)])
        p.val, p.w, p.known = np.r_[p.val, w], np.ones(len(p.k)), np.r_[p.known, np.zeros(len(k), bool)]
        p.c = [*p.c, *cc]
        p.f = [p.rows[i] for i in p.r]
        p.sum_ = None
    return len(k)


def renew(p, b, y, near=2.5, seed=1, record=None):
    """The largest terms of any degree at the sizes of Y that are not listed and come within e^NEAR of the largest one of their equation: put in; number."""
    r = Rho(p)
    r(y[: p.t.n])
    cost, new = np.maximum(r.even, 1e-3), []                                # neutral products keep their size: the same order inside every equation
    for i, j in enumerate(p.rows):
        f = p.t.c.name[j]
        s = p.r == i
        es = p.e[s].astype(int)
        u, cuts = (es @ cost).min(), []
        for _ in range(3):
            r = b.least(f, cost, cuts)
            if r is None or r[0] > u + near:
                break
            cuts.append(r[1])
            if not (es == np.array(r[1])).all(1).any():
                new.append((f, r[1]))
    if record is not None:
        record += new
    return add(p, new, seed)


def load(p, i):
    o = json.loads(ZEROS.read_text())[i]
    v = dict(zip(o["on"], o["tuned"]["vevs"], strict=True))
    return np.array([v[p.t.c.name[j]] for j in p.t.on]).T.ravel()


def main(labels, fields, cache, top, seed, out, seconds="300"):
    t0 = time.time()
    p = scaled(mx.problem(labels, fields, cache, int(top), int(seed)))
    r, n, nm = Rho(p), p.t.n, [p.t.c.name[j] for j in p.t.on]
    print("terms", len(p.k), "known", int(p.known.sum()), f"misfit {p.worst:.3f}", flush=True)
    res = []
    for i in range(5):
        y0 = load(p, i)
        a, e = r(y0[:n])
        print("ABCDE"[i], "stored: rho", round(float(np.exp(a)), 3), {nm[j]: round(float(e[j]), 2) for j in np.flatnonzero(e > 1e-6)}, flush=True)
        y = p.newton(y0)
        if y is None:
            ok, c, y = cz.start(p, 0.6, 0, 500, y0)
            y = p.newton(y)
        if y is None:
            print("  no zero near it", flush=True)
            continue
        print("  solved again: rho", round(float(np.exp(r(y[:n])[0])), 3), "largest change of a vev", round(float(np.exp(np.abs(y - y0)[:n].max())), 2), flush=True)
        now, z, path = control(p, y, float(seconds))
        x = np.exp(z[:n])
        print("  moved: rho", f"{np.exp(now):.3g}", len(path), "largest vev", round(float(x.max()), 3), {nm[j]: float(f"{x[j]:.1e}") for j in np.argsort(-x)}, f"{time.time() - t0:.0f} s", flush=True)
        res.append({"point": "ABCDE"[i], "rho": float(np.exp(now)), "vevs": {nm[j]: [float(z[j]), float(z[n + j])] for j in range(n)}, "path": [round(float(np.exp(q[0])), 4) for q in path]})
        json.dump(res, open(out, "w"), indent=0)


if __name__ == "__main__":
    main(*sys.argv[1:])

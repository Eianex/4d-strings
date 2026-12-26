# ruff: noqa: E501
"""One F = D = 0 point of e62f_set_full.py: smaller |x| along the solutions, then many digits (task e62f-set).

The Clebsch factors are whole numbers and the random coefficients are taken as exact, so F and D are evaluated with 90 digits; correction with a double precision pseudoinverse.
Then: every matrix of matter fields to 8 vevs with 90 digits, ranks counted there; broken generators; least order of L H_u N.
Run: python FILE LABELS.pkl TERMS.pkl CHAR DEGREE SETS.jsonl XI STARTS SECONDS SEED OUT.jsonl AMP.pkl RULE.json
"""

import json
import sys
import time

import goldstone as gs
import mpmath as mp
import numpy as np
from e62f_set_full import Full
from e62f_set_rules import Half, guard, memory
from e62f_set_search import Problem

mp.mp.dps = 90


def smaller(full, on, x, rng, end):
    """Random steps along F = 0 that lower the largest |x| at D = 0."""
    a = full.p.a[:, on]
    size = lambda y: float(np.log(np.sum(np.abs(y) ** 16)) / 16)  # noqa: E731
    z, y = np.log(x[on]), full.flat(x, 300)
    now, step, fail = size(y), 0.3, 0
    while time.time() < end and step > 1e-3 and fail < 80:
        _, j = full.shifted(*full.now, z)
        _, sv, vh = np.linalg.svd(np.vstack([j, a]), full_matrices=True)
        null = vh[int((sv > 1e-9 * sv[0]).sum()) :].conj()
        w = null.T @ (rng.normal(size=(len(null), 2)) @ (1, 1j))
        u = z + step * w / np.abs(w).max()
        for _ in range(12):
            f, j = full.shifted(*full.now, u)
            if np.abs(f).max() < 1e-13 or not np.isfinite(f).all():
                break
            u = u - np.linalg.lstsq(j, f, rcond=1e-11)[0]
        if np.isfinite(f).all() and np.abs(f).max() < 1e-11 and np.abs(u - z).max() < 2:
            v = np.zeros(full.n, complex)
            v[on] = np.exp(u)
            v = full.flat(v, 300)
            if np.isfinite(v).all() and size(v) < now and np.abs(full.moment(v)).max() < 1e-10:
                z, y, now, step, fail = u, v, size(v), step * 1.5, 0
                continue
        step, fail = step * 0.85, fail + 1
    return y, len(null)


class Many:
    """F, D and couplings with 90 digits."""

    def __init__(self, full):
        self.full, self.c = full, full.c
        self.co = [self.coef([full.c.v[i] for i in np.repeat(np.arange(full.n), e)]) for e in full.ex]
        # exact charges are needed for D: whole-number rows that span the charges
        self.rows, self.goal = charges(full)

    def coef(self, f):
        c, ids = self.c, tuple(sorted(self.c.comp[j][0] for j in f))
        t = c.vector(f, True)
        if t is None:
            return mp.mpf(0)
        self.full.coef(f)
        return mp.fsum(mp.mpf(float(a)) * mp.mpf(float(b)) for a, b in zip(self.full.r[ids], t[0], strict=True) if b) / t[1]

    def f(self, x):
        g = [mp.mpc(0)] * self.full.n
        for co, e in zip(self.co, self.full.ex, strict=True):
            k = np.flatnonzero(e)
            off = [i for i in k if x[i] == 0]
            if len(off) > 1 or off and e[off[0]] > 1 or not co:
                continue
            for a in off or k:
                w = co * int(e[a])
                for b in k:
                    w *= x[b] ** int(e[b] - (a == b))
                g[a] += w
        return g

    def d(self, x):
        s = [abs(a) ** 2 for a in x]
        out = [mp.fsum(mp.mpf(int(q)) * b for q, b in zip(r, s, strict=True) if q) - t for r, t in zip(self.rows, self.goal, strict=True)]
        for e in self.full.roots:
            z = mp.fsum(mp.mpf(float(e[a, b])) * mp.conj(x[a]) * x[b] for a, b in zip(*np.nonzero(e), strict=True))
            out += [2 * mp.re(z), 2 * mp.im(z)]
        return out


def charges(full):
    """Independent whole-number combinations of the charges of the vevs and their Fayet-Iliopoulos numbers."""
    p, c = full.p, full.c
    q = c.p[c.v].astype(np.int64)
    rows, goal, base = [], [], np.zeros((0, p.n))
    sol = np.linalg.lstsq(p.a.T, q.astype(float), rcond=1e-10)
    assert np.abs(p.a.T @ sol[0] - q).max() < 1e-8  # every column is a combination of the rows of p.a
    for j in range(q.shape[1]):
        b = np.vstack([base, q[:, j].astype(float)])
        if np.linalg.matrix_rank(b, tol=1e-6) > len(base):
            base = b
            rows.append(q[:, j])
            goal.append(mp.mpf(float(sol[0][:, j] @ full.t)))
    assert len(rows) == p.full
    return rows, goal


def refine(m, x):
    """Chord Newton for F = 0 and D = 0 with 90 digits."""
    full = m.full
    n = full.n
    act = np.flatnonzero(np.abs(x) > 0)
    h = np.zeros((n, n), complex)
    for co, e in zip(full.co, full.ex, strict=True):
        k = np.flatnonzero(e)
        for a in k:
            e1 = e.copy()
            e1[a] -= 1
            for b in np.flatnonzero(e1):
                e2 = e1.copy()
                e2[b] -= 1
                h[a, b] += co * e[a] * e1[b] * np.prod(np.where(e2 > 0, x**e2, 1))
    h = h[:, act]
    rows = np.array([r[act] for r in m.rows], float)
    xa = x[act]
    dr = [np.hstack([2 * rows * xa.real, 2 * rows * xa.imag])]
    for e in full.roots:
        r = e[np.ix_(act, act)]
        lin, con = xa.conj() @ r, r @ xa  # d z = lin . dx + con . conj(dx)
        dr.append(np.array([np.r_[2 * (lin + con).real, 2 * (-lin + con).imag], np.r_[2 * (lin + con).imag, 2 * (lin - con).real]]))
    jac = np.vstack([np.hstack([h.real, -h.imag]), np.hstack([h.imag, h.real]), *dr])
    sc = np.maximum(np.r_[np.abs(xa), np.abs(xa)], 1e-6)
    js = jac * sc
    nr = np.maximum(np.abs(js).max(1), 1e-200)
    pin = np.linalg.pinv(js / nr[:, None], rcond=1e-9)
    y = [mp.mpc(complex(a)) for a in x]
    hist = []
    for _ in range(60):
        g, d = m.f(y), m.d(y)
        v = mp.fsum(abs(a) ** 2 for a in g) + mp.fsum(a * a for a in d)
        hist.append(float(mp.log10(v)) if v else -999.0)
        if v < mp.mpf(10) ** -130:
            break
        r = [mp.re(a) for a in g] + [mp.im(a) for a in g] + d
        big = max(abs(a) for a in r)
        rr = np.array([float(a / big) for a in r]) / nr
        st = -(pin @ rr) * sc
        for i, a in enumerate(act):
            y[a] += big * mp.mpc(st[i], st[i + len(act)])
    return y, v, hist


def matrices(m, p, y, half):
    c, on = p.c, np.array([a != 0 for a in y])
    out = {}
    for k, z in {**p.blocks, **p.yuk}.items():
        a = np.full(tuple(map(len, z)), mp.mpc(0), object)
        for i in np.ndindex(a.shape):
            f = tuple(b[j] for b, j in zip(z, i, strict=True))
            if sum(c.phase[j] for j in f) % 3:
                continue
            for n in range(9):
                r = c.terms(f, n)
                r = half.keep(half.sign(f, r[0]), r) if len(r) else r
                for q in r[on[r].all(1)] if n else r:
                    w = m.coef([*f, *(c.v[j] for j in q)])
                    for j in q:
                        w *= y[j]
                    a[i] += w
        out[k] = a
    return out


def sv(a):
    a = mp.matrix(a.tolist())
    if a.rows < a.cols:
        a = a.T
    return [mp.nstr(s, 5) for s in mp.svd_c(a, compute_uv=False)]


def report(p, y, m):
    r = {k: sv(m[k]) for k in ("L0", "Q", "d1", "d0", "e1", "HL")}
    u, _, v = mp.svd_c(mp.matrix(m["HL"].tolist()))
    hu, hd = [mp.conj(u[i, 2]) for i in range(3)], [mp.conj(v[2, i]) for i in range(3)]
    r["H_u"], r["H_d"] = [mp.nstr(abs(a), 5) for a in hu], [mp.nstr(abs(a), 5) for a in hd]
    r["up"], r["down"] = sv(m["up"] @ np.array(hu, object)), sv(m["down"] @ np.array(hd, object))
    g = np.array([y[i] for i in p.part], object)
    n = mp.fsum(abs(a) ** 2 for a in g)
    lep = m["lep"] @ np.array(hd, object)
    gc = np.array([mp.conj(a) for a in g], object)
    lep = lep - (np.outer(g, gc @ lep) if gs.old() else np.outer(gc, g @ lep)) / n        # goldstone.py
    r["leptons with the extra e"] = sv(np.vstack([lep, m["e0"]]))
    return r


def broken(full, x):
    """(independent broken hidden root vectors and Cartan charges, all of them): rank of the vectors T x on all hidden components."""
    z = np.zeros(len(full.every[0]), complex)
    z[full.place] = x
    t = [e @ z for e in full.every] + [e.T @ z for e in full.every]
    c = full.c
    q = np.zeros((len(full.p.a), len(z)), complex)
    q[:, full.place] = full.p.a * x
    a = np.vstack([np.array(t), q])
    a /= np.abs(a).max(1, keepdims=True)
    assert len(c.v) == full.n
    return int(np.linalg.matrix_rank(a, tol=1e-8)), len(a)


def neutrino(p, on, half):
    """Least number of vevs k of L H_u N: {N: k} over the light rows L1 and H1, N neutral with phase 1."""
    c, out = p.c, {}
    for n in [j for j, t in enumerate(c.type) if t == "1" and c.phase[j] == 1]:
        for k in range(7):
            hit = [(c.name[a], c.name[b]) for a in p.l1 for b in p.h1 if len(r := c.terms((a, b, n), k)) and (on[half.keep(half.sign((a, b, n), r[0]), r)].all(1).any() if k else True)]
            if hit:
                out[c.name[n]] = [k, len(hit)]
                break
    return out


def main(labels, terms, char, deg, sets, xi, starts, seconds, seed, out, amp, rule):
    guard()
    p = Problem(labels, terms, int(char), int(deg))
    full, half = Full(p, float(xi), int(seed)), Half(p.c, amp, rule)
    r = next(r for r in map(json.loads, open(sets, encoding="utf8")) if r["char"] == int(char) and r.get("set") and r["deg"] == int(deg))
    on = np.isin(np.arange(p.n), [p.c.of[p.pos(n)] for n in r["set"]])
    rng, best = np.random.default_rng(int(seed)), None
    for k in range(int(starts)):
        x, t, need, have = full.start(on, rng)
        if x is None:
            print("start", k, "stops", t, need, have, flush=True)
            continue
        y, free = smaller(full, on, x, rng, time.time() + float(seconds))
        top = float(np.abs(y).max())
        print("start", k, f"max |x| {top:.3g} min of the set {np.abs(y[on]).min():.2g}", "directions", free, flush=True)
        if best is None or top < best[0]:
            best = top, y
    top, y = best
    m = Many(full)
    z, v, hist = refine(m, y)
    print("log10 V", [round(h) for h in hist], f"{memory():.0f} MB", flush=True)
    res = {"char": int(char), "deg": int(deg), "xi": float(xi), "seed": int(seed), "set": r["set"], "V": mp.nstr(v, 3), "largest |x|": float(max(abs(a) for a in z)), "smallest |x| of the set": float(min(abs(z[i]) for i in np.flatnonzero(on))),
           "x": {p.c.name[p.c.v[i]]: [mp.nstr(mp.re(z[i]), 30), mp.nstr(mp.im(z[i]), 30)] for i in range(p.n) if z[i] != 0}, "broken generators": broken(full, np.array([complex(a) for a in z]))}  # fmt: skip
    res["singular values"] = report(p, z, matrices(m, p, z, half))
    res["L H_u N, least vevs and number of entries"] = neutrino(p, np.array([a != 0 for a in z]), half)
    with open(out, "a", encoding="utf8", newline="\n") as h:
        h.write(json.dumps(res) + "\n")
    print(json.dumps({k: w for k, w in res.items() if k not in ("set",)}), f"{memory():.0f} MB", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])

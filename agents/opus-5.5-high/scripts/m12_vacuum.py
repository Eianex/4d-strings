# ruff: noqa: E501
r"""681DC3917E31 (M12), matter parity of class 2 (character 3 of allorders_labels.py), all 73 even neutral fields: W with the exact cubic and quartic coefficients (task sign-fix).

zeros LABELS FIELDS MAP OUT.json              monomials of degree 5 to 8 that vanish exactly: every picture assignment and the symmetry rule (0 or 2 twist fields), level sums (4)
rank  LABELS MAP ZEROS.json|- DEG SEEDS       dF/da and W'' at a general D-flat point when the coefficients of degree 3 and 4 are the exact ones and only those above are free
solve LABELS MAP ZEROS.json|- DEG STARTS SEED OUT.jsonl     F = D = 0 from random D-flat starts, one drawn coefficient per hidden invariant of degree 5 and more
track LABELS MAP ZEROS.json|- DEG STARTS SEED OUT.jsonl     the same zeros by continuation from a point with every field on
near  LABELS MAP ZEROS.json|- DEG STARTS SEED OUT.jsonl [WEIGHT STOP]     how small the unknown coefficients can be (chosen, not drawn)
Drawn coefficients: law C, modulus log-uniform between 1/8 and 1 times (GST Lambda)^(degree - 3), random sign (the range of the known values of 0D0A9B9832EE and 551D40AD725A).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python agents/opus-5.5-high/scripts/m12_vacuum.py MODE ...
"""

import json
import sys
import time
from collections import Counter, defaultdict

import numpy as np
import real_w_map as rm
import wide2_chosen as w2
from e62f_set_rules import Content

CHAR, SCALE = 3, rm.GST * 2.2352613092955557


class Plain:
    """What e62f_set_full.Full needs of a problem, without the 64-bit masks (73 fields)."""

    def __init__(self, labels, deg, char=CHAR):
        c = self.c = Content(labels, char)
        w2.normalise(c)
        self.n, self.deg = len(c.v), deg
        ex = []
        for k in range(3, deg + 1):
            for r in c.terms((), k).astype(int):
                ex.append(np.bincount(r, minlength=self.n))
        self.ex = np.array(ex)
        self.full = int(np.linalg.matrix_rank(c.dq, tol=1e-7))
        u, s, _ = np.linalg.svd(c.dq.T, full_matrices=False)
        u = u[:, s > 1e-8 * s[0]]
        assert np.abs(u @ (u.T @ c.dt) - c.dt).max() < 1e-7
        self.a, self.b = (c.dq @ u).T, u.T @ c.dt

    def monomials(self):
        return [tuple(int(self.c.v[i]) for i in np.repeat(np.arange(self.n), e)) for e in self.ex]


class Table:
    """W as (known part) + sum_a z_a (invariant a): for each product of multiplets of degree 5 and more, an orthonormal basis of the invariants that respect the exact zeros."""

    def __init__(self, p, mapp, zf):
        self.p, c = p, p.c
        ex = self.exact = rm.Exact(c, mapp, None if zf == "-" else zf)
        self.mono = p.monomials()
        self.known = np.zeros(len(self.mono), complex)
        by = defaultdict(list)
        for t, f in enumerate(self.mono):
            if len(f) <= 4:
                self.known[t] = ex.value(f)
            else:
                by[tuple(sorted(c.comp[j][0] for j in f))].append(t)
        self.cols, self.deg, self.ids = [], [], []
        for ids, ts in sorted(by.items(), key=lambda z: (len(z[0]), z[0])):
            m = np.array([c.vector(list(self.mono[t])) for t in ts])
            nil = [k for k, t in enumerate(ts) if tuple(sorted(self.mono[t])) in ex.zero]
            _, s, v = np.linalg.svd(m, full_matrices=False)
            b = m @ v[: int((s > 1e-9 * s[0]).sum())].T
            if nil:
                _, s, v = np.linalg.svd(b[nil])
                b = b @ v[int((s > 1e-9).sum()) :].T
            for x in b.T:
                if np.abs(x).max() > 1e-9:
                    self.cols.append((np.array(ts), x / np.abs(x).max()))
                    self.deg.append(len(ids))
                    self.ids.append(ids)

    def draw(self, seed):
        rng = np.random.default_rng(seed)
        n = len(self.cols)
        return np.exp(rng.uniform(np.log(1 / 8), 0, n)) * rng.choice([-1, 1], n) * SCALE ** (np.array(self.deg) - 3)

    def coefficients(self, z):
        co = self.known.copy()
        for (ts, x), a in zip(self.cols, z, strict=True):
            co[ts] += a * x
        return co


def zeros(labels, fields, mapp, out):
    import coefficient_rule_pictures as cp
    import real_w as rw
    import twist_phase as tp
    import twist_phase_zeros as tz

    p = Plain(labels, 8)
    c, ex = p.c, rm.Exact(p.c, mapp)
    amp, *_ = rw.load(fields)
    lev, every, memo, stat, res, t0 = tz.Levels(tp.Form(amp), cut=10.0, most=60), cp.All(amp), {}, Counter(), [], time.time()

    def one(k):
        if k not in memo:
            nt = sum(ex.tw[i] for i in k)
            try:
                if nt > 4:
                    memo[k] = None
                elif nt > 2:
                    memo[k] = "level sums" if lev.zero(k)[0] else None
                elif every.zero(k):
                    memo[k] = "no piece in some assignment"
                else:
                    memo[k] = "symmetry" if cp.symmetric(amp, k) else None
            except AssertionError:
                memo[k] = None
                stat["rule not applicable"] += 1
        return memo[k]

    for t, v in ex.ten.items():  # control: no coefficient away from zero may be killed
        if len(t) == 4:
            stat["control", "zero" if abs(v) < 1e-6 else "not zero", one(t)] += 1
    for f in p.monomials():
        if len(f) > 4:
            why = one(ex.expand(f)[0])
            stat[len(f), sum(ex.tw[i] for i in ex.expand(f)[0]), why] += 1
            if why:
                res.append([c.name[j] for j in f])
            if sum(v for k, v in stat.items() if k[0] in (5, 6, 7, 8)) % 200 == 0:
                print(len(f), f"{time.time() - t0:.0f} s", flush=True)
    for k, v in sorted(stat.items(), key=str):
        print(k, v)
    with open(out, "w") as h:
        h.write(json.dumps({"key": c.d["key"], "char": CHAR, "counts": [[*map(str, k), v] if isinstance(k, tuple) else [k, v] for k, v in sorted(stat.items(), key=str)], "zero monomials": res}, separators=(",", ":")) + "\n")
    print("zeros", len(res), f"{time.time() - t0:.0f} s")


def full_of(p, co):
    """e62f_set_full.Full with given coefficients of the monomials."""
    from e62f_set_full import Full

    class Given(Full):
        def coef(self, f):
            return 0.0

    f = Given(p, w2.XI)
    f.co = co
    a, i = np.nonzero(f.ex)
    f.d1 = co[a] * f.ex[a, i], f.ex[a] - np.eye(p.n, dtype=int)[i], i
    return f


def flat_start(p, full, rng, spread=1.0):
    """A general point with D = 0 for every hidden generator."""
    x = (rng.normal(size=p.n) + 1j * rng.normal(size=p.n)) * np.exp(spread * rng.normal(size=p.n)) / 10
    return full.flat(x, 400)


def orbit(full, x):
    n = len(full.gen) - 2 * len(full.roots)
    v = [g @ x for g in full.gen[:n]] + [e @ x for e in full.roots] + [e.T @ x for e in full.roots]
    return np.array(v)


def numrank(a, tol=1e-9):
    s = np.linalg.svd(a, compute_uv=False)
    k = int((s > tol * s[0]).sum()) if len(s) and s[0] else 0
    return k, float(s[k - 1] / s[0]) if k else 0.0, float(s[k] / s[0]) if k < len(s) else 0.0


def ranktest(labels, mapp, zf, deg, seeds):
    p = Plain(labels, int(deg))
    tab = Table(p, mapp, zf)
    print("degree", deg, "monomials", len(p.ex), "free invariants by degree", dict(sorted(Counter(tab.deg).items())), "known: not zero", int((np.abs(tab.known) > 1e-9).sum()), flush=True)
    full = full_of(p, tab.known)
    for seed in range(int(seeds)):
        rng = np.random.default_rng(seed)
        x = flat_start(p, full, rng)
        o = orbit(full, x)
        dim = numrank(o)[0]
        # gradient of each free invariant and of the known part
        sy = lambda co: w2.System(type("F", (), {"n": p.n, "ex": p.ex, "co": co, "gen": full.gen, "fi": full.fi})())  # noqa: E731
        f0 = sy(tab.known)
        a = []
        for ts, b in tab.cols:
            g = np.zeros(p.n, complex)
            for t, y in zip(ts, b, strict=True):
                for i in np.flatnonzero(p.ex[t]):
                    e = p.ex[t].copy()
                    e[i] -= 1
                    g[i] += y * p.ex[t][i] * np.prod(x**e)
            a.append(g)
        a = np.array(a).T * SCALE ** (np.array(tab.deg) - 3)
        g0 = f0.grad(x)
        inv = max(np.abs(o @ g0).max(), np.abs(o @ a).max())
        z, *_ = np.linalg.lstsq(a, -g0, rcond=1e-11)
        miss = float(np.abs(a @ z + g0).max() / np.abs(g0).max())
        r = numrank(a / np.abs(a).max(0))
        _, s, vh = np.linalg.svd(a)
        free = vh[int((s > 1e-11 * s[0]).sum()) :].conj().T
        zz = z + free @ (rng.normal(size=free.shape[1]) + 1j * rng.normal(size=free.shape[1])) * np.abs(z).max()
        co = tab.known.copy()
        for (ts, b), y, k in zip(tab.cols, zz, tab.deg, strict=True):
            co[ts] += y * SCALE ** (k - 3) * b
        q = sy(co)
        h = q.hess(x)
        rh, both = numrank(h), numrank(np.c_[h / np.abs(h).max(), a / np.abs(a).max(0)])
        print(json.dumps({"seed": seed, "|D|": float(np.abs(full.moment(x)).max()), "vevs min max": [float(np.abs(x).min()), float(np.abs(x).max())], "orbit": dim, "fields minus orbit": p.n - dim, "gauge invariance": float(inv),
                          "rank of the free columns": r, "F = 0 can be reached with the exact cubics and quartics, misfit": miss, "|F| there": float(np.abs(q.grad(x)).max()), "size of the least free coefficients, units of the scale": float(np.abs(z).max()),
                          "rank of W''": rh, "with the columns": both, "generic coefficients have a vacuum": both[0] == rh[0] and miss < 1e-7, "flat directions": p.n - dim - rh[0]}), flush=True)  # fmt: skip


def solve(labels, mapp, zf, deg, starts, seed, out):
    p = Plain(labels, int(deg))
    tab = Table(p, mapp, zf)
    z = tab.draw(int(seed))
    full = full_of(p, tab.coefficients(z))
    sy = w2.System(full)
    rng = np.random.default_rng(1000 + int(seed))
    x = rng.normal(size=p.n) + 1j * rng.normal(size=p.n)
    g = sy.grad(x)
    print("terms", len(sy.co), "W changes under the roots by", max(abs(g @ (e @ x)) / np.abs(g * (e @ x)).max() for r in full.roots for e in (r, r.T)), flush=True)
    for k in range(int(starts)):
        t0 = time.time()
        x = flat_start(p, full, rng, rng.uniform(0, 1))
        v0 = float(np.sum(sy.res(x) ** 2))
        y, v = sy.lm(x, np.ones(p.n, bool), True, 600)
        a = np.sort(np.abs(y))
        o = {"draw": int(seed), "deg": int(deg), "start": k, "V start": v0, "V": v, "on above 1e-6": int((a > 1e-6).sum()), "vevs: least, median, largest": [float(a[0]), float(np.median(a)), float(a[-1])], "seconds": round(time.time() - t0, 1)}
        if v < 1e-24:
            h = sy.hess(y)
            o["rank of W''"], o["orbit"] = numrank(h, 1e-9), numrank(orbit(full, y), 1e-9)
            o["x"] = [[float(t.real), float(t.imag)] for t in y]
        with open(out, "a") as fo:
            fo.write(json.dumps(o) + "\n")
        print({a: b for a, b in o.items() if a != "x"}, flush=True)


def grads(p, tab, x):
    """Gradient of the known part and of every free invariant at x."""
    a = np.zeros((p.n, len(tab.cols)), complex)
    for k, (ts, b) in enumerate(tab.cols):
        for t, y in zip(ts, b, strict=True):
            on = np.flatnonzero(p.ex[t])
            pw = x[on] ** p.ex[t][on]
            for j, i in enumerate(on):
                a[i, k] += y * p.ex[t][i] * np.prod(np.delete(pw, j)) * x[i] ** (p.ex[t][i] - 1)
    return a


def track(labels, mapp, zf, deg, starts, seed, out, size=0.3, seconds=600):
    """Zeros of the family with EVERY field on: a general D-flat point x0 solves F = 0 for some coefficients z0 of the invariants above degree 4 (least norm plus a random solution);
    the path z0 -> drawn z in the complex plane is followed with Newton in x modulo the gauge orbit; at the end D = 0 along the orbit and Newton for F and D together."""
    p = Plain(labels, int(deg))
    tab = Table(p, mapp, zf)
    z1 = tab.draw(int(seed)).astype(complex)
    full = full_of(p, tab.coefficients(z1))
    sy = w2.System(full)
    keep = np.flatnonzero(np.abs(full.co) > 1e-13)
    rng = np.random.default_rng(500 + int(seed))
    unit = SCALE ** (np.array(tab.deg) - 3.0)

    def put(z):
        sy.co = tab.coefficients(z)[keep]

    def newton(x, n=8):
        for _ in range(n):
            f, h = sy.grad(x), sy.hess(x)
            sc = np.maximum(np.abs(h).max(1), 1e-300)
            st = np.linalg.lstsq(h / sc[:, None], -f / sc, rcond=1e-9)[0]
            x = x + st
            if not np.isfinite(x).all():
                return x, 9.0
            if np.linalg.norm(st) < 1e-12 * np.linalg.norm(x):
                break
        return x, float(np.linalg.norm(st) / np.linalg.norm(x))

    for k in range(int(starts)):
        t0 = time.time()
        x = flat_start(p, full, rng, 0.3)
        x *= float(size) / np.abs(x).max() if float(size) else 1
        a = grads(p, tab, x)
        put(0 * z1)
        g0 = sy.grad(x)
        zl = unit * np.linalg.lstsq(a * unit, -g0, rcond=1e-11)[0]
        _, s, vh = np.linalg.svd(a * unit)
        free = vh[int((s > 1e-11 * s[0]).sum()) :].conj().T
        z0 = zl + unit * (free @ (free.conj().T @ (z1 / unit)))
        bend = unit * (rng.normal(size=len(z1)) + 1j * rng.normal(size=len(z1))) * np.median(np.abs(z0 / unit))
        path = lambda t, z0=z0, bend=bend: (1 - t) * z0 + t * z1 + t * (1 - t) * bend  # noqa: E731
        t, h, steps, big = 0.0, 1e-3, 0, float(np.abs(x).max())
        put(z0)
        print("start", k, "|F| at z0", float(np.abs(sy.grad(x)).max()), "largest z0 in units", float(np.abs(z0 / unit).max()), flush=True)
        while t < 1 and time.time() - t0 < float(seconds) and h > 1e-9:
            u = min(1.0, t + h)
            put(path(u))
            y, e = newton(x)
            if e < 1e-11 and np.linalg.norm(y - x) < 0.1 * np.linalg.norm(x):
                x, t, h, steps = y, u, h * 1.7, steps + 1
                if steps % 10 == 0:
                    x = full.flat(x, 50)
                if steps % 40 == 0:
                    print("   t", round(t, 5), "h", f"{h:.1e}", "vevs", float(np.abs(x).min()), float(np.abs(x).max()), f"{time.time() - t0:.0f} s", flush=True)
            else:
                h /= 3
        o = {"draw": int(seed), "deg": int(deg), "start": k, "t reached": t, "steps": steps, "vevs at start": big, "seconds": round(time.time() - t0, 1)}
        if t == 1:
            put(z1)
            x = full.flat(x, 3000)
            y, v = sy.lm(x, np.ones(p.n, bool), True, 100)
            a = np.sort(np.abs(y))
            o |= {"V": v, "on above 1e-6": int((a > 1e-6).sum()), "vevs: least, median, largest": [float(a[0]), float(np.median(a)), float(a[-1])], "rank of W''": numrank(sy.hess(y), 1e-9), "orbit": numrank(orbit(full, y), 1e-9),
                  "x": [[float(b.real), float(b.imag)] for b in y]}
        with open(out, "a") as fo:
            fo.write(json.dumps(o) + "\n")
        print({a: b for a, b in o.items() if a != "x"}, flush=True)


def near(labels, mapp, zf, deg, starts, seed, out, weight=1.0, stop=1.0, steps=250):
    """How small can the unknown coefficients and the vevs be together? Minimum of sum (z_a / unit_a)^2 + WEIGHT sum |x_i|^2 over D-flat x and real z with F(x, z) = 0 (sequential
    quadratic steps from general points; it stops when every |z_a / unit_a| is below STOP: the minimum itself sends most vevs to zero). An existence statement: the coefficients are chosen, not drawn."""
    p = Plain(labels, int(deg))
    tab = Table(p, mapp, zf)
    unit = SCALE ** (np.array(tab.deg) - 3.0)
    full = full_of(p, tab.known + 1e-300)
    full.co = np.ones(len(p.ex), complex)
    sy = w2.System(full)
    assert len(sy.co) == len(p.ex)
    rng = np.random.default_rng(7000 + int(seed))
    n, m = p.n, len(unit)
    w = float(weight)

    def cons(x, u):
        sy.co = tab.coefficients(u * unit)
        return sy.res(x)

    for k in range(int(starts)):
        t0 = time.time()
        x = flat_start(p, full, rng, 0.3)
        lam, it = 1.0, 0
        a, g0 = grads(p, tab, x) * unit, cons(x, np.zeros(m))[: 2 * n]
        u = np.linalg.lstsq(np.vstack([a.real, a.imag]), -g0, rcond=1e-11)[0]
        size = lambda x, u: float(np.sum(u**2) + w * np.sum(np.abs(x) ** 2))  # noqa: E731

        def step(x, u, lam, wt):
            """Least of |u|^2 + wt |x|^2 + lam |dx|^2 on the linearised equations; wt = 0: only back to F = D = 0."""
            r, jx, a = cons(x, u), sy.jac(x), grads(p, tab, x) * unit
            jz = np.vstack([a.real, a.imag, np.zeros((len(r) - 2 * n, m))])
            q, xr = np.sqrt(wt + lam), np.r_[x.real, x.imag]
            x0, u0 = (-wt / (wt + lam) * xr, np.zeros(m)) if wt else (np.zeros(2 * n), u)
            s = np.linalg.lstsq(np.hstack([jx / q, jz]), -(r + jx @ x0 + jz @ (u0 - u)), rcond=1e-10)[0]
            dx = x0 + s[: 2 * n] / q
            return x + dx[:n] + 1j * dx[n:], u0 + s[2 * n :]

        now = size(x, u)
        print("start", k, "residual", float(np.abs(cons(x, u)).max()), "largest u", float(np.abs(u).max()), flush=True)
        while it < int(steps) and lam < 1e12:
            it += 1
            y, v = step(x, u, lam, w)
            for _ in range(6):
                if not np.isfinite(y).all() or np.abs(cons(y, v)).max() < 1e-13:
                    break
                y, v = step(y, v, 100.0, 0)
            if np.isfinite(y).all() and np.abs(cons(y, v)).max() < 1e-12 and size(y, v) < now:
                x, u, new, lam = y, v, size(y, v), lam / 3
                if now - new < 1e-6 * now or np.abs(u).max() < float(stop):
                    break
                now = new
            else:
                lam *= 5
        r = cons(x, u)
        a = np.sort(np.abs(x))
        h = sy.hess(x)
        o = {"draw": None, "deg": int(deg), "start": k, "V": float(r @ r), "steps": it, "largest and rms unknown coefficient in units of the scale": [float(np.abs(u).max()), float(np.sqrt(np.mean(u**2)))], "vevs: least, median, largest": [float(a[0]), float(np.median(a)), float(a[-1])],
             "on above 1e-6": int((a > 1e-6).sum()), "rank of W''": numrank(h, 1e-9), "orbit": numrank(orbit(full, x), 1e-9), "seconds": round(time.time() - t0, 1), "x": [[float(b.real), float(b.imag)] for b in x], "u": u.tolist()}
        with open(out, "a") as fo:
            fo.write(json.dumps(o) + "\n")
        print({a: b for a, b in o.items() if a not in "xu"}, flush=True)


if __name__ == "__main__":
    {"zeros": zeros, "rank": ranktest, "solve": solve, "track": track, "near": near}[sys.argv[1]](*sys.argv[2:])

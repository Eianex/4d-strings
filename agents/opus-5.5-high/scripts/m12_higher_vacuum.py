# ruff: noqa: E501
r"""Zeros of F = D = 0 of 681DC3917E31 (M12) with the calculated coefficients (task m12-higher). FILES = LABELS,MAP,ZEROS,PRINTS,CLASSES,VALUES (as in m12_higher.table).

search FILES DEG STARTS SEED OUT.jsonl [SPREAD [LAW]]     Levenberg-Marquardt for F and D from random small D-flat points; the invariants without a value are drawn (law of m12_vacuum.py) with SEED
show   FILES OUT.jsonl                                 terms of W and F by degree at the stored zeros
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python agents/opus-5.5-high/scripts/m12_higher_vacuum.py MODE ...
"""

import json
import sys
import time

import m12_higher as mh
import m12_vacuum as mv
import numpy as np
import wide2_chosen as w2


def setup(files, deg, seed, scale=1.0):
    f = files.split(",")
    p = mv.Plain(f[0], int(deg))
    tab = mh.table(p, *f[1:])
    co = tab.coefficients(scale * tab.draw(int(seed)))
    full = mv.full_of(p, co)
    return p, tab, full, w2.System(full)


def shares(p, co, x):
    """Terms by degree at x: |W_k| summed over products of multiplets, and for each field |F_k| over the largest |F_k| of that field."""
    d = p.ex.sum(1)
    F = {}
    for k in sorted(set(d)):
        g = np.zeros(p.n, complex)
        for t in np.flatnonzero((d == k) & (np.abs(co) > 1e-13)):
            on = np.flatnonzero(p.ex[t])
            for i in on:
                e = p.ex[t].copy()
                e[i] -= 1
                g[i] += co[t] * p.ex[t][i] * np.prod(x[on] ** e[on])
        F[int(k)] = g
    return F


def summary(p, sy, full, co, y):
    a = np.sort(np.abs(y))
    F = shares(p, co, y)
    rms = {k: float(np.sqrt(np.sum(np.abs(g) ** 2))) for k, g in F.items()}
    top = np.max([np.abs(g) for g in F.values()], 0)
    last = max(F)
    return {"vevs: least, median, largest": [float(a[0]), float(np.median(a)), float(a[-1])], "on above 1e-6": int((a > 1e-6).sum()), "|F_k| by degree": rms, "fields where the last degree is the largest term": int((np.abs(F[last]) > 0.999 * top).sum()),
            "median of last degree over largest term": float(np.median(np.abs(F[last]) / top)), "rank of W''": mv.numrank(sy.hess(y), 1e-9), "orbit": mv.numrank(mv.orbit(full, y), 1e-9)}


def small(p, full, rng, spread):
    """A random D-flat point close to the least largest vev: |x|^2 from a random linear programme over the Cartan part, random phases, then the convex flow for all generators."""
    from scipy.optimize import linprog

    n = p.n
    k = len(full.gen) - 2 * len(full.roots)
    a = np.array([np.real(np.diag(g)) for g in full.gen[:k]])
    top = 0.075026 * rng.uniform(1.1, 2.0)
    y = np.zeros(n)
    m = 6
    for _ in range(m):
        r = linprog(rng.exponential(size=n), A_eq=a, b_eq=np.array(full.fi[:k]), bounds=[(1e-5, top**2)] * n)
        y += r.x / m
    x = np.sqrt(y) * np.exp(2j * np.pi * rng.random(n) + spread * rng.normal(size=n))
    return full.flat(x, 400)


def search(files, deg, starts, seed, out, spread=0.2, scale=1.0, iters=600):
    p, tab, full, sy = setup(files, deg, seed, float(scale))
    print("degree", deg, "invariants put in", len(tab.put), "left free", len(tab.cols), "misfit of the extra monomials", tab.check, "terms", len(sy.co), flush=True)
    rng = np.random.default_rng(3000 + int(seed))
    for k in range(int(starts)):
        t0 = time.time()
        x = small(p, full, rng, float(spread))
        v0 = float(np.sum(sy.res(x) ** 2))
        y, v = sy.lm(x, np.ones(p.n, bool), True, int(iters))
        o = {"draw": int(seed), "deg": int(deg), "start": k, "largest at start": float(np.abs(x).max()), "V start": v0, "V": v, "seconds": round(time.time() - t0, 1), **summary(p, sy, full, full.co, y), "x": [[float(t.real), float(t.imag)] for t in y]}
        with open(out, "a") as fo:
            fo.write(json.dumps(o) + "\n")
        print({a: b for a, b in o.items() if a != "x"}, flush=True)


def logsearch(p, sy, full, x, iters=400, tol=1e-13):
    """Levenberg-Marquardt in log x for F_i / (largest term of F_i) and D / |FI|: relative balance of every equation, so that a field cannot escape to zero for free. (x, largest relative residual)."""
    n = p.n
    t, i = sy.g_t, sy.g_i
    fd = np.abs(full.fi).max()
    gen = sy.gen

    def parts(x):
        xp = np.append(x, 1)
        w = sy.co[t] * np.prod(xp[sy.g_rest], 1)
        top = np.zeros(n)
        np.maximum.at(top, i, np.abs(w))
        f = np.bincount(i, w.real, n) + 1j * np.bincount(i, w.imag, n)
        return f, top

    def res(x):
        f, top = parts(x)
        d = (np.einsum("i,aij,j->a", x.conj(), gen, x).real - full.fi) / fd
        g = f / top
        return np.r_[g.real, g.imag, d], top

    r, top = res(x)
    v, lam = r @ r, 1e-2
    for _ in range(iters):
        h = sy.hess(x) * x[None, :] / top[:, None]               # d F_i / d log x_j, weights frozen
        dv = 2 * np.einsum("i,aij->aj", x.conj(), gen) * x / fd
        j = np.vstack([np.hstack([h.real, -h.imag]), np.hstack([h.imag, h.real]), np.hstack([dv.real, -dv.imag])])
        a, g = j.T @ j, j.T @ r
        ok = False
        while lam < 1e8:
            st = np.linalg.solve(a + lam * np.eye(2 * n), -g)
            st *= min(1, 1.0 / np.abs(st).max())
            y = x * np.exp(st[:n] + 1j * st[n:])
            rn, tn = res(y)
            vn = rn @ rn
            if np.isfinite(vn) and vn < v:
                x, r, top, v, lam, ok = y, rn, tn, vn, max(lam / 5, 1e-15), True
                break
            lam = max(lam * 5, 1e-12)
        if not ok or np.abs(r).max() < tol:
            break
    return x, float(np.abs(r).max())


def logs(files, deg, starts, seed, out, spread=0.5, scale=1.0, seconds=3000):
    p, tab, full, sy = setup(files, deg, seed, float(scale))
    print("degree", deg, "invariants put in", len(tab.put), "left free", len(tab.cols), "terms", len(sy.co), flush=True)
    rng = np.random.default_rng(4000 + int(seed))
    t1 = time.time()
    for k in range(int(starts)):
        if time.time() - t1 > float(seconds):
            break
        t0 = time.time()
        x = small(p, full, rng, float(spread))
        y, r = logsearch(p, sy, full, x)
        o = {"draw": int(seed), "deg": int(deg), "start": k, "largest at start": float(np.abs(x).max()), "relative residual": r, "seconds": round(time.time() - t0, 1), **summary(p, sy, full, full.co, y)}
        print({a: b for a, b in o.items()} if r < 1e-9 else (k, r, o["vevs: least, median, largest"], o["seconds"]), flush=True)
        if r < 1e-9:
            with open(out, "a") as fo:
                fo.write(json.dumps({**o, "x": [[float(t.real), float(t.imag)] for t in y]}) + "\n")


def full_table(f, scale=1.0):
    """A m12_vacuum.Table with all 228 columns whose draw(seed) gives the calculated numbers where they exist and the law elsewhere (times SCALE)."""
    make = mv.Table

    def table(p, mapp, zf):
        mv.Table = make
        t, put = make(p, mapp, zf), mh.table(p, *f[1:]).put
        mv.Table = table
        old = t.draw

        def draw(seed):
            z = (scale * old(seed)).astype(complex)
            for a, (_, v) in put.items():
                z[a] = (v if abs(v) > 1e-9 else 1e-9) * mv.SCALE ** (t.deg[a] - 3)      # an exact zero: kept as a column of the path
            assert np.abs(z.imag).max() < 1e-9 * np.abs(z).max()
            return z.real

        t.draw, t.values = draw, put
        return t

    return table


def track(files, deg, starts, seed, out, size=0.3, seconds=600, scale=1.0):
    """m12_vacuum.track to the calculated coefficients."""
    f = files.split(",")
    mv.Table = full_table(f, float(scale))
    mv.track(f[0], f[1], f[2], deg, starts, seed, out, size, seconds)


class Path:
    """Zeros of F with the coefficients z of the invariants (degree 5 and more) as parameters."""

    def __init__(self, files, deg, seed, scale=1.0, draw9=None):
        self.f = f = files.split(",")
        self.p = p = mv.Plain(f[0], int(deg))
        self.tab = full_table(f, float(scale))(p, f[1], f[2])
        self.z1 = self.tab.draw(int(seed)).astype(complex)
        self.unit = mv.SCALE ** (np.array(self.tab.deg) - 3.0)
        self.full = mv.full_of(p, self.tab.coefficients(self.z1))
        self.sy = w2.System(self.full)
        self.keep = np.flatnonzero(np.abs(self.full.co) > 1e-13)

    def put(self, z):
        self.sy.co = self.tab.coefficients(z)[self.keep]

    def newton(self, x, n=8):
        for _ in range(n):
            f, h = self.sy.grad(x), self.sy.hess(x)
            sc = np.maximum(np.abs(h).max(1), 1e-300)
            st = np.linalg.lstsq(h / sc[:, None], -f / sc, rcond=1e-9)[0]
            x = x + st
            if not np.isfinite(x).all():
                return x, 9.0
            if np.linalg.norm(st) < 1e-12 * np.linalg.norm(x):
                break
        return x, float(np.linalg.norm(st) / np.linalg.norm(x))

    def join(self, x, z, soft=0.3, iters=200):
        """The nearest (x, z) with F(x; z) = 0: least-norm Newton in log x and z / unit (SOFT: how cheap the coefficients are)."""
        n = self.p.n
        for _ in range(iters):
            self.put(z)
            f = self.sy.grad(x)
            a = np.hstack([self.sy.hess(x) * x[None, :], mv.grads(self.p, self.tab, x) * self.unit * soft])
            sc = np.maximum(np.abs(a).max(1), 1e-300)
            st = np.linalg.lstsq(a / sc[:, None], -f / sc, rcond=1e-9)[0]
            st *= min(1, 0.3 / np.abs(st[:n]).max(), 1 / np.abs(st[n:]).max())
            x, z = x * np.exp(st[:n]), z + soft * self.unit * st[n:]
            if np.abs(st).max() < 1e-13:
                break
        self.put(z)
        return x, z, float(np.abs(self.sy.grad(x)).max())

    def align(self, x):
        """The doublets 79 and 84 made parallel, so that the cubic 53 (79 x 84) vanishes."""
        c, x = self.p.c, x.copy()
        pos = {int(v): i for i, v in enumerate(c.v)}
        (k1, a), (k2, b) = [(k, [pos[j] for j in m if not c.name[j].startswith("53.")]) for k, m in enumerate(self.tab.mono) if len(m) == 3 and any(c.name[j].startswith("53.") for j in m)]
        x[b[1]] = -self.tab.known[k1] * x[a[0]] * x[a[1]] / (self.tab.known[k2] * x[b[0]])
        return x

    def nearest(self, x):
        """The coefficients closest to the wanted ones for which F(x) = 0, and the relative misfit."""
        g = mv.grads(self.p, self.tab, x) * self.unit
        self.put(0 * self.z1)
        f = self.sy.grad(x)
        z = self.z1 / self.unit
        z = (z + np.linalg.lstsq(g, -f - g @ z, rcond=1e-11)[0]) * self.unit
        self.put(z)
        return z, float(np.abs(self.sy.grad(x)).max() / np.abs(f).max())

    def walk(self, x, z0, rng, seconds):
        """(x, t reached, steps) along z0 -> z1, bent into the complex plane."""
        t0, z1 = time.time(), self.z1
        bend = self.unit * (rng.normal(size=len(z1)) + 1j * rng.normal(size=len(z1))) * np.median(np.abs((z0 - z1) / self.unit))
        t, h, steps, fail, far = 0.0, 1e-3, 0, False, np.abs((z0 - z1) / self.unit).max()
        while t < 1 and time.time() - t0 < float(seconds) and h > 1e-9:
            u = 1.0 if not fail and (1 - t) * far < 1e-4 else t + h * (1 - t)
            self.put((1 - u) * z0 + u * z1 + u * (1 - u) * bend)
            y, e = self.newton(x)
            if e < 1e-11 and np.linalg.norm(y - x) < 0.1 * np.linalg.norm(x):
                x, t, h, steps = y, u, min(h * 1.7, 0.7), steps + 1
                fail = False
                if steps % 10 == 0:
                    x = self.full.flat(x, 50)
            else:
                h, fail = h / (1 if u == 1 else 3), True
        return x, t, steps

    def slide(self, x, power=6, steps=400, tol=1e-4):
        """Along the flat directions of F at the wanted coefficients: descend sum |x|^power (a smooth largest vev), D = 0 by the complexified gauge flow after every step."""
        self.put(self.z1)
        cost = lambda x: float(np.sum(np.abs(x) ** power) ** (1 / power))  # noqa: E731
        x = self.full.flat(x, 400)
        c, h, last = cost(x), 0.05, 0
        for k in range(int(steps)):
            w = self.sy.hess(x)
            sc = np.maximum(np.abs(w * x[None, :]).max(1), 1e-300)
            u, s, vh = np.linalg.svd(w * x[None, :] / sc[:, None])
            null = vh[int((s > 1e-9 * s[0]).sum()) :].conj().T * x[:, None]      # directions of x, gauge included
            q = np.linalg.qr(null)[0]
            orb = np.linalg.qr(mv.orbit(self.full, x).T)[0][:, : mv.numrank(mv.orbit(self.full, x))[0]]
            q = q - orb @ (orb.conj().T @ q)
            uq, sq, _ = np.linalg.svd(q, full_matrices=False)
            q = uq[:, sq > 1e-6]
            g = np.abs(x) ** (power - 2) * x
            d = -q @ (q.conj().T @ g)
            if not q.shape[1] or np.linalg.norm(d) < 1e-9 * np.linalg.norm(g):
                break
            d /= np.abs(d / x).max()
            ok = False
            while h > 1e-7:
                y, e = self.newton(x + h * d)
                if e < 1e-10:
                    y = self.full.flat(y, 200)
                    y, e = self.newton(y)
                    if e < 1e-10 and cost(y) < c:
                        ok, last = True, c - cost(y)
                        x, c, h = y, cost(y), min(0.2, 1.6 * h)
                        break
                h /= 3
            if not ok or (k > 30 and last < tol * c * h):
                break
        return x, {"flat directions": int(q.shape[1]), "slide steps": k, "smooth largest vev": c}

    def finish(self, x):
        self.put(self.z1)
        x = self.full.flat(x, 3000)
        y, v = self.sy.lm(x, np.ones(self.p.n, bool), True, 100)
        return y, {"V": v, **summary(self.p, self.sy, self.full, self.tab.coefficients(self.z1), y)}


def walks(files, deg, starts, seed, out, size=0.1, seconds=300, scale=1.0, first=0):
    """Zeros with every field on: at a random D-flat point with 79 parallel to 84, the nearest coefficients z0 with F = 0; then z0 -> the calculated coefficients (and the drawn rest)."""
    a = Path(files, deg, seed, scale)
    for k in range(int(first), int(first) + int(starts)):
        rng = np.random.default_rng([int(1000 * float(size)), int(seed), int(deg), k])
        t0 = time.time()
        x = mv.flat_start(a.p, a.full, rng, 0.3)
        x = a.align(x * float(size) / np.abs(x).max())
        z0, miss = a.nearest(x)
        o = {"draw": int(seed), "deg": int(deg), "start": k, "misfit at the start": miss, "largest change of a coefficient": float(np.abs((z0 - a.z1) / a.unit).max()), "largest vev there": float(np.abs(x).max())}
        x, t, steps = a.walk(x, z0, rng, seconds)
        o |= {"t reached": t, "steps": steps}
        if t == 1:
            x, d = a.finish(x)
            o |= d
            if d["rank of W''"][0] + d["orbit"][0] < a.p.n:
                o["before the slide"] = d["vevs: least, median, largest"]
                x, e = a.slide(x)
                x, d = a.finish(x)
                o |= e | d
            o |= {"x": [[float(b.real), float(b.imag)] for b in x]}
        o["seconds"] = round(time.time() - t0, 1)
        with open(out, "a") as fo:
            fo.write(json.dumps(o) + "\n")
        print({a: b for a, b in o.items() if a != "x"}, flush=True)


def nine(files, points, out, seed9=0, size=0.2, seconds=600, top=9):
    """Does a stored zero at degree 8 survive the terms of degree 9? They are switched on along a path bent into the complex plane; coefficients drawn log-uniformly in [SIZE / 8, SIZE] with a random sign
    (degree 9 has no calculated value and its exact zeros are not imposed)."""
    b, last = None, None
    for r in map(json.loads, open(points)):
        if not r.get("x") or r["V"] > 1e-20:
            continue
        if last != r["draw"]:
            a = Path(files, r["deg"], r["draw"])
            b = b or Path(files, int(top), 0)
            n, m = len(a.z1), len(b.z1)
            assert b.tab.ids[:n] == a.tab.ids
            rng = np.random.default_rng([9, int(seed9)])
            z1 = np.r_[a.z1, b.unit[n:] * float(size) * np.exp(rng.uniform(np.log(1 / 8), 0, m - n)) * rng.choice([-1, 1], m - n)]
            z0, last = np.r_[a.z1, 1e-9 * b.unit[n:]], r["draw"]
            b.z1 = z1
        t0 = time.time()
        x0 = np.array([complex(*q) for q in r["x"]])
        x, t, steps = b.walk(x0, z0, np.random.default_rng([99, r["start"]]), seconds)
        o = {"draw": r["draw"], "deg": int(top), "start": r["start"], "seed of degree 9": int(seed9), "invariants of degree 9": m - n, "t reached": t, "steps": steps}
        if t == 1:
            x, d = b.finish(x)
            o |= d | {"median change of the size of a vev": float(np.median(np.abs(np.log(np.abs(x) / np.abs(x0)))))}
        o["seconds"] = round(time.time() - t0, 1)
        o["x"] = [[float(q.real), float(q.imag)] for q in x]
        with open(out, "a") as fo:
            fo.write(json.dumps(o) + "\n")
        print({k: v for k, v in o.items() if k != "x"}, flush=True)


def certify(files, points, out, most=3):
    """The first MOST stored zeros again in 60 digits: V, D with every hidden generator, ranks (m12_matter.many and w2.certify_once)."""
    import m12_matter as mm
    from e62f_set_point import broken

    k = 0
    for r in map(json.loads, open(points)):
        if not r.get("x") or r.get("V", 1) > 1e-20 or k >= int(most):
            continue
        k += 1
        t0 = time.time()
        a = Path(files, r["deg"], r["draw"])
        co = a.tab.coefficients(a.z1)
        full, m, move = mm.many(a.p, co)
        x = np.array([complex(*q) for q in r["x"]])
        z, cert = w2.certify_once(a.p, full, m, x)
        if not cert["true zero"]:
            z, cert = w2.certify_once(a.p, full, m, np.array([complex(q) for q in z]), w2.refine_mp)
        y = np.array([complex(q) for q in z])
        o = {"draw": r["draw"], "deg": r["deg"], "start": r["start"], "coefficients moved by": move, **cert, **summary(a.p, w2.System(full), full, co, y), "hidden generators broken, all of them": broken(full, y), "seconds": round(time.time() - t0)}
        print(json.dumps(o, default=str), flush=True)
        with open(out, "a") as fo:
            fo.write(json.dumps({**o, "x": [[float(q.real), float(q.imag)] for q in y]}, default=str) + "\n")


def report(files, points, out):
    """At every stored zero: terms by degree, the relative size of the invariants, how much of F rests on invariants without a value, and the exact degree-3-against-8 relation."""
    f = files.split(",")
    rows = []
    for r in map(json.loads, open(points)):
        if not r.get("x") or r["V"] > 1e-20:
            continue
        p = mv.Plain(f[0], r["deg"])
        tab = full_table(f)(p, f[1], f[2])
        z = tab.draw(r["draw"])
        put = tab.values
        co = tab.coefficients(z)
        full = mv.full_of(p, co)
        sy = w2.System(full)
        x = np.array([complex(*a) for a in r["x"]])
        o = {"draw": r["draw"], "start": r["start"], "V": float(np.sum(sy.res(x) ** 2)), **summary(p, sy, full, co, x)}
        g = mv.grads(p, tab, x)                                 # one column per invariant
        free = np.array([a not in put for a in range(len(tab.cols))])
        F = np.abs(g * z)
        big = np.maximum(F.max(1), np.abs(mv_known(p, tab, x)))
        o["fields whose largest term of F has no value"] = int((F[:, free].max(1) > 0.999 * big).sum())
        o["fields where a term without a value exceeds a tenth of the largest"] = int((F[:, free].max(1) > 0.1 * big).sum())
        h = sy.hess(x)
        dx = -np.linalg.pinv(h, rcond=1e-10) @ (g[:, free] * z[free])      # move of the zero for a relative change of each coefficient
        rel = np.abs(dx) / np.abs(x)[:, None]
        s = np.sqrt((rel**2).sum(1))
        o["relative move of the vevs when every coefficient without a value changes by 10 per cent: median, largest"] = [float(0.1 * np.median(s)), float(0.1 * s.max())]
        o["coefficients without a value: in F, that move some vev by more than 1 per cent of their own relative change"] = [int(free.sum()), int((rel.max(0) > 0.01).sum())]
        rows.append(o)
        print(json.dumps(o), flush=True)
    json.dump(rows, open(out, "w"), indent=0)


def mv_known(p, tab, x):
    """Largest single known term (degree 3 and 4) of every F."""
    top = np.zeros(p.n)
    for t in np.flatnonzero(np.abs(tab.known) > 1e-13):
        on = np.flatnonzero(p.ex[t])
        v = tab.known[t] * np.prod(x[on] ** p.ex[t][on])
        for i in on:
            top[i] = max(top[i], abs(v * p.ex[t][i] / x[i]))
    return top


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])

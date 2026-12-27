# ruff: noqa: E501
"""An explicit zero of V on an R-symmetric set, as a check of the count: D = 0 (every hidden generator, Fayet-Iliopoulos term on) and F = 0 to a finite degree (task generic-count).

The coefficients are one draw: size Lambda^(k - 3), Lambda = 2.235, random phases, the exact zeros not used.  Only the existence and the sizes of the vevs are read from it.
Run: python FILE LABELS.pkl SETS.json KEY DEGREE STARTS OUT.json [H:L ...]      SETS.json {KEY: [names]}
"""

import json
import sys
import time

import numpy as np
from generic_count_lib import Model
from generic_count_rank import Terms, system
from generic_count_sets import Count
from scipy.optimize import least_squares

FI, LAM = 0.00211086, 2.23526


class Zero:
    def __init__(self, labels, names, top, seed=1, light=()):
        """light: pairs of field names (H, L); their mass entry must vanish too (a doublet pair tuned light)."""
        self.t = t = Terms(labels, 0, names)
        self.ct = ct = Count(Model(labels))
        mons, sizes = system(t, top)
        assert all(m[1] is not None for m in mons), "W is not zero on the set"
        for n, (h, z) in enumerate(light):
            f = [t.c.name.index(h), t.c.name.index(z)]
            for k in range(1, top - 1):
                for r in t.rows(f, k):
                    fl = [*f, *(t.on[i] for i in r)]
                    mons.append((k + 2, -1 - n, np.bincount(r, minlength=t.n), tuple(sorted(t.c.comp[j][0] for j in fl)), t.c.vector(fl)))
        rng = np.random.default_rng(seed)
        a = {}
        for k, _, _, ids, v in mons:
            if ids not in a:
                z = rng.normal(size=len(v)) + 1j * rng.normal(size=len(v))
                a[ids] = z / np.linalg.norm(z) * LAM ** (k - 3)
        rows = sorted({m[1] for m in mons})
        self.ne = len(rows)
        self.r = np.array([rows.index(m[1]) for m in mons])
        self.e = np.array([m[2] for m in mons], float)
        self.c = np.array([m[4] @ a[m[3]] for m in mons])
        at = [list(ct.neu).index(j) for j in t.on]
        self.q, self.d0 = ct.dq[at].T, ct.dt * FI
        gen = ct.generators()
        self.g = [e[np.ix_(at, at)] for _, e in gen if np.abs(e[np.ix_(at, at)]).max(initial=0) > 1e-9]

    def d(self, y):
        """D of the Cartan charges and of every hidden root, and its Jacobian in (log |x|, phase)."""
        n = len(y) // 2
        x = np.exp(y[:n] + 1j * y[n:])
        r = [self.q @ np.abs(x) ** 2 - self.d0]
        j = [np.c_[self.q * 2 * np.abs(x) ** 2, np.zeros((len(self.d0), n))]]
        if self.g:
            o = np.array([x.conj() @ (e @ x) for e in self.g], complex)
            a = np.array([x.conj() * (e @ x) for e in self.g])
            b = np.array([(x.conj() @ e) * x for e in self.g])
            k = np.c_[a + b, 1j * (b - a)]
            r, j = [*r, o.real, o.imag], [*j, k.real, k.imag]
        return np.concatenate(r), np.vstack(j)

    def every(self, y):
        """F over the sum of the moduli of its terms (so that running to zero vevs does not count), and D times 30; with the Jacobian."""
        n = len(y) // 2
        w = np.exp(self.e @ (y[:n] + 1j * y[n:])) * self.c
        f, s = np.zeros(self.ne, complex), np.bincount(self.r, np.abs(w), self.ne)
        np.add.at(f, self.r, w)
        a, b = np.zeros((self.ne, n), complex), np.zeros((self.ne, n))
        np.add.at(a, self.r, w[:, None] * self.e)
        np.add.at(b, self.r, np.abs(w)[:, None] * self.e)
        u, v = a / s[:, None] - (f / s**2)[:, None] * b, 1j * a / s[:, None]
        d, j = self.d(y)
        f = f / s
        return np.r_[f.real, f.imag, 30 * d], np.vstack([np.c_[u.real, v.real], np.c_[u.imag, v.imag], 30 * j])


def search(fun, n, starts, seed=1, up=1.0, enough=1e-24, log=False):
    """Best (sum of squares, y) of least squares from random starts, |vevs| between e^-14 and e^up; how many starts reach a zero."""
    rng, best, hits, t0 = np.random.default_rng(seed), None, 0, time.time()
    for s in range(starts):
        y = np.r_[np.log(rng.uniform(0.15, 0.9, n)), rng.uniform(-np.pi, np.pi, n)]
        r = least_squares(lambda z: fun(z)[0], y, lambda z: fun(z)[1], xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=500, bounds=(np.r_[np.full(n, -14), np.full(n, -60)], np.r_[np.full(n, up), np.full(n, 60)]))
        x = np.exp(r.x[:n])
        hits += 2 * r.cost < enough and x.min() > 1e-5
        if log:
            print("  start", s, f"sum of squares {2 * r.cost:.1e} | vevs {x.min():.3g} to {x.max():.3g}, median {np.median(x):.3g} | {time.time() - t0:.0f} s", flush=True)
        if x.min() > 1e-5 and (best is None or 2 * r.cost < best[0]):
            best = 2 * r.cost, r.x
    return best, hits


class Flat(Zero):
    """Only D = 0."""

    def __init__(self, ct, on):
        self.q, self.d0 = ct.dq[list(on)].T, ct.dt * FI
        if not hasattr(ct, "gen"):
            ct.gen = ct.generators()
        self.g = [e[np.ix_(on, on)] for _, e in ct.gen if np.abs(e[np.ix_(on, on)]).max(initial=0) > 1e-9]


def dflat(ct, on, starts=4):
    """Is there a point with every field of the set on and D = 0 for every hidden generator, not only for the Cartan ones?"""
    on = list(on)
    p = Flat(ct, on)
    if not p.g:
        return True
    for s in range(starts):
        if search(p.d, len(on), 1, s)[1]:
            return True
    return False


def sharp(p, y, digits=60, steps=8):
    """Newton steps with the residual in DIGITS digits (coefficients and charges taken as exact numbers): V = sum |F|^2 + sum D^2 at the end."""
    import mpmath as mp

    mp.mp.dps, n = digits, len(y) // 2
    z = [mp.mpc(a, b) for a, b in zip(y[:n], y[n:], strict=True)]
    c, terms = [mp.mpc(v) for v in p.c], [[(i, int(e)) for i, e in enumerate(r) if e] for r in p.e]
    inv = None
    for _ in range(steps + 1):
        f, s = [mp.mpc(0)] * p.ne, [mp.mpf(0)] * p.ne
        for v, r, k in zip(c, p.r, terms, strict=True):
            w = v * mp.exp(sum(e * z[i] for i, e in k))
            f[r] += w
            s[r] += abs(w)
        x = [mp.exp(a) for a in z]
        d = [mp.fsum(mp.mpf(float(q)) * abs(a) ** 2 for q, a in zip(row, x, strict=True)) - mp.mpf(float(t)) for row, t in zip(p.q, p.d0, strict=True)]
        o = [mp.fsum(mp.mpf(float(e[i, j])) * mp.conj(x[i]) * x[j] for i, j in np.argwhere(e)) for e in p.g]
        value = mp.fsum(abs(a) ** 2 for a in [*f, *d, *o])
        res = [a / b for a, b in zip(f, s, strict=True)]
        res = [mp.re(a) for a in res] + [mp.im(a) for a in res] + [30 * a for a in d] + [30 * mp.re(a) for a in o] + [30 * mp.im(a) for a in o]
        if inv is None:
            inv = np.linalg.pinv(p.every(y)[1], rcond=1e-10)
        big = max(abs(a) for a in res)
        if not big:
            break
        dy = inv @ np.array([float(a / big) for a in res])
        z = [a - big * mp.mpc(dy[i], dy[n + i]) for i, a in enumerate(z)]
    return value


def main(labels, sets, key, top, starts, out, *light):
    names = json.load(open(sets))[key]
    p, n = Zero(labels, names, int(top), light=[z.split(":") for z in light]), len(names)
    best, hits = search(p.every, n, int(starts), 7, log=True)
    x = np.exp(best[1][:n] + 1j * best[1][n:])
    s = np.linalg.svd(p.every(best[1])[1], compute_uv=False)
    print(key, "degree", top, "equations F and light pairs", p.ne, "| zeros in", hits, "of", starts, "starts | rank of all the conditions", int((s > 1e-9 * s[0]).sum()), "of", 2 * n, "real unknowns")
    v = sharp(p, best[1])
    print("  V after refinement with 60 digits", f"{float(v):.1e}")
    json.dump({"set": key, "degree": int(top), "sum of squares in double precision": best[0], "V with 60 digits": f"{float(v):.1e}", "light pair": list(light), "starts, zeros": [int(starts), int(hits)], "vevs": {a: [float(z.real), float(z.imag)] for a, z in zip(names, x, strict=True)}}, open(out, "w"))


if __name__ == "__main__":
    main(*sys.argv[1:])

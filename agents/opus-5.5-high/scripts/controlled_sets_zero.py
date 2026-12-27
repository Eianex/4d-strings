# ruff: noqa: E501
r"""Zeros of F and D on a support with every vev below a bound, for several draws of the coefficients, and their stability when W gets more degrees (task controlled-sets, part 3).

Run: python FILE LABELS.pkl SCAN.jsonl LINE DEGREE MORE LARGEST SEEDS STARTS OUT.json      DEGREE: W in the first solution; MORE: degrees added one by one by continuation; LARGEST: upper bound of every vev in the start search
"""

import json
import sys
import time

import m1_m4_vacuum as mv
import mpmath as mp
import numpy as np
import scipy.sparse as sp
from controlled_sets_point import NoTable  # noqa: F401  (replaces the table of exact coefficients)
from scipy.optimize import least_squares


class Zero(mv.Zero):
    """Zero of m1_m4_vacuum with equations that may have no term yet (weight 0), and sums as matrix products."""

    def every(self, y):
        n = len(y) // 2
        if getattr(self, "sum_", None) is None or self.sum_.shape != (self.ne, len(self.r)):
            self.sum_ = sp.csr_matrix((np.ones(len(self.r)), (self.r, np.arange(len(self.r)))), shape=(self.ne, len(self.r)))
        w = np.exp(self.e @ (y[:n] + 1j * y[n:])) * self.val * self.w
        f, s = self.sum_ @ w, self.sum_ @ np.abs(w)
        a, b = self.sum_ @ (w[:, None] * self.e), self.sum_ @ (np.abs(w)[:, None] * self.e)
        s = np.where(s > 0, s, 1.0)
        u, v = a / s[:, None] - (f / s / s)[:, None] * b, 1j * a / s[:, None]
        d, j = self.d(y)
        f = f / s
        return np.r_[f.real, f.imag, 30 * d], np.vstack([np.c_[u.real, v.real], np.c_[u.imag, v.imag], 30 * j])


def series(p, y, on=None):
    """Largest over the F of (sum of |terms| of degree k) / (sum of |terms| of all degrees up to k), and the plain sums, by degree."""
    n = len(y) // 2
    w = np.abs(np.exp(p.e @ y[:n]) * p.val)
    keep = p.w > 0
    s = {k: np.bincount(p.r[keep & (p.k == k)], w[keep & (p.k == k)], p.ne) for k in sorted(set(p.k[keep].tolist()))}
    return {k: float(f"{v.sum():.2g}") for k, v in s.items()}


def start(p, bound, seed, nfev=250, y=None):
    """One start with every vev below BOUND: (is it a zero, sum of squares, y)."""
    n, rng = p.t.n, np.random.default_rng(seed)
    y = np.r_[np.log(rng.uniform(0.1, 0.9, n) * bound), rng.uniform(-np.pi, np.pi, n)] if y is None else np.r_[np.clip(y[:n], -15, np.log(bound) - 1e-3), y[n:]]
    r = least_squares(lambda z: p.every(z)[0], y, lambda z: p.every(z)[1], xtol=1e-14, ftol=1e-14, gtol=1e-14, max_nfev=nfev, bounds=(np.r_[np.full(n, -16), np.full(n, -60)], np.r_[np.full(n, np.log(bound)), np.full(n, 60)]))
    return 2 * r.cost < 1e-18 and r.x[:n].min() > np.log(1e-5), 2 * r.cost, r.x


def main(labels, scan, line, degree, more, largest, seeds, starts, out):
    rec = [json.loads(x) for x in open(scan)][int(line)]
    degree, more, res = int(degree), int(more), {"key": rec["key"], "on": rec["on"], "bound of the vevs": float(largest), "draws": []}
    for seed in range(int(seeds)):
        t0 = time.time()
        p = Zero(labels, rec["on"], degree, 1 + seed, use=False)      # the same seed gives the same coefficients of low degree at every DEGREE
        n, o, cost = p.t.n, {"seed": seed, "zero": False}, []
        for s in range(int(starts)):
            ok, c, y = start(p, float(largest), 100 * seed + s)
            cost.append(float(f"{c:.1e}"))
            if ok:
                break
        o |= {"sums of squares of the starts": cost, "equations": p.ne}
        if ok:
            y = p.small(y, steps=60)
            V, y = p.sharp(y)
            x = np.exp(y[:n])
            o |= {"zero": True, "V": mp.nstr(V, 4), "largest": float(x.max()), "median": float(np.median(x)), "least": float(x.min()), "series": series(p, y), "flat": p.flat(y), "vevs": [[float(y[i]), float(y[n + i])] for i in range(n)], "then": []}
            for k in range(degree + 1, degree + more + 1):
                p = Zero(labels, rec["on"], k, 1 + seed, use=False)
                p.w = (p.k < k).astype(float)
                u, w = mv.grow(p, y) if (p.k == k).any() else (y, 1.0)
                if u is None:                                      # an equation that had no term before: solved again from the old zero with everything on
                    p.w[:] = 1
                    ok, w, u = start(p, max(float(largest), 1.2 * np.exp(y[:n].max())), 0, 600, y)
                    u = u if ok else None
                if u is None:
                    o["then"].append({"degree": k, "lost at weight": float(w)})
                    break
                f = np.exp(np.abs(u[:n] - y[:n]))
                V, y = p.sharp(u)
                o["then"].append({"degree": k, "equations": p.ne, "V": mp.nstr(V, 4), "largest factor": float(f.max()), "median factor": float(np.median(f)), "largest": float(np.exp(y[:n].max())), "series": series(p, y), "flat": p.flat(y), "vevs": [[float(y[i]), float(y[n + i])] for i in range(n)]})
        res["draws"].append(o)
        print({k: v for k, v in o.items() if k not in ("vevs", "then")}, *["\n      then " + str({k: v for k, v in q.items() if k != "vevs"}) for q in o.get("then", [])], f"{time.time() - t0:.0f} s", flush=True)
        json.dump(res, open(out, "w"))


if __name__ == "__main__":
    main(*sys.argv[1:])

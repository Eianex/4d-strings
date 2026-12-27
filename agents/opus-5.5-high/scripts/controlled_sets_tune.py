# ruff: noqa: E501
r"""Forces along the flat directions of a controlled zero: the vevs move on the space of zeros of F and D until the masses of the extra pairs join the couplings (task controlled-sets, part 3).

F and D stay solved (Newton after every step); no coefficient is changed; the flat directions are numbers that nothing in this calculation fixes: they are chosen, and counted as such.
Run: python FILE LABELS.pkl SCAN.jsonl LINE DEGREE LARGEST SEED STARTS MASS_VEVS SECONDS OUT.json [M_S least, GeV] [TAIL]      TAIL: degree to which W is read for the F that this set cannot cancel; the walk also lowers them to what a gravitino mass of 3 M_S leaves (F = sqrt(3) m M_P)
"""

import json
import sys
import time

import a2cubed_28_joint as jt
import m1_m4_physics as ph
import mpmath as mp
import numpy as np
from controlled_sets_point import GEV
from controlled_sets_zero import Zero, series, start
from generic_count_lib import reduce


class Masses:
    """Mass matrices as functions of the logs of the vevs."""

    def __init__(self, p, draw, most):
        self.p, self.n = p, p.t.n
        q = ph.Physics(None, None, None, draw, False, p)
        m, b = p.ct.m, p.ct.m.lattice(p.t.on)
        red = lambda v: reduce(b, v)  # noqa: E731
        self.b = {}
        for k, (r, s) in p.ct.blocks.items():
            e, co, at = [], [], []
            for i, x in enumerate(r):
                for j, y in enumerate(s):
                    if red(m.x[x] + m.x[y]) != red(m.t):
                        continue
                    for d in range(most + 1):
                        for w in p.t.rows([x, y], d):
                            e.append(np.bincount(np.asarray(w, int), minlength=self.n))
                            co.append(q.coef([x, y, *(p.t.on[z] for z in w)], 2))
                            at.append((i, j))
            n = len(r) - len(ph.eaten(q, k, 0))
            self.b[k] = (np.array(e, float).reshape(-1, self.n), np.array(co), np.array(at, int).reshape(-1, 2), (len(r), len(s)), n - (k == "L"))

    def __call__(self, y):
        out = {}
        for k, (e, co, at, sh, n) in self.b.items():
            z = np.zeros(sh, complex)
            if len(co):
                np.add.at(z, (at[:, 0], at[:, 1]), co * np.exp(e @ (y[: self.n] + 1j * y[self.n :])))
            s = np.linalg.svd(z * (2 if k in "8W" else 1), compute_uv=False)
            out[k] = np.r_[s, np.zeros(max(0, n - len(s)))][:n] * GEV
        return out


def forces(fo, ms, least):
    """(miss, 1/alpha_string, m_S) on the grid, partners at LEAST or higher."""
    f = fo.f0.copy()
    for k, v in ms.items():
        if len(v):
            f = f - fo.shift("T" if k == "W" else k, np.log(np.maximum(v, 3e3)))
    a = np.abs(f).max(2)
    a[:, jt.FMS < least] = 99
    i, j = np.unravel_index(a.argmin(), a.shape)
    return float(a[i, j]), float(fo.x[i]), float(jt.FMS[j])


class Tail:
    """F of the fields without equation at the degree of the solution, W to a higher degree."""

    def __init__(self, p, big):
        self.n, old = p.t.n, set(p.rows)
        k = np.array([big.rows[r] not in old for r in big.r])
        self.e, self.v, self.r, self.m = big.e[k], big.val[k], big.r[k], big.ne

    def __call__(self, y):
        w = np.exp(self.e @ (y[: self.n] + 1j * y[self.n :])) * self.v
        return float(np.sqrt((np.abs(np.bincount(self.r, w.real, self.m) + 1j * np.bincount(self.r, w.imag, self.m)) ** 2).sum()))


def walk(p, ma, fo, y, bound, least, seconds, rng, want=0.35, tail=None):
    """Down the miss on the space of zeros: gradient by differences on the flat directions, Newton after every step."""
    t0, n, rate = time.time(), p.t.n, 0.5

    def cost(y):
        g, _, ms = forces(fo, ma(y), least)
        if tail:
            g += 0.3 * max(0, np.log10(tail(y) * GEV**2 / (3**0.5 * 3 * ms * 2.4e18)))
        return g + 20 * max(0, y[:n].max() - np.log(bound)) + 0.2 * np.maximum(np.log(1e-4) - y[:n], 0).sum()

    now = cost(y)
    while time.time() - t0 < seconds and now > want:
        _, s, w = np.linalg.svd(p.every(y)[1])
        null = w[int((s > 1e-8 * s[0]).sum()) :]
        g = np.array([cost(y + 0.02 * a) - now for a in null]) / 0.02
        if rng.random() < 0.3 or np.abs(g).max() < 1e-3:
            g = rng.normal(size=len(null))
        d = null.T @ g
        new = p.newton(y - rate * d / np.abs(d).max())
        c = cost(new) if new is not None else 9e9
        if c < now - 1e-6:
            y, now, rate = new, c, min(1.5, 1.5 * rate)
        else:
            rate = rate / 2 if rate > 0.02 else 0.7
    return now, y


def main(labels, scan, line, degree, largest, seed, starts, most, seconds, out, least=3e3, far=0):
    rec = [json.loads(x) for x in open(scan)][int(line)]
    p = Zero(labels, rec["on"], int(degree), 1 + int(seed), use=False)
    tail = Tail(p, Zero(labels, rec["on"], int(far), 1 + int(seed), use=False)) if int(far) else None
    ma, fo, n = Masses(p, 100 + int(seed), int(most)), jt.Forces(), p.t.n
    res, t0 = {"key": rec["key"], "on": rec["on"], "seed": int(seed), "degree": int(degree), "bound of the vevs": float(largest), "points": []}, time.time()
    for s in range(int(starts)):
        ok, c, y = start(p, float(largest), 1000 * int(seed) + s)
        y = p.newton(y) if ok else None
        if y is None:
            print("start", s, f"no zero, {c:.1e}", flush=True)
            continue
        a = forces(fo, ma(y), float(least))
        c, y = walk(p, ma, fo, y, float(largest), float(least), float(seconds), np.random.default_rng(s), tail=tail)
        V, y = p.sharp(y)
        m = ma(y)
        o = {"start": s, "V": mp.nstr(V, 4), "miss before": a[0], "miss": forces(fo, m, float(least)), "masses, GeV": {k: [float(f"{x:.2g}") for x in v] for k, v in m.items() if len(v)}, "largest": float(np.exp(y[:n].max())), "F left over, GeV as a gravitino mass": tail(y) * GEV**2 / 3**0.5 / 2.4e18 if tail else None,
             "least": float(np.exp(y[:n].min())), "series": series(p, y), "flat": p.flat(y), "vevs": [[float(y[i]), float(y[n + i])] for i in range(n)]}
        res["points"].append(o)
        print({k: v for k, v in o.items() if k != "vevs"}, f"{time.time() - t0:.0f} s", flush=True)
        json.dump(res, open(out, "w"))


if __name__ == "__main__":
    main(*sys.argv[1:])

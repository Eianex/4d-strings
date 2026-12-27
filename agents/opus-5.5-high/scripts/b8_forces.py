# ruff: noqa: E501
"""Forces of B8CDD4279DA2 at one and two loops with its own string thresholds (task b8-hidden, points 3 and 5).

Running: a2cubed_two_loops.py. Fermions of a pair enter at its mass M, scalars at max(M, m_S). Natural mass of a copy whose effective order is k: U eps^k, never above
M_s, with U = 1.22e18 g_st and M_s = 5.27e17 g_st GeV. Orders: data/b8_orders.json, the lowest possible with the protecting Z3 (no vacuum can make the pairs heavier).
free    one free mass for each type: least miss and window of x for each m_S, floors of the coloured pairs 2.5 TeV or 1e16 GeV
count   least miss against the number n of copies with a chosen mass, for each m_S, with eps free in [0.03, 0.6]; the rest natural, or at M_s. Resumes.
none    no chosen copy, random coefficients between 1/3 and 3 in every natural mass: least miss over (x, eps, m_S)
Invented contents: b8_invent.py.
Run: python FILE OUT.json [free count none]
"""

import itertools
import json
import sys
import time
from math import log, pi
from pathlib import Path

import a2cubed_two_loops as a
import numpy as np
from a2cubed_two_loops_heavy import Heavy
from b8_thresholds import guard
from scipy.optimize import linprog

ROOT = Path(__file__).resolve().parents[1] / "data"
CONTENT = {"d": 5, "L": 6, "e": 3, "Q": 2, "u": 1}
DELTA = (-7.79885533, -7.59485167, -7.98616648)
ORDERS = {"d": (2, 2, 2, 3, 7), "L": (1, 1, 2, 3, 3, 4), "e": (1, 1, 2), "Q": (1, 3), "u": (2,)}
SEVEN = ORDERS | {"Q": (1, 7)}  # protected-two: with F = 0 the second Q pair has no mass up to six vevs
FLOOR = {"d": 2.5e3, "Q": 2.5e3, "u": 2.5e3, "L": 1e3, "e": 1e3}
LU = log(1.22e18 / 5.27e17)
XMIN, XMAX = 4 * pi / 1.5**2, 25.0
GRID = 10.0 ** np.arange(3, 13)


class Tower(a.Model):
    """Steps: superpartners, then fermions and scalars of each group (type, number)."""

    def __init__(self, groups, delta=DELTA, loops=2, **kw):
        super().__init__(content={}, delta=delta, loops=loops, steps=2, **kw)
        self.groups = groups
        ev = [(self.b[0], self.bb[0], self.gy[0])]
        for s in "fs":
            for t, n in groups:
                r = list(a.EXTRA[t])
                ev.append(tuple(n * v for v in a.piece(*r, s)))
        self.b, self.bb, self.gy = (np.array([e[i] for e in ev]) for i in range(3))
        self.has = {k: np.r_[v[:1], np.zeros(2 * len(groups), bool)] for k, v in self.has.items()}

    def at(self, x, ms, logm):
        """F_a at rows of x, ln m_S, ln M (points, groups)."""
        x, ms, logm = np.atleast_1d(x), np.atleast_1d(ms)[:, None], np.atleast_2d(logm)
        end = self.end(x)
        steps = np.hstack([ms, logm, np.maximum(logm, ms)])
        if self.loops == 1:
            steps = np.minimum(steps, end[:, None])
            inv = self.y0[:3] - (a.SM[0] * (end - self.t0)[:, None] + (end[:, None] - steps) @ self.b) / 2 / pi
        else:
            inv = self.run(end, steps)[:, :3]
        return inv - self.k * x[:, None] - self.shift


def groups_of(orders, chosen=()):
    """Natural groups [(type, number, order)] after taking off the chosen copies, and the chosen ones."""
    left = {t: sorted(o) for t, o in orders.items()}
    for t, k in chosen:
        left[t].remove(k)
    out = []
    for t, o in left.items():
        out += [(t, o.count(k), k) for k in sorted(set(o))]
    return out


class Fit:
    def __init__(self, orders, chosen, loops, delta=DELTA, heavy=False, floor=None, coef=None):
        self.nat = groups_of(orders, chosen)
        self.ch = list(chosen)
        self.k = np.array([k for _, _, k in self.nat], float)
        self.c = np.zeros(len(self.nat)) if coef is None else coef
        self.t = Tower([(t, n) for t, n, _ in self.nat] + [(t, 1) for t, _ in self.ch], delta, loops)
        fl = floor or FLOOR
        self.lo = np.array([log(fl[t]) for t, _ in self.ch])
        self.heavy = heavy

    def f(self, x, ms, e, m):
        """x, ln m_S, ln eps: (n); m: (n, chosen) as fractions 0..1 between floor and M_s."""
        end = self.t.end(x)[:, None]
        nat = np.repeat(end, len(self.k), 1) if self.heavy else np.minimum(end, end + LU + e[:, None] * self.k + self.c)
        ch = self.lo + m * (end - self.lo)
        return self.t.at(x, ms, np.hstack([nat, ch]))

    def best(self, ms, eps, starts=6):
        """Least largest |F| over x, the chosen masses (fractions of the logarithm between floor and M_s) and, if eps is a pair, eps:
        sequential linear programmes from the best points of a one-loop grid. (miss, x, eps, masses)."""
        n = len(self.ch)
        es = np.linspace(log(eps[0]), log(eps[1]), 10) if isinstance(eps, tuple) else np.array([log(eps)])
        ax = np.meshgrid(np.linspace(XMIN, 20, 12), es, *[np.linspace(0, 1, 7 if n < 3 else 4)] * n, indexing="ij")
        p = np.stack([v.ravel() for v in ax], 1)
        one = self if self.t.loops == 1 else self.one()
        v = np.abs(one.f(p[:, 0], np.full(len(p), log(ms)), p[:, 1], p[:, 2:])).max(1)
        lo, hi = np.array([XMIN, es[0], *[0.0] * n]), np.array([XMAX, es[-1], *[1.0] * n])
        h = np.array([1e-3, 1e-3, *[1e-4] * n])
        order, seen, top = np.argsort(v), [], None
        for i in order:  # starting points that are not neighbours
            if any(np.abs((p[i] - q) / [4.0, 0.8, *[0.35] * n]).max() < 1 for q in seen):
                continue
            seen.append(p[i])
            r = self.descend(ms, p[i].copy(), lo, hi, h)
            if top is None or r[0] < top[0]:
                top = r
            if top[0] < 1e-3 or len(seen) == starts:
                break
        val, z = top
        end = float(self.t.end(z[0]))
        return val, float(z[0]), float(np.exp(z[1])), [float(np.exp(b + u * (end - b))) for b, u in zip(self.lo, z[2:], strict=True)]

    def descend(self, ms, z, lo, hi, h, it=25):
        m, r = len(z), np.array([3.0, 0.5, *[0.3] * (len(z) - 2)])
        val, last = np.inf, None
        for _ in range(it):
            step = np.where(z + h > hi, -h, h)
            q = np.vstack([z, z + np.diag(step)])
            f = self.f(q[:, 0], np.full(m + 1, log(ms)), q[:, 1], q[:, 2:])
            now = float(np.abs(f[0]).max())
            if now < val - 1e-5:
                val, keep = now, z
            else:
                r = r / 3
                if r[0] < 0.02 or val < 1e-4:
                    break
                z, (f, j) = keep, last
            if now <= val:
                j = ((f[1:] - f[0]) / step[:, None]).T
                last = f, j
            s = linprog(np.r_[np.zeros(m), 1], np.block([[j, -np.ones((3, 1))], [-j, -np.ones((3, 1))]]), np.r_[-f[0], f[0]],
                        bounds=[*zip(np.maximum(lo - z, -r), np.minimum(hi - z, r), strict=True), (0, None)], method="highs")  # fmt: skip
            if s.status:
                break
            z = np.clip(z + s.x[:m], lo, hi)
        return val, keep

    def one(self):
        o = object.__new__(Fit)
        o.__dict__ |= self.__dict__
        o.t = Tower(self.t.groups, self.t.shift * 4 * pi / self.t.k, 1)
        return o


def show(ch, r):
    return {"miss": round(r[0], 3), "x": round(r[1], 2), "eps": round(r[2], 3), "chosen": [f"{t} (k={k}): {m:.1e}" for (t, k), m in zip(ch, r[3], strict=True)]}


def free():
    out = {"delta": DELTA, "check: thresholds of content 28, its published least x, largest x (9.565, 10.354)": None}
    w = a.Model().window(masses=False)
    out["check: thresholds of content 28, its published least x, largest x (9.565, 10.354)"] = w["x"]
    print(w["x"], flush=True)
    for name, fl in (("colour >= 2.5 TeV", {t: 2.5e3 for t in "dQu"}), ("colour >= 1e16 GeV", {})):
        for loops in (1, 2):
            for ms in GRID:
                m = Heavy(ms, content=CONTENT, delta=DELTA, floors=fl, loops=loops)
                m.xmin = XMIN
                v, z = m.solve()
                r = {"miss": round(v, 4), **a.gev(m.names, z)}
                if v < 1e-3:
                    w = m.window(masses=False)
                    r["window of x"] = w and [u and round(u, 2) for u in w["x"]]
                out[f"{name}, {loops} loop, m_S {ms:.0e}"] = r
                print(name, loops, f"{ms:.0e}", r, flush=True)
    return out


def least(orders, loops, ms, eps, heavy=False, most=3, delta=DELTA, goal=1e-3):
    """[best fit with n chosen copies], n = 0, 1, ... until `goal`. Copies are ranked at one loop, the best ten go to the wanted loop."""
    out = []
    for n in range(most + 1):
        cs = sorted(set(itertools.combinations([(t, k if not heavy else 0) for t, o in orders.items() for k in o], n)))
        od = orders if not heavy else {t: (0,) * len(o) for t, o in orders.items()}
        r = []
        for c in cs:
            r.append((Fit(od, c, 1, delta, heavy).best(ms, eps, starts=2), c))
        r.sort(key=lambda z: z[0][0])
        if loops == 2:
            r = sorted(((Fit(od, c, 2, delta, heavy).best(ms, eps, starts=2), c) for _, c in r[:6]), key=lambda z: z[0][0])
        out.append({"n": n, "within 0.5": sum(v[0] <= 0.5 for v, _ in r), "of": len(cs), "tried at two loops": len(r) if loops == 2 else 0, **show(r[0][1], r[0][0])})
        if r[0][0][0] < goal:
            break
    return out


def count(path):
    old = json.loads(path.read_text(encoding="utf8"))
    out = old.setdefault("count", {})
    for name, od, heavy, eps in (
        ("rest at M_s", ORDERS, True, 1.0),
        ("lowest orders, eps free", ORDERS, False, (0.03, 0.6)),
        ("second Q at order 7, eps free", SEVEN, False, (0.03, 0.6)),
    ):
        for loops in (1, 2):
            for ms in GRID:
                if f"{name}, {loops} loop, m_S {ms:.0e}" in out:
                    continue
                r = least(od, loops, ms, eps, heavy, most=2)
                out[f"{name}, {loops} loop, m_S {ms:.0e}"] = r
                print(name, loops, f"{ms:.0e}", *(f"n={v['n']} miss {v['miss']} x {v['x']} eps {v['eps']} {v['chosen']} ({v['within 0.5']}/{v['of']})" for v in r), sep=" | ", flush=True)
                path.write_text(json.dumps(old, indent=1) + "\n", encoding="utf8", newline="\n")
    return out


def none(path, draws=2000, seed=7130):
    """One loop for all draws (grid of x, eps, m_S), two loops for the best ten on the same grid around their best point."""
    rng, out = np.random.default_rng(seed), {}
    for name, od in (("lowest orders", ORDERS), ("second Q at order 7", SEVEN)):
        f = Fit(od, (), 1)
        each = [(t, 1, k) for t, n, k in f.nat for _ in range(n)]  # one coefficient for each copy
        f.nat, f.k = each, np.array([k for *_, k in each], float)
        ax = np.meshgrid(np.linspace(XMIN, 20, 25), np.linspace(log(0.03), log(0.6), 13), np.log(GRID), indexing="ij")
        x, e, ms = (v.ravel() for v in ax)
        res = []
        t = {n: Tower([(q, 1) for q, *_ in each], DELTA, n) for n in (1, 2)}
        for d in range(draws + 1):
            f.c = np.zeros(len(each)) if not d else rng.uniform(-log(3), log(3), len(each))
            f.t = t[1]
            v = np.abs(f.f(x, ms, e, np.zeros((len(x), 0)))).max(1)
            i = int(np.argmin(v))
            res.append((float(v[i]), d, i, f.c))
        m = np.array([r[0] for r in res[1:]])
        two = []
        for v, _, i, c in sorted(res[1:], key=lambda r: r[0])[:10]:
            f.c, f.t = c, t[2]
            j = np.flatnonzero((np.abs(x - x[i]) < 3) & (np.abs(e - e[i]) < 0.6) & (np.abs(ms - ms[i]) < 5))
            w = np.abs(f.f(x[j], ms[j], e[j], np.zeros((len(j), 0)))).max(1)
            k = j[int(np.argmin(w))]
            two.append({"one loop": round(v, 3), "two loops": round(float(w.min()), 3), "x": round(float(x[k]), 2), "eps": round(float(np.exp(e[k])), 3), "m_S": f"{np.exp(ms[k]):.0e}"})
        out[name] = {"coefficients 1": round(res[0][0], 3), "draws": draws, "least": round(float(m.min()), 3), "median": round(float(np.median(m)), 3),
                     "within 0.5": int((m <= 0.5).sum()), "within 1": int((m <= 1).sum()), "best ten": two}  # fmt: skip
        print(name, json.dumps(out[name]), flush=True)
    return out


def main(path, *parts):
    guard(119)
    p = Path(path)
    res = json.loads(p.read_text(encoding="utf8")) if p.exists() else {}
    for part in parts:
        t = time.time()
        got = globals()[part](*([] if part == "free" else [p]))
        res = json.loads(p.read_text(encoding="utf8")) if p.exists() else {}
        res[part] = got
        p.write_text(json.dumps(res, indent=1) + "\n", encoding="utf8", newline="\n")
        print("==", part, f"{time.time() - t:.0f} s", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])

"""Content 28 with heavy superpartners: least two-loop miss against the superpartner scale m_S.

A pair lighter than m_S enters as fermions at its mass and scalars at m_S. Ranges: section
"Supercompañeras pesadas" of local-a2cubed-two-loops.md, written before running.
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE OUT.json [curve weak orders top higgs copies]
"""

import json
import sys
import time
from itertools import product
from math import exp, log, pi
from pathlib import Path

import a2cubed_two_loops as a
import numpy as np
from a2cubed_two_loops import M28, Model, gev, inputs

ORDER = {"d": 4, "L": 4, "e": 3, "6": 3, "T": 5}
FLOORS = {"C": {}, "D": {"6": 2.5e3}, "E": {"6": 2.5e3, "d": 1e15}, "B": {"6": 2.5e3, "d": 2.5e3}}
GRID = 10 ** np.arange(3, 13.1, 0.5)


class Heavy(Model):
    """Variables: susy (fixed) and one mass for each type; steps: susy, fermions, scalars."""

    def __init__(self, ms, content=M28, **kw):
        kw = {"fix": {"susy": ms}, "susy_hi": 1e14, **kw}
        super().__init__(content=content, **kw)
        kinds = [(t, n) for _, _, t, n in self.items[1:]]
        for k, i in (("b", 0), ("bb", 1), ("gy", 2)):
            v = [getattr(self, k)[0]]
            for s in "fs":
                v += [n * a.piece(*a.EXTRA[t], s)[i] for t, n in kinds]
            setattr(self, k, np.array(v))
        self.has = {k: np.r_[v[:1], np.zeros(2 * len(kinds), bool)] for k, v in self.has.items()}

    def steps_at(self, z):
        return np.hstack([z[:, 1:], np.maximum(z[:, 2:], z[:, 1:2])])

    def miss(self, z):
        return self.state(z)[:, :3] - self.k * np.atleast_2d(z)[:, :1] - self.shift

    def state(self, z):
        z = np.atleast_2d(z)
        return self.run(self.end(z[:, 0]), self.steps_at(z))


def row(m):
    v, z = m.solve()
    return {"miss": round(v, 4), **gev(m.names, z)}, z


def curve():
    out = {}
    for f, fl in FLOORS.items():
        for ms in GRID:
            out[f"{f} {ms:.1e}"] = row(Heavy(ms, floors=fl))[0]
    return out


def weak():
    """The same with g_st <= 1.5 (x >= 5.585), and the ranges of the masses where a fit exists."""
    out = {}
    for f, fl in FLOORS.items():
        for ms in GRID[::2]:
            m = Heavy(ms, floors=fl)
            m.xmin = 4 * pi / 1.5**2
            r, _ = row(m)
            if r["miss"] < 1e-3:
                w = m.window()
                r = {"miss": r["miss"], "window: x, log10 M": {k: [u and round(u, 2) for u in v] for k, v in w.items() if k != "susy"}}  # fmt: skip
            out[f"{f} {ms:.0e}"] = r
    return out


def orders():
    out = {}
    for ms in GRID:
        m = Heavy(ms, level="A")
        k = np.array([ORDER[t] for t in m.names[1:]])
        x, e = np.meshgrid(np.arange(3, 30, 0.25), np.linspace(log(0.05), 0, 90), indexing="ij")
        x, e = x.ravel(), e.ravel()
        end = m.end(x)
        z = np.column_stack([x, np.full(len(x), log(ms)), end[:, None] + e[:, None] * k])
        miss = np.abs(m.miss(z)).max(1)
        res = {}
        for f, fl in FLOORS.items():
            lo = np.array([Heavy(ms, floors=fl).lo[1:]])
            ok = np.where((z[:, 2:] >= lo - 1e-9).all(1), miss, 1e9)
            i = int(np.nanargmin(ok))
            best = (9e9,)
            for u in np.linspace(log(0.05), 0, 25):
                h = Heavy(ms, floors=fl)
                top = float(h.end(10.0)) + k * u
                h.lo[1:] = np.maximum(h.lo[1:], top - log(3))
                h.hi[1:] = top + log(3)
                if (h.lo > h.hi).any() or (h.lo[1:] > float(h.end(12.0))).any():
                    continue
                s = h.solve(z=np.r_[10.0, h.lo[0], np.minimum((h.lo[1:] + h.hi[1:]) / 2, h.end(12.0))])
                if s and s[0] < best[0]:
                    best = (s[0], exp(u), gev(h.names, s[1]))
            res[f] = {"c = 1: miss, eps, x": [round(float(ok[i]), 2), round(exp(e[i]), 3), float(x[i])],
                      "c in [1/3, 3]: miss, eps": [round(best[0], 3), round(best[1], 3)] if len(best) > 1 else None,
                      "at": best[-1] if len(best) > 1 else None}  # fmt: skip
        out[f"{ms:.1e}"] = res
    return out


def with_top(ms, fl, which, mt=172.6):
    """Refit with tan beta fixed by y_t(M_s) = 1.12 g."""
    tb, note = 3.0, ""
    for _ in range(4):
        r, z = row(Heavy(ms, floors=fl, tanb=tb, start=inputs(mt=mt)))

        def ratio(t, z=z):
            y = Heavy(ms, floors=fl, tanb=t, start=inputs(mt=mt)).state(z)[0]
            g = np.sqrt(4 * pi / (y[1] if which == "g_2" else z[0]))
            return y[3] / g

        lo, hi = 1.0, 50.0
        if not ratio(lo) >= 1.12:
            note = f"tan beta = 1 gives only y_t = {ratio(lo):.2f} g"
            tb = 1.0
        else:
            for _ in range(30):
                mid = (lo * hi) ** 0.5
                lo, hi = (mid, hi) if not ratio(mid) < 1.12 else (lo, mid)
            tb = hi
    return {**r, "tan beta": round(tb, 3), "note": note}


def top():
    return {f"{which} {f} {ms:.1e}": with_top(ms, FLOORS[f], which)
            for which in ("g_2", "g_st") for f in "CD" for ms in GRID}  # fmt: skip


def quartic(ts, mt=172.6, mh=125.2, a3=0.118):
    """(lambda, g_2^2 + g_Y^2) of the Standard Model at ln scales ts; two loops, eqs. (96)-(101) of 1307.3536."""
    t0, y0 = inputs(a3, mt)
    m = Model(content={}, susy=False, start=(t0, y0))
    n = 2400
    grid = np.linspace(t0, log(1.3e19), n + 1)
    s = m.run(grid, np.zeros((n + 1, 0)), full=False)
    g3, g2, gy = (4 * pi / s[:, :3]).T
    g1, yt = 5 / 3 * gy, s[:, 3] ** 2
    lam = np.empty(n + 1)
    lam[0] = 0.12604 + 0.00206 * (mh - 125.15) - 0.00004 * (mt - 173.34)

    def beta(v, i):
        a3_, a2, a1, y = ((u[i] if isinstance(i, int) else (u[i[0]] + u[i[1]]) / 2) for u in (g3, g2, g1, yt))
        one = v * (12 * v + 6 * y - 9 / 2 * a2 - 9 / 10 * a1) - 3 * y**2 + 9 / 16 * a2**2 + 27 / 400 * a1**2 + 9 / 40 * a2 * a1  # fmt: skip
        two = v**2 * (-156 * v - 72 * y + 54 * a2 + 54 / 5 * a1)
        two += v * y * (-3 / 2 * y + 40 * a3_ + 45 / 4 * a2 + 17 / 4 * a1)
        two += v * (-73 / 16 * a2**2 + 1887 / 400 * a1**2 + 117 / 40 * a2 * a1)
        two += y**2 * (15 * y - 16 * a3_ - 4 / 5 * a1)
        two += y * (-9 / 8 * a2**2 - 171 / 200 * a1**2 + 63 / 20 * a2 * a1)
        two += 305 / 32 * a2**3 - 3411 / 4000 * a1**3 - 289 / 160 * a2**2 * a1 - 1677 / 800 * a2 * a1**2
        return 2 * (one / 16 / pi**2 + two / (16 * pi**2) ** 2)

    h = grid[1] - grid[0]
    for i in range(n):
        v = lam[i]
        k1 = beta(v, i)
        k2 = beta(v + h / 2 * k1, (i, i + 1))
        k3 = beta(v + h / 2 * k2, (i, i + 1))
        lam[i + 1] = v + h / 6 * (k1 + 2 * k2 + 2 * k3 + beta(v + h * k3, i + 1))
    return np.interp(ts, grid, lam), np.interp(ts, grid, g2 + gy)


def higgs(res):
    out = {"control: lambda(1.22e19), inputs of 1307.3536 (there -0.0143)":
           float(quartic([log(1.2209e19)], 173.34, 125.15, 0.1184)[0][0])}  # fmt: skip
    for mt in (172.0, 172.6, 173.2):
        v, g = quartic(np.log(GRID), mt)
        rows = {}
        for ms, q, gg in zip(GRID, v, g, strict=True):
            c2 = q / (gg / 8)
            r = {"lambda": round(float(q), 5), "largest at tree level": round(float(gg / 8), 5), "allowed": bool(0 <= c2 <= 1)}
            if 0 <= c2 <= 1:
                r["tan beta wanted by the quartic"] = round(float(((1 + c2**0.5) / (1 - c2**0.5)) ** 0.5), 3)
            t = res.get("top", {})
            for w in ("g_2", "g_st"):
                if f"{w} C {ms:.1e}" in t:
                    r[f"tan beta from y_t = 1.12 {w}"] = t[f"{w} C {ms:.1e}"]["tan beta"]
            rows[f"{ms:.1e}"] = r
        out[f"M_t = {mt}"] = rows
    return out


def copies():
    out = {}
    for f in "CD":
        for ms in (1e9, 1e10, 1e11):
            full = Heavy(ms, floors=FLOORS[f]).solve()[0]
            least = {"all free": round(full, 4)}
            for n in range(11):
                if full > 0.5:
                    break
                r = []
                for c in product(range(2), range(10), range(2), range(9), range(8)):
                    if sum(c) == n:
                        e = {t: k for t, k in zip(M28, c, strict=True) if k}
                        m = Heavy(ms, content=e, floors=FLOORS[f])
                        v, z = m.solve()
                        r.append((v, e, gev(m.names, z)))
                r.sort(key=lambda q: q[0])
                for tol in (0.5, 1e-3):
                    if r and r[0][0] <= tol and str(tol) not in least:
                        least[str(tol)] = {"copies": n, "best": r[0]}
                if "0.001" in least:
                    break
            out[f"{f} {ms:.0e}"] = least
            print(f, ms, json.dumps(least), flush=True)
    return out


if __name__ == "__main__":
    path = Path(sys.argv[1])
    res = json.loads(path.read_text(encoding="utf8")) if path.exists() else {}
    for part in sys.argv[2:] or ["curve", "weak", "orders", "top", "higgs", "copies"]:
        t = time.time()
        res[part] = higgs(res) if part == "higgs" else globals()[part]()
        path.write_text(json.dumps(res, indent=1) + "\n", encoding="utf8", newline="\n")
        print("==", part, f"{time.time() - t:.0f} s")
        for k, v in res[part].items():
            print(k, "|", json.dumps(v), flush=True)

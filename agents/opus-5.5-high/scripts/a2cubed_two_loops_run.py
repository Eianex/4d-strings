# ruff: noqa: E501
"""All tables of local-a2cubed-two-loops.md. Definitions and criterion: that report; engine: a2cubed_two_loops.py.

Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE SCAN.json OUT.json [part ...]
SCAN: a2cubed_thresholds_scan.json of branch local-a2cubed-thresholds (contents and thresholds of 26, 66).
Parts: loops vary spectra copies tuned count demand others. Each part is written as soon as it is done.
"""

import json
import sys
import time
from ast import literal_eval
from itertools import combinations, product
from math import exp, log, pi
from pathlib import Path

import a2cubed_two_loops as a
import numpy as np
from a2cubed_two_loops import D28, M28, OLD, Model, gev, inputs

SEED = 6810


def short(w):
    if not w:
        return w
    return {k: [u and round(u, 3) for u in v] for k, v in w.items()}


def fit(masses=True, **kw):
    m = Model(**kw)
    s = m.solve()
    out = {"least miss": round(s[0], 4), "at": gev(m.names, s[1])}
    if s[0] < 1e-3:
        out["window: x, log10 M"] = short(m.window(masses))
    return out


def loops():
    out = {}
    for lev in "CBA":
        for tag, kw in (
            ("one loop, old inputs", {"loops": 1, "start": OLD, "yukawa": False}),
            ("one loop, new inputs", {"loops": 1, "yukawa": False}),
            ("two loops, no Yukawas", {"yukawa": False}),
            ("two loops", {}),
            ("two loops, no thresholds", {"delta": (0, 0, 0)}),
        ):
            out[f"{lev}, {tag}"] = fit(level=lev, masses=lev == "C", **kw)
    for f in (1e15, 3e15, 6e15, 1.5e16, 1.8e16, 2e16):
        out[f"C with colour floor {f:.1e}"] = fit(coloured=f)
    return out


def vary():
    out = {}
    for s in (-2, -1, 1, 2):
        out[f"alpha_3 {s:+d} sigma"] = fit(start=inputs(a3=0.118 + s * 0.0009))
    for d in (-0.6, 0.6):
        out[f"M_t {d:+.1f} GeV"] = fit(start=inputs(mt=172.6 + d))
    for t in (2.0, 50.0):
        out[f"tan beta {t:.0f}"] = fit(tanb=t)
    for m in (3e3, 5e3, 1e4, 2e4, 3e4):
        out[f"superpartners at {m:.0e}"] = fit(fix={"susy": m})
    for i, n in enumerate(("1/alpha_3", "1/alpha_2", "1/alpha_Y")):  # unknown effects, added afterwards
        for d in (-0.3, -0.1, 0.1, 0.3):
            t, y = inputs()
            y[i] += d
            out[f"{n} {d:+.1f}"] = fit(start=(t, y))
    return out


def spectra():
    rng = np.random.default_rng(SEED)
    out = {"nine free masses, 1-10 TeV": fit(susy="nine", susy_hi=1e4)}
    wx, wt, shut, ws = [], [], [], []
    for _ in range(300):
        r = np.exp(rng.uniform(-log(3), log(3), 9))
        m = Model(susy="nine", tie={s: ("susy", log(u)) for s, u in zip(a.SPARTNERS, r, strict=True)})
        b = m.solve()
        if b[0] > 1e-3:
            shut.append(b[0])
            continue
        w = m.window([0, 1, 1 + m.names.index("T")])
        wx.append(w["x"])
        wt.append(w["T"])
        ws.append([u + float(np.log10(r).mean()) for u in w["susy"]])
    wx, wt, ws = np.array(wx), np.array(wt), np.array(ws)
    out["random ratios 1/3..3, 300 draws"] = {
        "open": len(wx), "shut, misses": np.round(shut, 3).tolist(),
        "quantiles 0, .05, .5, .95, 1 of: x low, x high, x width, T low, T high, mean superpartner high":
        [np.quantile(v, [0, 0.05, 0.5, 0.95, 1]).round(3).tolist() for v in
         (wx[:, 0], wx[:, 1], wx[:, 1] - wx[:, 0], wt[:, 0], wt[:, 1], ws[:, 1])],
    }  # fmt: skip
    return out


def centre(m):
    """Mean of the extreme points of the window, put back on F = 0 by least steps."""
    z = m.solve()[1]
    z = np.mean([m.solve(s * c, z)[1] for c in np.eye(len(z)) for s in (1, -1)], 0)
    for _ in range(6):
        f, j = m.jac(z)
        z = z - np.linalg.pinv(j) @ f
    assert np.abs(m.miss(z)).max() < 1e-6
    return z


def copies():
    out = {}
    m = Model(split=True)
    best = m.solve()
    out["free copies, least miss"] = best[0]
    out["free copies, window"] = {}
    for v in ("x", "susy", "60", "d0", "T0", "L0", "e0"):
        i = 0 if v == "x" else 1 + m.names.index(v)
        e = [m.solve(s * np.eye(len(m.names) + 1)[i], best[1]) for s in (1, -1)]
        out["free copies, window"][v] = [round(u[1][i] / (log(10) if i else 1), 3) for u in e]
    for t in "Le":
        for n in range(1, M28[t] + 1):
            tie = {f"{t}{i}": (f"{t} light" if i < n else f"{t} rest", 0.0) for i in range(M28[t])}
            m = Model(split=True, tie=tie)
            w = m.window([1 + m.names.index(f"{t} light")])
            out[f"{n} of {M28[t]} {t} pairs together, log10 M"] = short(w)
    # same geometric means, random splitting
    m = Model()
    c = centre(m)
    s = Model(split=True)
    end = float(m.end(c[0]))
    rng = np.random.default_rng(SEED)
    pts = []
    for _ in range(1000):
        z = [c[0]]
        for name, u in zip(m.names, c[1:], strict=True):
            n = M28.get(name, 1)
            if name in "Le":
                z += list(end - n * (end - u) * rng.dirichlet(np.ones(n)))
            elif name == "d":
                z += list(log(1e16) + n * (u - log(1e16)) * rng.dirichlet(np.ones(n)))
            else:
                z.append(u)
        pts.append(z)
    f = s.miss(np.array(pts))
    out["random splitting at fixed geometric means"] = {
        "point": gev(m.names, c), "largest |change| of 1/alpha_(3,2,Y)": np.abs(f).max(0).round(5).tolist(),
        "lightest L, e; heaviest d in the draws, log10": [
            float(np.array(pts)[:, [i for i, n in enumerate(["x", *s.names]) if n[0] == t]].min() / log(10)) if t != "d" else
            float(np.array(pts)[:, [i for i, n in enumerate(["x", *s.names]) if n[0] == t]].max() / log(10)) for t in "Led"],
    }  # fmt: skip
    return out


FLOORS = {
    "d and sextet >= 1e16 (variant C)": {},
    "d >= 1e16, sextet >= 2.5 TeV": {"6": 2.5e3},
    "d >= 1e15, sextet >= 2.5 TeV": {"6": 2.5e3, "d": 1e15},
    "d and sextet >= 2.5 TeV (variant B)": {"6": 2.5e3, "d": 2.5e3},
}


def tuned():
    """Least number of copies, and of types, taken below M_s; the rest sit at M_s and drop out of the running.

    n lowered copies of one type reach the same sum of logarithms as n copies at one common mass, so one
    variable for each type is enough (the two-loop dependence on the splitting is below 2e-4, part copies).
    """
    out = {}
    for tag, fl in FLOORS.items():
        for loop, kw in (("one loop", {"loops": 1, "start": OLD, "yukawa": False}), ("two loops", {})):
            for hi in (1e4,):
                opt = {"floors": fl, "susy_hi": hi, **kw}
                least = {"copies": {}, "types": {}}
                for what, top in (("types", 5), ("copies", 13)):
                    # fits with n copies contain those with fewer, so in variant C the search starts at 7
                    for n in range(7 if what == "copies" and not fl else 0, top + 1):
                        if what == "copies":
                            sets = [c for c in product(range(2), range(10), range(2), range(9), range(8)) if sum(c) == n]
                        else:
                            sets = [[M28[t] * (t in q) for t in M28] for q in combinations(M28, n)]
                        res = []
                        for c in sets:
                            m = Model(content={t: k for t, k in zip(M28, c, strict=True) if k}, **opt)
                            v, z = m.solve()
                            res.append((v, {t: k for t, k in zip(M28, c, strict=True) if k}, gev(m.names, z)))
                        res.sort(key=lambda q: q[0])
                        least[what].setdefault("least miss by number", {})[n] = round(res[0][0], 3)
                        for tol in (0.5, 1e-3):
                            ok = [q for q in res if q[0] <= tol]
                            if ok and tol not in least[what]:
                                least[what][tol] = {"least": n, "choices": len(ok), "miss": round(ok[0][0], 4),
                                                    "lowered": ok[0][1], "at": ok[0][2]}  # fmt: skip
                        if 1e-3 in least[what]:
                            break
                out[f"{tag}; {loop}; superpartners <= {hi:.0e}"] = least
                print(tag, loop, hi, json.dumps(least), flush=True)
    return out


def common(content):
    """orbit0-forces test: superpartners at 2 TeV, one mass from 2 TeV to M_s for all extras; all 1/alpha >= 1."""
    m = Model(content=content, level="A", tie={t: ("X", 0.0) for t in content}, fix={"susy": 2e3})
    x, u = np.meshgrid(np.arange(1, 40, 1.5), np.linspace(log(2e3), 41.5, 45), indexing="ij")
    z = np.stack([x.ravel(), np.full(x.size, log(2e3)), u.ravel()], 1)
    z = z[z[:, 2] <= m.end(z[:, 0])]
    y, low = m.run(m.end(z[:, 0]), z[:, 1:][:, m.of], full=True)
    f = np.abs(y[:, :3] - m.k * z[:, :1] - m.shift).max(1)
    f[~(low.min(1) >= 1)] = 1e9
    i = int(np.argmin(f))
    m.lo[1] = log(2e3)
    s = m.solve(z=z[i])
    return min((float(f[i]), z[i]), (s[0], s[1]), key=lambda q: q[0])


def count():
    rng = np.random.default_rng(SEED)
    v, z = common({k: n for k, n in M28.items() if n})
    out = {"content 28, one common mass: miss, x, M": [round(v, 3), round(z[0], 2), f"{exp(z[2]):.1e}"]}
    out["free masses: types"] = 6
    ranges = {
        "I": {"6": 1, "T": 2, "d": 12, "L": 12, "e": 12},
        "II": {"6": 1, "T": 2, "d": 12, "L": 12, "e": 12, "Q": 3, "u": 3, "8": 2},
    }
    for tag, r in ranges.items():
        rows = []
        for _ in range(1000):
            c = {t: int(rng.integers(0, n + 1)) for t, n in r.items()}
            c = {t: n for t, n in c.items() if n}
            miss = Model(content=c).solve()[0]
            one = common(c)[0] if c else 1e9
            rows.append((c, miss, one))
        miss = np.array([q[1] for q in rows])
        one = np.array([q[2] for q in rows])
        trip = np.array([q[0].get("T", 0) for q in rows])
        out[f"list {tag}"] = {
            "exact": float((miss < 1e-3).mean()), "miss <= 0.5": float((miss <= 0.5).mean()),
            "by number of weak triplets: contents, exact, <= 0.5": {
                str(n): [int((trip == n).sum()), float((miss[trip == n] < 1e-3).mean()),
                         float((miss[trip == n] <= 0.5).mean())] for n in range(3)},
            "one common mass, miss <= 2": float((one <= 2).mean()),
            "one common mass, miss <= 0.5": float((one <= 0.5).mean()),
            "both exact and one mass <= 2": float(((one <= 2) & (miss < 1e-3)).mean()),
        }  # fmt: skip
        if tag == "I":
            near = [q for q in rows if q[0].get("T", 0) == 1 and q[0].get("6", 0) == 1]
            out["list I with one sextet and one weak triplet: contents, exact"] = [
                len(near), float(np.mean([q[1] < 1e-3 for q in near]))]  # fmt: skip
            again = [Model(content=q[0]) for q in rows[:60]]
            d = []
            for m, q in zip(again, rows, strict=False):
                z0 = np.concatenate([[13.0], np.clip(np.full(len(m.names), log(3e15)), m.lo, m.hi)])
                d.append(abs(m.solve(z=z0)[0] - q[1]))
            out["other starting point, 60 contents, largest change of the miss"] = float(max(d))
    # share of the box of logarithms
    m = Model()
    c = centre(m)
    f0, j = m.jac(c)
    n, share = 4_000_000, {}
    for x in np.arange(9.25, 11.3, 0.25):
        hi = np.minimum(m.hi, m.end(x))
        hits = 0
        for _ in range(n // 250_000):
            z = np.empty((250_000, len(c)))
            z[:, 0] = x
            z[:, 1:] = m.lo + (hi - m.lo) * rng.random((250_000, len(hi)))
            z = z[np.abs(f0 + (z - c) @ j.T).max(1) < 1.5]
            hits += int((np.abs(m.miss(z)).max(1) <= 0.5).sum()) if len(z) else 0
        share[f"{x:.2f}"] = hits / n
    out["share of the box with miss <= 0.5, by x"] = share
    return out


def demand():
    m = Model()
    c = centre(m)
    out = {"central point": gev(m.names, c)}
    x, end = c[0], float(m.end(c[0]))
    y, low = m.run(np.array([end]), c[1:], full=True)
    out["g_st, M_s"] = [float(np.sqrt(4 * pi / x)), exp(end)]
    out["1/alpha_(3,2,Y) at M_s; least on the way"] = [y[0, :3].tolist(), low[0].tolist()]
    out["y_t, y_b, y_tau at M_s (tan beta 10); g_2"] = [*y[0, 3:].tolist(), float(np.sqrt(4 * pi / y[0, 1]))]  # fmt: skip
    ends = [m.solve(s * np.eye(7)[0], c)[1] for s in (1, -1)]
    out["g_st at the ends of the window"] = [float(np.sqrt(4 * pi / e[0])) for e in ends]
    # growth of a pair mass from M_s down to its own scale, gauge part: d ln M / d ln mu = -sum C alpha / pi
    cas = {"6": (10 / 3, 0, 1 / 9), "d": (4 / 3, 0, 1 / 9), "T": (0, 2, 0), "L": (0, 3 / 4, 1 / 4), "e": (0, 0, 1)}  # fmt: skip
    out["M(own scale) / M(at M_s)"] = {}
    for t, q in cas.items():
        ts = np.linspace(c[1 + m.names.index(t)], end, 400)
        al = 1 / m.run(ts, np.repeat(c[None, 1:], 400, 0))[:, :3]
        f = al @ np.array(q) / pi
        out["M(own scale) / M(at M_s)"][t] = exp(float(((f[1:] + f[:-1]) / 2 * np.diff(ts)).sum()))
    # linear rule: F = f0 - G S - k (x - x0), S_i = sum over copies of ln(M_s / M_i); susy: ln(M / 5 TeV)
    n = np.array([1, *(M28[t] for t in m.names[1:])], float)
    f0, j = m.jac(c)
    jx = j[:, 0] + j[:, 1:] @ np.r_[0, np.full(5, -0.5 / x)]  # move x at fixed ratios M_i / M_s
    g = np.column_stack([j[:, 1], -j[:, 2:] / n[1:]])
    s0 = np.r_[c[1] - log(5e3), n[1:] * (end - c[2:])]
    const = f0 - jx * x - g @ s0
    out["rule: F_(3,2,Y) = const + jx x + G.S"] = {"const": const.tolist(), "jx": jx.tolist(), "names": m.names, "G": g.tolist()}  # fmt: skip
    # eliminate x: two conditions that a list of masses must satisfy
    rows = [np.array([1, -jx[0] / jx[1], 0]), np.array([0, 1, -jx[1] / jx[2]])]
    out["x-free conditions 3-2 and 2-Y: const, coefficients"] = [[float(r @ const), *(r @ g).tolist()] for r in rows]  # fmt: skip
    rng = np.random.default_rng(SEED)
    err = []
    for _ in range(400):
        xx = rng.uniform(9.3, 11)
        e = float(m.end(xx))
        lm = np.array([rng.uniform(log(2e3), log(3e4)), rng.uniform(log(5e15), log(5e16)), rng.uniform(log(5e15), log(5e16)),
                       rng.uniform(log(1e8), log(3e10)), e - rng.uniform(0, 1.2), e - rng.uniform(0, 1.2)])  # fmt: skip
        s = np.r_[lm[0] - log(5e3), n[1:] * (e - lm[1:])]
        err.append(np.abs(m.miss(np.r_[xx, lm])[0] - (const + jx * xx + g @ s)))
    out["rule against the full running, 400 points: largest error"] = np.max(err, 0).tolist()
    # hypercharge pole: all L and e pairs together at M, the rest at the central point
    ms = np.linspace(log(1e3), end, 400)
    z = np.repeat(c[None], 400, 0)
    z[:, 1 + m.names.index("L")] = ms
    z[:, 1 + m.names.index("e")] = ms
    low = m.run(np.full(400, end), z[:, 1:], full=True)[1]
    bad = ~(low[:, 2] >= 1)
    out["hypercharge reaches 1/alpha_Y = 1 below M_s if all L and e pairs are lighter than (GeV)"] = exp(ms[bad].max()) if bad.any() else None  # fmt: skip
    b = a.SM[0] + m.b.sum(0)
    out["pole above M_s, one loop, all fields: ln(scale / M_s)"] = (2 * pi * y[0, :3] / b).tolist()
    return out


def others(scan):
    out = {}
    with open(scan, encoding="utf8") as fo:
        rows = {r["content row"]: r for r in json.load(fo)}
    for row in (26, 66):
        r = rows[row]
        c = {literal_eval(k): v for k, v in r["content"].items()}
        ext = {"6": c.get((2, 0, 0, -2), 0), "8": c.get((1, 1, 0, 0), 0), "Q": c.get((1, 0, 1, -1), 0),
               "u": c.get((0, 1, 0, 4), 0), "d": c.get((0, 1, 0, -2), 0), "T": c.get((0, 0, 2, 0), 0),
               "L": c[0, 0, 1, 3] - 1, "e": c[0, 0, 0, -6]}  # fmt: skip
        ext = {t: n for t, n in ext.items() if n}
        cases = [(ext, "")]
        if row == 66:
            cases = [(ext | {"L": 11}, ", 11 L"), (ext, ", 12 L")]
        for e, tag in cases:
            kw = {"content": e, "delta": r["Delta/k"]}
            res = {"extra": e, "one loop, old inputs": fit(loops=1, start=OLD, yukawa=False, **kw)}
            res["two loops"] = fit(**kw)
            for s in (-2, 2):
                res[f"alpha_3 {s:+d} sigma"] = fit(start=inputs(a3=0.118 + s * 0.0009), **kw)
            res["nine free superpartner masses, 1-10 TeV"] = fit(susy="nine", susy_hi=1e4, **kw)
            m = Model(**kw)
            z = centre(m) if res["two loops"]["least miss"] < 1e-3 else m.solve()[1]
            y, low = m.run(m.end(z[:1]), z[1:], full=True)
            res["centre"] = gev(m.names, z)
            res["1/alpha at M_s; least on the way"] = [y[0, :3].round(2).tolist(), low[0].round(2).tolist()]  # fmt: skip
            v, zz = common(e)
            res["one common mass (thresholds of 28): miss"] = round(v, 3)
            out[f"content {row}{tag}"] = res
    return out


if __name__ == "__main__":
    scan, path = sys.argv[1], Path(sys.argv[2])
    res = json.loads(path.read_text(encoding="utf8")) if path.exists() else {}
    assert D28
    for part in sys.argv[3:] or "loops vary spectra copies tuned count demand others".split():
        t = time.time()
        res[part] = others(scan) if part == "others" else globals()[part]()
        path.write_text(json.dumps(res, indent=1) + "\n", encoding="utf8", newline="\n")
        print("==", part, f"{time.time() - t:.0f} s")
        for k, v in res[part].items():
            print(k, "|", json.dumps(v), flush=True)

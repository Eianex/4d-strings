# ruff: noqa: E501
"""Forces of C14C91A0588D, 36ABA3070535 and 9096D4D703C8 at one and two loops with natural masses (task alist-hidden, points 4 and 7).

Fits of b8_forces.py. New here:
V       pairs of broken vectors with the charge of e: b = (0, 0, -4) for each pair above the mass U eps (vector -6, eaten pair +2). One-loop piece only, always natural.
none    pairs without an allowed mass (order NONE in the lists): always a chosen mass; they count.
Orders: data/alist_orders.json (lowest possible with triality; the lightest H_u is the one of the cubic top).
control   B8CDD4279DA2 at m_S = 1e3 and 1e10 against data/b8_forces.json
count     least miss against the number of chosen copies, eps free in [0.03, 0.6]
higher    orders of Q and d, above the lowest, that would fit without a mass by hand
heavy     contrast: all allowed masses at M_s
draws     random coefficients in the natural masses
vacua     the points published by a2cubed-alist-walk
free      one free mass for each type, two loops
invent    1000 invented contents, seed 7160, one loop, at most one chosen copy (so at most three chosen quantities)
Run: python FILE ORDERS_DIR OUT.json PART KEY [CLASS]
"""

import itertools
import json
import sys
import time
from math import log, pi
from pathlib import Path

import b8_forces as bf
import b8_invent as bi
import numpy as np
from a2cubed_two_loops import gev
from a2cubed_two_loops_heavy import Heavy
from b8_thresholds import guard

a = bf.a
NONE = 99
B8 = "B8CDD4279DA2"
DELTA = {
    "C14C91A0588D": (-4.55064579, -4.41464335, -4.5014988),
    "36ABA3070535": (-4.66617032, -4.11559307, -4.05021884),
    "9096D4D703C8": (-5.63788987, -5.60388926, -5.25028291),
    B8: bf.DELTA,
}
VEC = {"C14C91A0588D": 2, "36ABA3070535": 1, "9096D4D703C8": 1, B8: 0}
_piece = a.piece


def piece(col, weak, y6, num, kind):
    if col == "V":
        return np.array([0, 0, -4.0 * (kind == "f")]), np.zeros((3, 3)), np.zeros((3, 3))
    return _piece(col, weak, y6, num, kind)


a.piece, a.EXTRA["V"] = piece, ("V", 1, 6, 1)


def orders(folder, key, cls, top=None):
    """{type: orders} in the reading of the cubic top number `top` (None: any light H_u)."""
    m = json.loads((Path(folder) / f"ord_{key}.json").read_text(encoding="utf8"))[str(cls)]["masses"]
    out = {}
    for t, r in m.items():
        names = [k for k in r if k.startswith("top")]
        r = r["any" if top is None else names[top]]
        out[t] = tuple(r["effective orders"]) + (NONE,) * r["without mass"]
    return out


def deeper(o, folder, key, cls, top):
    """Orders 7 and 8 where the search up to eight vevs was run."""
    p = Path(folder) / f"deep8_{key}_{cls}.json"
    if p.exists():
        for t, r in json.loads(p.read_text(encoding="utf8"))[str(cls)].items():
            if t in o:
                r = r["any" if top is None else [k for k in r if k.startswith("top")][top]]
                o[t] = tuple(r["effective orders"]) + (NONE,) * r["without mass"]
    return o


def least(o, vec, delta, loops, ms, eps=(0.03, 0.6), most=2, keep=6):
    must = [(t, k) for t, v in o.items() for k in v if k == NONE]
    copies = [(t, k) for t, v in o.items() for k in v if k != NONE]
    od = o | ({"V": (1,) * vec} if vec else {})
    out = []
    for n in range(len(must), most + 1):
        cs = sorted({(*must, *c) for c in itertools.combinations(copies, n - len(must))})
        r = sorted(((bf.Fit(od, c, 1, delta).best(ms, eps, starts=2), c) for c in cs), key=lambda z: z[0][0])
        if loops == 2:
            r = sorted(((bf.Fit(od, c, 2, delta).best(ms, eps, starts=2), c) for _, c in r[:keep]), key=lambda z: z[0][0])
        out.append({"n": n, "without allowed mass": len(must), "within 0.5": sum(v[0] <= 0.5 for v, _ in r), "of": len(cs), **bf.show(r[0][1], r[0][0])})
        if r[0][0][0] < 1e-3:
            break
    return out


def control(*_):
    old = json.loads((Path(bf.ROOT) / "b8_forces.json").read_text(encoding="utf8"))["count"]
    out = {}
    for ms in (1e3, 1e10):
        for name, od in (("lowest orders, eps free", bf.ORDERS), ("second Q at order 7, eps free", bf.SEVEN)):
            r = least(od, 0, bf.DELTA, 2, ms)
            out[f"{name} {ms:.0e}"] = {"mine": [v["miss"] for v in r], "b8-hidden": [v["miss"] for v in old[f"{name}, 2 loop, m_S {ms:.0e}"]]}
            print(name, ms, out[f"{name} {ms:.0e}"], flush=True)
    return out


def count(folder, key, cls, top="0", grid="all"):
    top = None if top == "any" else int(top)
    o = deeper(orders(folder, key, cls, top), folder, key, cls, top)
    print(key, cls, o, flush=True)
    out = {"orders": o}
    for ms in bf.GRID if grid == "all" else [float(v) for v in grid.split(",")]:
        r = out[f"m_S {ms:.0e}"] = least(o, VEC[key], DELTA[key], 2, ms)
        print(f"{ms:.0e}", *(f"n={v['n']} miss {v['miss']} x {v['x']} eps {v['eps']} {v['chosen']} ({v['within 0.5']}/{v['of']})" for v in r), sep=" | ", flush=True)
    return out


def free(folder, key, cls, *_):
    """One mass for each type; the vectors at M_s."""
    c = {t: len(v) for t, v in orders(folder, key, cls).items()}
    out = {"content": c}
    for ms in bf.GRID:
        m = Heavy(ms, content=c, delta=DELTA[key], floors={t: 2.5e3 for t in "dQu"})
        m.xmin = bf.XMIN
        v, z = m.solve()
        out[f"m_S {ms:.0e}"] = {"miss": round(v, 4), **gev(m.names, z)}
        print(key, f"{ms:.0e}", out[f"m_S {ms:.0e}"], flush=True)
    return out


def score(g, o, vec, rng=None):
    """Least miss over the grid (x, eps, m_S) with no chosen copy and with at most one; a pair without mass uses up the choice."""
    s = {t: bi.S[t] / 2 / pi for t in bi.T}
    must = [t for t, v in o.items() for k in v if k == NONE]
    if len(must) > 1:
        return [9.0, 9.0]
    copies = [("V", 1)] * vec + [(t, k) for t, v in o.items() for k in v if k != NONE]
    shift = np.zeros(len(copies)) if rng is None else rng.uniform(-log(3), log(3), len(copies))
    seen = {}
    f, off = g.f0, {}
    s["V"] = np.array([0, 0, -4.0]) / 2 / pi
    for (t, k), c in zip(copies, shift, strict=True):
        if (k, c) not in seen:
            seen[k, c] = g.lam(g.end + bf.LU + g.e * k + c)
        off[t, k, c] = seen[k, c][:, None] * s[t]
        f = f - off[t, k, c]
    top = {t: g.lam(np.full(len(g.x), log(bf.FLOOR[t]))) for t in bi.T}
    if must:
        return [9.0, float(bi.line(f, s[must[0]], top[must[0]]).min())]
    one = min(float(bi.line(f + u, s[t], top[t]).min()) for (t, _, _), u in off.items() if t != "V")
    return [float(np.abs(f).max(1).min()), one]


def heavy(folder, key, cls, top="0"):
    """Contrast, outside the criterion: every allowed mass at M_s whatever its order (eps = 1, vectors at M_s); up to three chosen copies."""
    o = orders(folder, key, cls, int(top))
    flat = {t: (0,) * len(v) for t, v in o.items()}
    out = {}
    for ms in (1e3, 1e6, 1e10):
        r = out[f"m_S {ms:.0e}"] = least(flat, VEC[key], DELTA[key], 2, ms, eps=1.0, most=3)
        print(key, f"{ms:.0e}", *(f"n={v['n']} miss {v['miss']} {v['chosen']}" for v in r), sep=" | ", flush=True)
    return out


def draws(folder, key, cls, top="0", number=1000):
    """One loop, coefficient between 1/3 and 3 (flat in the logarithm) in every natural mass, copies one by one: how often at most three chosen quantities reach 0.5."""
    o = deeper(orders(folder, key, cls, int(top)), folder, key, cls, int(top))
    bi.DELTA = DELTA[key]
    g = bi.Grid(np.linspace(bf.XMIN, 20, 37), np.linspace(log(0.03), log(0.6), 10), bf.GRID)
    rng = np.random.default_rng(7160)
    r = [score(g, o, VEC[key])[1]] + [score(g, o, VEC[key], rng)[1] for _ in range(int(number))]
    out = {"coefficients 1": round(r[0], 3), "draws": len(r) - 1, "within 0.5": sum(v <= 0.5 for v in r[1:]), "least, 5 %, median": np.quantile(r[1:], [0, 0.05, 0.5]).round(3).tolist()}
    print(key, cls, out, flush=True)
    return out


def higher(folder, key, cls, top="0", most=14):
    """One loop: the lowest orders are bounds, so which higher order of the Q pair and of one d pair (that of largest lowest order) fits with no mass by hand? {Q order: {d order: miss}}, miss <= 0.5."""
    o = deeper(orders(folder, key, cls, int(top)), folder, key, cls, int(top))
    bi.DELTA = DELTA[key]
    g = bi.Grid(np.linspace(bf.XMIN, 20, 37), np.linspace(log(0.03), log(0.6), 19), bf.GRID)
    lack = any(k == NONE for v in o.values() for k in v)
    d = tuple(k for k in o["d"] if k != NONE)
    out = {"orders": o, "a chosen L mass besides": lack, "miss with the lowest orders": round(score(g, o, VEC[key])[int(lack)], 3)}
    for q in range(o["Q"][0], int(most) + 1):
        r = {k: score(g, o | {"Q": (q,), "d": (*d[:-1], k)}, VEC[key])[int(lack)] for k in range(d[-1], int(most) + 1)}
        out[f"Q {q}"] = {"least": round(min(r.values()), 3), "within 0.5, orders of d": [k for k, v in r.items() if v <= 0.5]}
    print(key, cls, json.dumps(out), flush=True)
    return out


def vacua(folder, path):
    """Published points (data/a2cubed_alist_vacua.json of a2cubed-alist-walk): masses in units of U as given there, nothing by hand; least two-loop miss over x and m_S for each draw of W."""
    out = {}
    for name, v in json.loads(Path(path).read_text(encoding="utf8")).items():
        key = v["key"]
        if key not in DELTA:
            continue
        r = []
        for z in v["draws of masses"]:
            m = [(t, k) for t in ("d", "e", "Q", "u", "L") for k in z.get(t, [])] + [("V", k) for k in z.get("vector", [])]
            t = bf.Tower([(t, 1) for t, _ in m], DELTA[key], 2)
            x, ms = (q.ravel() for q in np.meshgrid(np.linspace(bf.XMIN, bf.XMAX, 60), np.log(bf.GRID), indexing="ij"))
            end = t.end(x)[:, None]
            lm = np.minimum(end, np.maximum(end + bf.LU + np.log([max(k, 1e-30) for _, k in m]), log(1e3)))
            f = np.abs(t.at(x, ms, lm)).max(1)
            i = int(np.nanargmin(f))
            r.append((round(float(f[i]), 2), f"{np.exp(ms[i]):.0e}"))
        out[name] = {"symmetry": v["symmetry"], "invariant": v["invariant"], "draws": len(r), "least miss, m_S": min(r), "median miss": float(np.median([q[0] for q in r]))}
        print(name, out[name], flush=True)
    return out


def invent(folder, key, cls, top="0", number=1000):
    o = deeper(orders(folder, key, cls, int(top)), folder, key, cls, int(top))
    pool = {t: o.get(t) or (1, 2, 3) for t in bi.T}  # a type the content lacks: orders 1 to 3
    bi.DELTA = DELTA[key]
    g = bi.Grid(np.linspace(bf.XMIN, 20, 73), np.linspace(log(0.03), log(0.6), 19), bf.GRID)
    me = score(g, o, VEC[key])
    rng, r = np.random.default_rng(7160), []
    for _ in range(int(number)):
        t = rng.choice(bi.T, rng.integers(11, 19))
        q = {k: tuple(sorted(int(v) for v in rng.choice(pool[k], int((t == k).sum())))) for k in bi.T if (t == k).any()}
        r.append(score(g, q, VEC[key]))
    r = np.array(r)
    out = {"orders": o, "content (no copy, at most one copy chosen)": np.round(me, 3).tolist(), "invented": len(r), "within 0.5": (r <= 0.5).sum(0).tolist(),
           "not worse than the content": [int((r[:, i] <= me[i] + 1e-3).sum()) if me[i] < 9 else None for i in range(2)],
           "more than one pair without mass": int((r[:, 1] >= 9).sum())}  # fmt: skip
    print(key, cls, json.dumps(out), flush=True)
    return out


def main(folder, path, part, *args):
    guard(119)
    t = time.time()
    got = globals()[part](folder, *args)
    p = Path(path)
    res = json.loads(p.read_text(encoding="utf8")) if p.exists() else {}
    res[" ".join([part, *args])] = got
    p.write_text(json.dumps(res, indent=1) + "\n", encoding="utf8", newline="\n")
    print("==", part, *args, f"{time.time() - t:.0f} s", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])

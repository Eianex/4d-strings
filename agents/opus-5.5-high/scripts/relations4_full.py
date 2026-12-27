# ruff: noqa: E402, E501, I001
r"""F = 0 and D = 0 on EVERY class-0 field of a content, where all the F equations start at low degree, and the forces and families along its flat directions (task relations-4).

Exact cubic sizes with M13_SIZES, every phase and all higher terms drawn (m13_zero.Zero): a zero of the form that the charges allow, for generic coefficients.
find    starts from the sizes of relations4_joint.py, from an old zero on fewer vevs with the others small, and at random
relax   along the flat directions: smaller terms of degree 7 or more, smaller largest vev
tune    along the flat directions by linear programmes: forces and Yukawas of relations4_joint.Point (coefficients 1 there), with the terms of high degree kept down
follow  the terms of the next degrees added one degree at a time (same draws below)
Run: M13_SIZES=KEY python FILE DEFS CACHE HIDDEN SCRATCH KEY JOINT.jsonl OLD.json|none SEED TOP MORE SECONDS OUT.json [FIELDS.pkl CACHE.json]
"""

import json
import sys
import time
from math import log, pi, sqrt

import m1_m4_vacuum as mv
import relations4_zero as rz  # before controlled_sets_zero: it keeps the exact table of m1_m4_vacuum
import controlled_sets_zero as cz
import m13_zero
import mpmath as mp
import numpy as np
from relations3_forces import INV as INVERSE
from relations3_forces import LEVEL, MZ, SM, SUSY
from relations3_hidden import load
from relations3_order9 import HU, Content, L
from relations4_forces import B
from relations4_joint import Point
from scipy.optimize import linprog

EXACT = []


def zero(lab, on, top, seed):
    """Exact sizes of the cubics only; with EXACT = [FIELDS, CACHE] (M15) everything calculated: cubics and quartics with sign, degree 5 and 6 of relations4_exact.py, zeros by rule."""
    if EXACT:
        return rz.problem(lab, on, top, seed, *EXACT)
    return m13_zero.Zero(lab, on, top, seed, use=False)


def high(p, y, top=7, big=1.0):
    """Size of the terms of degree TOP or more (plain and relative), of the largest vevs, and a wall for vevs below 1e-5: (value, gradient in the logarithms)."""
    n = p.t.n
    w = np.abs(np.exp(p.e @ y[:n]) * p.val) * p.w
    h = p.k >= top
    a, b = np.bincount(p.r[h], w[h], p.ne), np.bincount(p.r, w, p.ne)
    ga, gb = np.zeros((p.ne, n)), np.zeros((p.ne, n))
    np.add.at(ga, p.r[h], w[h][:, None] * p.e[h])
    np.add.at(gb, p.r, w[:, None] * p.e)
    x, wall = np.exp(8 * y[:n]), np.maximum(log(1e-5) - y[:n], 0)
    return np.log(a.sum()) + (a / b).sum() / 4 + big * np.log(x.sum()) / 2 + 0.1 * (wall**2).sum(), ga.sum(0) / a.sum() + (ga / b[:, None] - (a / b / b)[:, None] * gb).sum(0) / 4 + big * 4 * x / x.sum() - 0.2 * wall


def null(p, y):
    _, s, w = np.linalg.svd(p.every(y)[1])
    return w[int((s > 1e-8 * s[0]).sum()) :].T


def relax(p, y, steps, seconds):
    t0, rate, n = time.time(), 0.2, p.t.n
    f, g = high(p, y)
    for _ in range(steps):
        k = null(p, y)
        d = k @ (k[:n].T @ g)
        z = p.newton(y - rate * d / np.abs(d).max())
        if z is not None and (q := high(p, z))[0] < f - 1e-5:
            y, (f, g), rate = z, q, min(rate * 1.3, 0.5)
        else:
            rate /= 2
        if rate < 1e-4 or time.time() - t0 > seconds:
            break
    return y


def step(P, p, y, o, width, weight):
    """Linear programme in the flat directions."""
    n, K = p.t.n, null(p, y)
    q, (x, ms) = K.shape[1], o["error"][1:]
    size = log(5.27e17 * sqrt(4 * pi / x))
    ls = SUSY / 2 / pi + sum((v * B[k] for k, v in P.light.items()), np.zeros(3))
    act = [(k, w, e) for k, w, e in o["ms"] if w > 0]
    r0 = INVERSE - SM * (size - log(MZ)) / 2 / pi - ls * (size - log(ms)) - x * LEVEL - sum((B[k] * w for k, w, _ in act), np.zeros(3))
    a = sum((np.outer(B[k], e) for k, _, e in act), np.zeros((3, n))) @ K[:n]            # u = -log |v|
    soft = [(v, g) for v, g in o["bad"] if v < 90]
    nv, rows, rhs = q + 3 + len(soft), [], []
    for sg in (1, -1):
        for i in range(3):
            z = np.zeros(nv)
            z[:q], z[q], z[q + 1], z[q + 2] = sg * a[i], sg * (-LEVEL[i] + (SM[i] / 2 / pi + ls[i]) / 2 / x), sg * ls[i], -1
            rows.append(z)
            rhs.append(-sg * r0[i])
    for i, (v, g) in enumerate(soft):
        z = np.zeros(nv)
        z[:q], z[q + 3 + i] = -np.asarray(g) @ K[:n], -1
        rows.append(z)
        rhs.append(-v)
    for sg in (1, -1):
        rows += list(np.c_[sg * K, np.zeros((2 * n, nv - q))])
        rhs += [width] * (2 * n)
    c = np.r_[weight * (high(p, y)[1] @ K[:n]), 0, 0, 1, np.full(len(soft), 0.5)]
    s = linprog(c, A_ub=np.array(rows), b_ub=rhs, bounds=[(-20, 20)] * q + [(max(4 - x, -1), 1), (log(1e3) - log(ms), log(1e4) - log(ms)), (0, None)] + [(0, None)] * len(soft), method="highs")
    return None if s.x is None else p.newton(y + K @ s.x[:q])


def report(P, p, y):
    o = P.value(-y[: p.t.n], True, 0, "point")
    return o, {"forces": o["error"], "-log masses": {k: sorted(round(float(w), 1) for w in v) for k, v in o["masses"].items()}, "-log Yukawas": {k: [None if w is None else round(float(w[0]), 1) for w in v] for k, v in o["y"].items()}}


def tune(P, p, y, seconds, weight):
    t0, width, n = time.time(), 0.6, p.t.n
    goal = lambda o, y: o["goal"] + weight * high(p, y)[0]  # noqa: E731
    o, i = P.value(-y[:n], True, 0, "point"), 0
    while time.time() - t0 < seconds and width > 0.03:
        i += 1
        z = step(P, p, y, o, width, weight)
        q = None if z is None else P.value(-z[:n], i % 3 == 0, 0, "point")
        if q is not None and goal(q, z) < goal(o, y) - 1e-3:
            y, o, width = z, q, min(1.2, 1.5 * width)
        else:
            width /= 2
            o = P.value(-y[:n], True, 0, "point")
    return y


def state(p, y):
    V, y = p.sharp(y)
    n = p.t.n
    return y, {"V": mp.nstr(V, 4), "largest": float(np.exp(y[:n].max())), "median": float(np.median(np.exp(y[:n]))), "least": float(np.exp(y[:n].min())), "series": cz.series(p, y), "flat": p.flat(y), "vevs": [[float(y[i]), float(y[n + i])] for i in range(n)]}


def follow(labels, on, top, more, seed, y):
    out = []
    for k in range(top + 1, top + more + 1):
        p = zero(labels, on, k, seed)
        p.w = (p.k < k).astype(float)
        u, w = mv.grow(p, y)
        p.w[:] = 1
        if u is None:
            ok, _, u = cz.start(p, 0.5, 0, 600, np.r_[y[: p.t.n], np.angle(np.exp(1j * y[p.t.n :]))])
            u = u if ok else None
        if u is None:
            out.append({"degree": k, "lost at weight": float(w)})
            break
        z, s = state(p, u)
        out.append({"degree": k, "equations": p.ne, "terms": len(p.k), "largest factor": float(np.exp(np.abs(z - y)[: p.t.n].max()))} | s)
        y = z
    return out


def main(defs, cache, hidden, tmp, key, joint, old, seed, top, more, seconds, out, *exact):
    EXACT.extend(exact)
    t0, seed, top, seconds = time.time(), int(seed), int(top), float(seconds)
    o = [z for z in map(json.loads, open(joint)) if z["key"] == key][-1]
    cs, h = (next(x for x in map(json.loads, open(f)) if x["key"] == key) for f in (cache, hidden))
    ct, c, lab = load(defs, key, tmp), Content(cs), f"{tmp}/L_{key}.pkl"
    p = zero(lab, o["on"], top, seed)
    n, name = p.t.n, [p.t.c.name[j] for j in p.t.on]
    z = next(z for z in h["kept"] if z["zero"] == list(p.t.on) and z["from K"] == o["from K"])
    v = c.co[:, c.free] @ np.array(z["x"]) + 3 * c.s * c.co[:, c.tors[0]]
    ud = [[i for i, t in enumerate(c.type) if t == q and (v[i] - k) % 9 == 0] for q, k in ((HU, z["classes"][5]), (L, z["classes"][6]))]
    P = Point(ct, lab, z, z["from K"], ud, 0)
    alone = np.bincount(p.r, minlength=p.ne)
    res = {"key": key, "on": name, "seed": seed, "top": top, "equations": p.ne, "terms": len(p.k), "known terms": int(np.sum(p.known)), "misfit": float(p.worst), "equations with one term": [p.t.c.name[p.rows[i]] for i in np.flatnonzero(alone == 1)], "costs": []}
    print({k: v for k, v in res.items() if k != "on"}, f"{time.time() - t0:.0f} s", flush=True)
    u0 = -np.array(o["u"])[[o["on"].index(k) for k in name]]
    was = {}
    if old != "none":
        d = json.load(open(old))
        d["draws"] = d.get("draws", [d])
        d0 = d["draws"][(seed - 1) % len(d["draws"])]
        was = dict(zip(d["on"], (d0["then"][-1] if d0.get("then") else d0)["vevs"], strict=True))
    y, s = None, -1
    while y is None and time.time() - t0 < seconds:
        s += 1
        rng, roof = np.random.default_rng(1000 * seed + s), (0.36, 0.4, 0.45)[s // 3 % 3]
        g = np.r_[u0 + 0.15 * (s % 4) * rng.normal(size=n), rng.uniform(-3, 3, n)]
        if s % 3 == 1 and was:
            g = np.array([was.get(k, (log(10) * rng.uniform(-3.5, -1), rng.uniform(-3, 3))) for k in name]).T.ravel()
            g[:n] += 0.2 * (s % 4) * rng.normal(size=n)
            g[n:] = np.angle(np.exp(1j * g[n:]))
        ok, cost, x = cz.start(p, roof, s, 300, g if s % 3 < 2 else None)
        res["costs"].append(float(f"{cost:.0e}"))
        y = x if ok else None
    print("starts", s + 1, "costs", sorted(res["costs"])[:5], f"{time.time() - t0:.0f} s", flush=True)
    json.dump(res, open(out, "w"))
    if y is None:
        return
    for lab_, f in (("found", lambda y: y), ("relaxed", lambda y: relax(p, y, 400, seconds / 2)), ("tuned", lambda y: tune(P, p, y, seconds, 0.05))):
        y = f(y)
        y, st = state(p, y)
        r = report(P, p, y)[1]
        res[lab_] = st | r
        print(lab_, {k: v for k, v in res[lab_].items() if k != "vevs"}, f"{time.time() - t0:.0f} s", flush=True)
        if lab_ != "found":
            res[lab_]["then"] = follow(lab, o["on"], top, int(more), seed, y)
            print("    then", [{k: v for k, v in q.items() if k != "vevs"} for q in res[lab_]["then"]], f"{time.time() - t0:.0f} s", flush=True)
        json.dump(res, open(out, "w"))


if __name__ == "__main__":
    main(*sys.argv[1:])

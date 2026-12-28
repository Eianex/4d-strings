# ruff: noqa: E402, E501, I001
r"""The points B (cut 9) and D (cut 10) of m15-window with the calculated coefficients and with the terms that their cut left out (task m15-degree78, item 0).

1. the stored point with its own drawn coefficients: control, residual about 1e-13
2. the calculated coefficients of degree 5 to 7 and the exact zeros to degree 8 put in, everything else as it was: residual WITHOUT moving the point, then solved again from there
3. the whole next degree added: the same two numbers
4. the largest terms of any degree above the cut that are not listed (integer programme): the same two numbers
Reserved, never used to move the point: miss of the forces, pairs of d, proton.
Run: M15_X=10 python FILE LABELS FIELDS CACHE LETTER OUT.json [ANY]     ANY no: step 4 left out (at D the products with the largest terms are of degree 20 and more and need more than 5 GB)
"""

import json
import sys
import time
from collections import Counter

import m1_m4_vacuum as mv
import m4_exact_zero as ez  # noqa: F401  before controlled_sets_zero, which empties the table of exact coefficients
import m15_window as mw
import m15_exact as mx
import m15_exact_box as xb
import m15_exact_zero as mz
import controlled_sets_zero as cz
import numpy as np


def keys(p):
    return [(p.t.c.name[p.rows[r]], tuple(e.astype(int).tolist())) for r, e in zip(p.r, p.e, strict=True)]


def residual(p, y):
    f = p.every(y)[0][: 2 * p.ne].reshape(2, -1)
    a = np.hypot(*f)
    i = np.argsort(-a)
    return {"largest": float(f"{a.max():.3g}"), "median": float(f"{np.median(a):.3g}"), "equations above 0.1": int((a > 0.1).sum()), "worst": [[p.t.c.name[p.rows[k]], round(float(a[k]), 3)] for k in i[:5]]}


def reserved(J, y):
    miss, x, ms = J.fit(y)
    rep = J.report(y)
    return {"forces: miss, x, m_S": [float(f"{v:.3g}") for v in (miss, x, ms)], "years / limit": rep["years / limit"], "d pairs, GeV": [float(f"{np.exp(-v) * mw.MS:.1e}") for b in ("T", "Tb", "d71") for v in rep["logs"][b]]}


def again(p, y, old=None):
    """Solved again: straight Newton, then by continuation from the OLD coefficients, then least squares: (how, zero or None, closest cost)."""
    z = p.newton(y)
    if z is not None:
        return "Newton", z, 0.0
    if old is not None:
        new, p.val = p.val, old
        z, s = xb.follow(p, y, new, mz.Rho(p), top=1e6)
        p.val = new
        if z is not None:
            return "continuation", z, 0.0
    _, c, z = cz.start(p, 0.9, 0, 500, y)
    u = p.newton(z) if c < 1e-2 else None
    return ("least squares", u, float(c)) if u is not None else ("none", None, float(c))


def state(p, y, y0, J=None):
    n = p.t.n
    o = {"rho": round(float(np.exp(mz.Rho(p)(y[:n])[0])), 3), "largest vev": round(float(np.exp(y[:n].max())), 3), "largest factor of a vev": round(float(np.exp(np.abs(y - y0)[:n].max())), 2), "median factor": round(float(np.exp(np.median(np.abs(y - y0)[:n]))), 2)}
    return o | (reserved(J, y) if J is not None else {})


def whole(labels, top, seed):
    """F and D to degree TOP with the coefficients of m15_window: the same number for the same product at every TOP."""
    p = mw.zero51(labels, top, seed)
    m = mw.Masses.__new__(mw.Masses)
    m.p, m.n = p, p.t.n
    q = m.phys = mw.ph.Physics.__new__(mw.ph.Physics)
    q.p, q.t, q.ct, q.m, q.ex, q.c, q.use, q.seed, q.a, q.stat, q.worst, q.memo = p, p.t, p.ct, p.ct.m, p.ex, p.t.c, True, seed, {}, Counter(), 0.0, {}
    mw.states(q)
    m.coherent(p)
    return mz.scaled(p)


def main(labels, fields, cache, letter, out, any_degree="yes"):
    t0 = time.time()
    pt = next(q for q in json.loads((mw.DATA / "m15_window_points.json").read_text())["points"] if q["letter"] == letter)
    top, seed = pt["highest degree"], pt["draw of the coefficients"]
    J = mw.Joint(labels, top, seed, 1e6, {}, 0.51, proton=True)
    J.free = (1e4, 1e9)
    p = mz.scaled(J.p)
    n = p.t.n
    y = np.array([pt["vevs"][p.t.c.name[j]] for j in p.t.on]).T.ravel()
    log = lambda *a: print(*a, f"{time.time() - t0:.0f} s", flush=True)  # noqa: E731
    res = {"point": letter, "cut": top, "terms": len(p.k), "g_st of the sizes": round(mw.GST, 4), "as stored": residual(p, y) | state(p, y, y, J)}
    log(res)
    q = mx.problem(labels, fields, cache, top, seed, gst=mw.GST)
    at = {k: i for i, k in enumerate(keys(q))}
    old, val, hit = p.val.copy(), p.val.copy(), {"calculated": 0, "exact zero": 0}
    g, known = xb.groups(p), np.zeros(len(p.k), bool)
    for i, k in enumerate(keys(p)):
        if k not in at:
            val[i], known[i] = 0, True
            hit["exact zero"] += 1
        elif q.known[at[k]]:
            val[i], known[i] = q.val[at[k]], True
            hit["calculated"] += p.k[i] > 4
    mixed = [a for a in set(g[known]) if not known[g == a].all()]
    low = p.k <= 4
    assert np.abs(val[low] - old[low]).max() < 1e-9
    r = np.abs(val / old)[known & (val != 0) & ~low]
    res |= {"replaced": hit, "products known only in part": len(mixed), "calculated over drawn, sizes (10, 50, 90 %)": np.quantile(r, (0.1, 0.5, 0.9)).round(3).tolist()}
    # a term taken to zero stays as a tiny number so that the continuation in the logarithm is defined
    p.val = np.where(val == 0, 1e-12 * old, val)
    p.known = known
    res["calculated coefficients, point not moved"] = residual(p, y)
    log(res["replaced"], res["calculated coefficients, point not moved"])
    how, z, c = again(p, y, old)
    res["calculated coefficients, solved again"] = {"how": how, "sum of squares left": c} | ({} if z is None else state(p, z, y, J))
    log(res["calculated coefficients, solved again"])
    json.dump(res, open(out, "w"), indent=1, default=float)
    p.val = np.where(val == 0, 0, val)
    more = whole(labels, top + 1, seed)
    now = dict(zip(keys(p), p.val, strict=True))
    more.val = np.array([now.get(k, v) if d <= top else v for k, v, d in zip(keys(more), more.val, more.k, strict=True)])
    more.known = np.zeros(len(more.k), bool)
    for name, u in (("stored point", y), ("solved again", z)):
        if u is None:
            continue
        o = {"terms added": int((more.k > top).sum()), "point not moved": residual(more, u)}
        how, v, c = again(more, u)
        o["solved again"] = {"how": how, "sum of squares left": c} | ({} if v is None else state(more, v, u))
        log("next degree from the", name, o)
        res[f"degree {top + 1} added, from the {name}"] = o
        json.dump(res, open(out, "w"), indent=1, default=float)
    if any_degree != "yes":
        return
    b = mx.Branch(p)
    real, lost = b.real, []

    def safe(f, e):                                                        # products with too many hidden components do not fit in memory: left out and counted
        try:
            return real(f, e)
        except MemoryError:
            lost.append((f, sum(e) + 1))
            return False

    b.real = safe
    b.top = top + 1                                                        # Branch.real: up to the cut only what is listed
    for name, u in (("stored point", y), ("solved again", z)):
        if u is None:
            continue
        r = mz.Rho(p)
        r(u[:n])
        cost, size = np.maximum(r.even, 1e-3), np.bincount(p.r, np.abs(np.exp(p.e @ u[:n]) * p.val), p.ne)
        true = -(u[:n] + r.g)
        new, big = [], {}
        for i, f in enumerate(b.eqs):
            es, cuts = p.e[p.r == i].astype(int), []
            base = (es @ cost).min()
            for _ in range(4):
                s = b.least(f, cost, cuts)
                if s is None or s[0] > base + 3:
                    break
                cuts.append(s[1])
                if not (es == np.array(s[1])).all(1).any():
                    e = np.array(s[1])
                    new.append((f, s[1]))
                    big.setdefault(f, []).append([int(e.sum()) + 1, float(f"{np.exp(-e @ true - 2 * r.g) / size[i]:.2g}")])
        save = p.k, p.r, p.e, p.val, p.w, p.known, p.c, p.f
        k, skip = 0, 0
        for a in new:                                                      # one by one: a term with too many hidden components is skipped, and counted
            try:
                k += mz.add(p, [a], seed)
            except MemoryError:
                skip += 1
        o = {"terms added": k, "terms skipped (memory)": skip + len(lost), "degree and size over the sum of the listed terms (law of sizes)": big, "point not moved": residual(p, u)}
        log(name, o)
        how, v, c = again(p, u, np.r_[save[3], 1e-9 * p.val[len(save[3]) :]] if k else None)
        o["solved again"] = {"how": how, "sum of squares left": c} | ({} if v is None else state(p, v, u, J))
        log(o["solved again"])
        res["missing terms of any degree, from the " + name] = o
        p.k, p.r, p.e, p.val, p.w, p.known, p.c, p.f = save
        p.sum_ = None
        json.dump(res, open(out, "w"), indent=1, default=float)


if __name__ == "__main__":
    main(*sys.argv[1:])

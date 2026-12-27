# ruff: noqa: E501
"""Integer programme for one protecting covector: which signs of the charges make the F count favourable (protected-f)?

Unknown: a covector y (charges and right-moving part n >= 0), >= 0 on the vevs, < 0 on what H_u L needs for every L.  Then for each neutral field i
    on_i = 1 needs y_i >= 0;    eq_i = 0 (no F condition for sure) needs y_i > 0 or a character of the kept discrete symmetry different from that of W;
    sum a_i q_i + Tr q = 0 with a_i > 0 exactly on the vevs (D = 0, Cartan);
    a matched entry needs its missing charge on the side y >= 0;  every matrix gets the wanted number of matched entries (one for each row and column).
Objective: most  sum on - weight * sum eq.  The optimum is not the final margin: other covectors can remove more conditions, whole-number products can remove entries.  It gives the start of a walk.
start(c, h, hd, seconds, allow, eq) -> (objective, bound, on ids, eq ids, y) or None (no covector at all) or False (time)
"""

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix


def start(c, h, hd, seconds, allow=None, eq=None, entry=None, eps=0.02, weight=1.0, seed=0, need=None, aim=True):
    """allow: components that may be on; eq: components that may have a condition; entry(ids) -> bool: extra test of an entry; need: {matrix: number} instead of the full ranks; aim False: any solution."""
    allow = c.vev if allow is None else list(allow)
    eq = c.vev if eq is None else list(eq)
    entry = entry or (lambda ids: True)
    s = np.abs(c.x[c.vev]).max(0)
    s[s == 0] = 1
    x = c.x / s
    slack = c.slack / s
    d = x.shape[1]
    tgt = lambda ids: -(np.r_[c.qi[ids].sum(0) / 12.0, c.ri[ids].sum(0) / 6.0 + 1]) / s  # noqa: E731
    keys, cells = {}, []
    want = {}
    for tag, (rows, cols, term, w) in c.matrices(h, hd).items():
        w = w if need is None or tag not in need else need[tag]
        if w <= 0:
            continue
        want[tag] = w
        for a, u in enumerate(rows):
            for b, v in enumerate(cols):
                f = term(u, v)
                if f is None:
                    continue
                k = tuple(sorted(f))
                if c.possible(k) and entry(k):
                    cells.append((tag, a, b, keys.setdefault(k, len(keys))))
    nk, nc = len(keys), len(cells)
    # y | key ok (cont. 0..1 but forced integer by the cells) | cells | on | eq
    o1, o2, o3, o4 = d, d + nk, d + nk + nc, d + nk + nc + len(allow)
    o5 = o4 + len(eq)
    size = o5 + len(allow)
    rows, lo, hi = [], [], []

    def add(r, a, b):
        rows.append(r)
        lo.append(a)
        hi.append(b)

    vec = lambda v: {j: float(z) for j, z in enumerate(v) if abs(z) > 1e-12}  # noqa: E731
    for v in slack:
        add(vec(v), 0, np.inf)
    for j in c.st((0, 0, 1, -3)):
        add(vec(tgt([h, j])), -np.inf, -eps)
    for k, i in keys.items():
        t = tgt(list(k))
        m = np.abs(t).sum()
        add(vec(t) | {o1 + i: -m}, -m, np.inf)
    for n, (_, _, _, k) in enumerate(cells):
        add({o2 + n: 1, o1 + k: -1}, -np.inf, 0)
    by = {}
    for n, (tag, a, b, _) in enumerate(cells):
        by.setdefault((tag, 0, a), []).append(n)
        by.setdefault((tag, 1, b), []).append(n)
        by.setdefault(tag, []).append(n)
    for k, ns in by.items():
        if isinstance(k, str):
            add({o2 + n: 1 for n in ns}, want[k], np.inf)
        else:
            add({o2 + n: 1 for n in ns}, -np.inf, 1)
    if set(want) - set(by):
        return None
    for n, i in enumerate(allow):
        m = np.abs(x[i]).sum()
        add(vec(x[i]) | {o3 + n: -m}, -m, np.inf)
    for n, i in enumerate(eq):
        m = np.abs(x[i]).sum() + eps
        add(vec(x[i]) | {o4 + n: m}, eps / 4, np.inf)
    # Fayet-Iliopoulos (Cartan part): sum a_i q_i + Tr q = 0 with 0.002 on_i <= a_i <= 60 on_i
    for k in range(d - 3):
        add({o5 + n: float(x[i, k]) for n, i in enumerate(allow) if abs(x[i, k]) > 1e-12}, -float(c.t[k] / s[k]), -float(c.t[k] / s[k]))
    for n in range(len(allow)):
        add({o5 + n: 1, o3 + n: -60}, -np.inf, 0)
        add({o5 + n: 1, o3 + n: -0.002}, 0, np.inf)
    r = [(i, j, z) for i, q in enumerate(rows) for j, z in q.items()]
    a = coo_matrix(([z for *_, z in r], ([i for i, *_ in r], [j for _, j, _ in r])), shape=(len(rows), size)).tocsr()
    lb, ub = np.zeros(size), np.ones(size)
    lb[:d] = -1
    ub[o5:] = 60
    cost = np.zeros(size)
    rng = np.random.default_rng(seed)
    cost[o3:o4] = -1 if aim else 0
    cost[o4:o5] = weight if aim else 0
    cost[:d] = 1e-3 * rng.normal(size=d)
    integ = np.zeros(size)
    integ[o1:o5] = 1
    z = milp(cost, integrality=integ, constraints=LinearConstraint(a, lo, hi), bounds=Bounds(lb, ub), options={"time_limit": float(seconds)})
    if z.x is None:
        return None if z.status == 2 else False
    on = [i for n, i in enumerate(allow) if z.x[o3 + n] > 0.5]
    e = [i for n, i in enumerate(eq) if z.x[o4 + n] > 0.5]
    return -z.fun, -z.mip_dual_bound, on, e, z.x[:d] / s


def main(cache, chars, out, seconds="10", keys="", most="1000000", least="0", only=""):
    """Every (content, H_u, character, H_d): is there one covector that protects the Higgs and leaves the matrices complete inside the class?  Classes with on - eq - r + LEAST < 0 are skipped."""
    import json
    import time

    import protected_f as pf
    import zero_scan as zs

    want = [k for k in keys.split(",") if k]
    rows = [r for r in map(json.loads, open(chars, encoding="utf8")) if not want or r["key"] in want]
    for c in zs.cache(cache, {r["key"] for r in rows}):
        at = {n: i for i, n in enumerate(c.name)}
        for r in rows:
            if r["key"] != c.key:
                continue
            h, t0, n, found = at[r["H_u"]], time.time(), {"feasible": 0, "none": 0, "time": 0}, []
            w = pf.Walk(c, h, c.st(zs.L)[0], 0)
            todo, seen = [], set()
            for j, x in enumerate(r["list"]):
                f = w.flat(pf.bits(at[k] for k in x["names"]))
                if not f or w.left(f):
                    continue
                allow = pf.ones(f)
                like = tuple(sorted(c.mult[i] for i in allow)), x["eq"]                # images under the hidden Weyl group share this
                if like not in seen and len(allow) - x["eq"] - c.full + int(least) >= 0:
                    seen.add(like)
                    todo.append((x["eq"] - len(allow), j, x, allow))
            todo.sort(key=lambda z: z[:2])
            for _, j, x, allow in todo[: int(most)]:
                if only and j != int(only):
                    continue
                lat = w.lattice(pf.bits(allow))
                inside = lambda k: zs.in_lattice(lat, w.goal(k))  # noqa: B023, E731
                memo = {}
                en = lambda k: memo[k] if k in memo else memo.setdefault(k, inside(k))  # noqa: B023, E731
                eq = [i for i in c.vev if en((i,))]
                for hd in x["H_d"]:
                    z = start(c, h, at[hd], float(seconds), allow, eq, en)
                    n["none" if z is None else "time" if z is False else "feasible"] += 1
                    if z:
                        found.append(z[0] - c.full)
                        with open(out, "a", encoding="utf8") as f:
                            f.write(json.dumps({"key": c.key, "H_u": r["H_u"], "order": r["order"], "W": x["W"], "class": j, "H_d": hd, "r": c.full, "objective": z[0], "bound": z[1], "on": [c.name[i] for i in z[2]], "eq": len(z[3]), "allow": [c.name[i] for i in allow], "y": [round(float(v), 6) for v in z[4]]}) + "\n")  # fmt: skip
            print(c.key, r["H_u"], "order", r["order"], "classes", len(r["list"]), "D-flat and different", len(todo), n, "best objective - r", sorted(found)[::-1][:8], f"{time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    import sys

    main(*sys.argv[1:])

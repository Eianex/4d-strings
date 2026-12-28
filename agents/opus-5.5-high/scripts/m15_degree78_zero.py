# ruff: noqa: E402, E501, I001
r"""The stored zero of m15-exact with the leading products of degree 7 and 8 calculated instead of drawn (task m15-degree78, item 2).

The value of one term fixes a hidden invariant, and with it the partner terms of the same multiplets.  All other drawn coefficients stay exactly as they were.
Residual WITHOUT moving the point; then solved again, apart.  Reserved: miss of the forces and pairs of d, computed with the masses of m15_window (charged coefficients to degree 9, drawn), never used to move the point.
VALUES.json: {"rows": [{"F of", "vevs", "degree", "r", "error"}]}, r = d^k W / Lambda^(k-3) with the signs of the vertex operators.
Run: python FILE LABELS FIELDS CACHE VALUES.json OUT.json
"""

import copy
import json
import sys
from collections import Counter
from math import factorial

import m1_m4_vacuum as mv
import m4_exact_zero as ez  # noqa: F401  before controlled_sets_zero
import m15_window as mw
import m15_exact_branch as br
import m15_exact_box as xb
import m15_exact_zero as mz
import m15_degree78_points as pt
import numpy as np


def observables(p, seed):
    """Joint object of m15_window on the terms of P, for reading only."""
    q = copy.copy(p)
    q.val, q.c = p.val.copy(), list(p.c)
    m = mw.Masses(q, 9, seed)
    J = mw.Joint.__new__(mw.Joint)
    J.p, J.mass, J.n, J.ms, J.floors, J.roof, J.top, J.families, J.dress, J.dress_max = q, m, p.t.n, 1e6, {}, 0.5, True, 0, None, 0.5
    J.now, J.margin, J.free, J.range, J.matter = None, 3.0, (1e3, 1e9), (0.75 * mw.XST, 1.25 * mw.XST), mw.Matter(m, 9)
    return J


def put(p, b, rows):
    """[(row, old polynomial coefficient, new one, terms fixed)]; P.val, P.c and P.known changed.  With several hidden invariants in the product their numbers get the least change that gives the calculated value."""
    g, s, out = xb.groups(p), p.ex.s, []
    at = {k: i for i, k in enumerate(pt.keys(p))}
    p.c, p.known, c = [list(z) for z in p.c], np.array(p.known, bool), p.t.c
    vector = lambda i: c.vector([p.f[i], *(p.t.on[a] for a in np.repeat(np.arange(p.t.n), p.e[i].astype(int)))])  # noqa: E731
    fixed = {}
    for r in rows:
        e = tuple(np.bincount([b.names.index(v) for v in r["vevs"]], minlength=b.n).tolist())
        k = at[r["F of"], e]
        f = [c.name.index(z) for z in (r["F of"], *r["vevs"])]
        new = (mv.GST * mv.LAM) ** (len(f) - 3) * r["r"] * np.prod(s[f]) / np.prod([factorial(z) for z in Counter(f).values()])
        q, old = np.flatnonzero(g == g[k]), p.val[k]
        vs = {i: np.array(vector(i), float) for i in q}
        done = fixed.setdefault(g[k], [])
        done.append(vs[k])
        d = np.linalg.pinv(np.array(done), rcond=1e-9)[:, -1] * (new - old)  # the values put before in the same product stay
        assert abs(vs[k] @ d - (new - old)) < 1e-9 * abs(old) and all(abs(v @ d) < 1e-9 * abs(old) for v in done[:-1])
        n = 0
        for i in q:
            p.val[i] += vs[i] @ d
            # exact fractions only matter for more digits than a double has: the sum is kept with its new value on the first invariant
            z = [v for _, v in p.c[i]]
            p.c[i] = [(a + (p.val[i] - sum(u * float(v) for u, v in p.c[i])) / float(z[0]) if m == 0 else a, v) for m, (a, v) in enumerate(p.c[i])]
            if np.linalg.matrix_rank(np.array([*done, vs[i]]), tol=1e-9) == np.linalg.matrix_rank(np.array(done), tol=1e-9):
                p.known[i], n = True, n + 1
        out.append((r, old, new, n))
    return out


def missing(p, b, y, near=2.5, tries=8):
    """[(equation, exponents)] not listed, of any degree, within e^NEAR of the largest NON-ZERO term of their equation at Y.  Multiples of a found product by a neutral one are not looked for, as in m15_exact_zero.renew."""
    r = mz.Rho(p)
    r(y[: p.t.n])
    cost, new = np.maximum(r.even, 1e-3), []
    for i, j in enumerate(p.rows):
        f, s = p.t.c.name[j], p.r == i
        listed, live = {tuple(e) for e in p.e[s].astype(int).tolist()}, s & (np.abs(p.val) > 0)
        if not live.any():
            print("no term left in", f)
            continue
        u, cuts = (p.e[live] @ cost).min(), []
        for _ in range(tries):
            z = b.least(f, cost, cuts)
            if z is None or z[0] > u + near:
                break
            cuts.append(z[1])
            if tuple(z[1]) not in listed:
                new.append((f, z[1]))
    return new


def settle(p, b, y, J, seed, rounds=6):
    """Missing terms put in (drawn, law of sizes) and Newton in turn: the record of the rounds and the last point."""
    log, y0 = [], y
    for _ in range(rounds):
        new = missing(p, b, y)
        if not new:
            break
        k = mz.add(p, new, seed)
        a = pt.residual(p, y)
        how, z, c = pt.again(p, y)
        log.append({"missing terms": len(new), "terms added": k, "degrees": sorted({sum(e) + 1 for _, e in new}), "equations": sorted({f for f, _ in new}), "point not moved": a, "how": how})
        if z is None:
            return {"rounds": log, "lost": True}, None
        y = z
    return {"rounds": log, "still missing": len(missing(p, b, y)), "end": pt.residual(p, y) | pt.state(p, y, y0, J)}, y


def leading(p, b, y, files):
    """Products above 5 % of the largest term of an equation, as in m15_exact_branch.judge: numbers by (degree, twist fields) of the ones not calculated, and the short ones by name."""
    from generic_count_zeros import Rule

    ru, c = Rule(files[1], files[2]), p.t.c
    w = np.abs(np.exp(p.e @ y[: p.t.n]) * p.val)
    share = w / np.array([w[p.r == i].max() for i in range(p.ne)])[p.r]
    g, zero = xb.groups(p), p.val == 0
    out, short, known = Counter(), [], 0
    for a in sorted(set(g[share > 0.05])):
        k = max(np.flatnonzero((g == a) & ~zero), key=lambda k: share[k])
        if p.known[k]:
            known += 1
            continue
        f = [p.f[k], *(p.t.on[i] for i in np.repeat(np.arange(p.t.n), p.e[k].astype(int)))]
        at = [ru.at.get(tuple(c.q[j].tolist())) for j in f]
        t = sum(bool(ru.amp.al.tw[z[0]]) for z in at) if all(at) else -1
        out[f"degree {int(p.k[k])}, {t} twist"] += 1
        if p.k[k] <= 8 and t <= 2:
            short.append([b.eqs[p.r[k]], b.word(p.e[k]), int(p.k[k]), t, round(float(share[k]), 3)])
    return {"calculated": known, "drawn": sum(out.values()), "drawn, at most two twist fields": sum(v for k, v in out.items() if int(k.split()[-2]) <= 2), "drawn by degree and twist fields": dict(sorted(out.items(), key=lambda x: (int(x[0].split()[1][:-1]), x[0]))), "drawn of degree 7 and 8 with at most two twist fields": short}


def main(labels, fields, cache, values, out):
    o = json.loads((mw.DATA / "m15_exact_zero.json").read_text())
    rows = json.load(open(values))["rows"]
    p, b = br.build((labels, fields, cache), o["seed"], o["added"])
    n = p.t.n
    y = np.array([o["vevs"][k] for k in b.names]).T.ravel()
    J = observables(p, o["seed"])
    res = {"as stored": pt.residual(p, y) | pt.state(p, y, y, J)}
    print(res, flush=True)
    keep = p.val.copy(), list(p.c), p.known.copy()
    for name, some in (("degree 7", [r for r in rows if r["degree"] == 7]), ("degree 7 and 8", rows)):
        p, b = br.build((labels, fields, cache), o["seed"], o["added"])
        J = observables(p, o["seed"])
        done = put(p, b, some)
        a = pt.residual(p, y)
        zero = np.abs(p.val) < 1e-9 * np.abs(keep[0])
        soft = np.where(zero, 1e-12 * keep[0], p.val)
        p.val = soft
        how, z, c = pt.again(p, y, keep[0])
        p.val = np.where(zero, 0, soft)
        z = None if z is None else p.newton(z)
        res[name] = {"put": [{"F of": r["F of"], "vevs": " ".join(r["vevs"]), "drawn": abs(u), "calculated": abs(v), "ratio": abs(v / u), "terms": k} for r, u, v, k in done], "point not moved": a, "solved again": {"how": how, "sum of squares left": c} | ({} if z is None else pt.residual(p, z) | pt.state(p, z, y, J)), "vevs": None if z is None else {b.names[i]: [float(z[i]), float(z[n + i])] for i in range(n)}}
        print(name, {k: v for k, v in res[name].items() if k != "vevs"}, flush=True)
        if z is not None:                                                  # what the drop of these terms leaves uncontrolled: missing terms of any degree at the new point
            eff = br.shift(p, z)
            res[name]["largest move of a vev per unit of residual"] = float(f"{eff.max():.3g}")
            res[name]["missing terms"], u = settle(p, b, z, J, o["seed"])
            if u is not None:
                res[name]["leading at the end"] = leading(p, b, u, (labels, fields, cache))
                res[name]["vevs at the end"] = {b.names[i]: [float(u[i]), float(u[n + i])] for i in range(n)}
            print("missing terms", res[name]["missing terms"], res[name].get("leading at the end"), flush=True)
    json.dump(res, open(out, "w"), indent=1, default=float)


if __name__ == "__main__":
    main(*sys.argv[1:])

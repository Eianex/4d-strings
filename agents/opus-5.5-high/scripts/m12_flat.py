# ruff: noqa: E501
r"""Flat directions of W of 681DC3917E31 (M12), character 3, with small vevs: supports (sets of components on) for which every term of every F up to degree DEG vanishes by itself (task m12-higher).

A monomial forbids a support unless at least two of its factors are off (F_i of an off field also counts). D of the Cartan part is a linear condition on |x|^2; the rest of D is solved afterwards by the gauge flow.
find FILES DEG COUNT SEED TOP OUT.jsonl        COUNT mixed integer programmes with random rewards for the fields on; largest vev at most TOP
matter FILES FIELDS POINTS OUT.jsonl VEVS       ranks of the matter blocks at the points
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python agents/opus-5.5-high/scripts/m12_flat.py MODE ...
"""

import json
import sys
import time

import m12_higher_vacuum as hv
import m12_vacuum as mv
import numpy as np
import wide2_chosen as w2


def programme(a, w, top, deg=None, off=(), on=()):
    """Support with the largest sum of rewards W: (on / off, |x|^2) or None. DEG: highest degree of W kept."""
    from scipy.optimize import Bounds, LinearConstraint, milp

    p, full = a.p, a.full
    n = p.n
    act = np.abs(full.co) > 1e-13 if deg is None else (np.abs(full.co) > 1e-13) & (p.ex.sum(1) <= deg)
    e = p.ex[act].astype(float)
    k = len(full.gen) - 2 * len(full.roots)
    d = np.array([np.real(np.diag(g)) for g in full.gen[:k]])
    t2 = top**2
    con = [LinearConstraint(np.hstack([e, 0 * e]), -np.inf, e.sum(1) - 2), LinearConstraint(np.hstack([0 * d, d * t2]), np.array(full.fi[:k]), np.array(full.fi[:k])),
           LinearConstraint(np.hstack([-np.eye(n), np.eye(n)]), -np.inf, 0), LinearConstraint(np.hstack([np.eye(n), -np.eye(n)]), -np.inf, 1 - 1e-3)]
    lo, hi = np.zeros(2 * n), np.ones(2 * n)
    hi[list(off)] = 0
    lo[list(on)] = 1
    r = milp(np.r_[-w, np.zeros(n)], constraints=con, integrality=np.r_[np.ones(n), np.zeros(n)], bounds=Bounds(lo, hi), options={"time_limit": 60, "mip_rel_gap": 0.01})
    return None if r.x is None else (r.x[:n] > 0.5, r.x[n:] * t2)


def least(a, deg=None):
    """Smallest largest vev allowed by the flat supports (bisection)."""
    lo, hi = 0.07, 2.0
    if programme(a, np.zeros(a.p.n), hi, deg) is None:
        return None
    while hi / lo > 1.03:
        m = (lo * hi) ** 0.5
        if programme(a, np.zeros(a.p.n), m, deg) is None:
            lo = m
        else:
            hi = m
    return hi


def blocks(files, top):
    """{block: (shape, [(row, column, vevs)])} of the pairs with at most TOP vevs, and the rank wanted: every pair but one Higgs pair."""
    import m12_matter as mm
    from e62f_set_rules import bar

    f = files.split(",")
    m = mm.Matter(f[0], f[1], int(top))
    c, li = m.c, {}
    for t in m.st:
        for ph in (0, 1):
            q = [j for j in m.st[t] if c.phase[j] == ph]
            if q:
                li[t, ph] = q
    shape = {}
    for (t, ph), q in li.items():
        b = bar(t)
        if t == "1" or (b, ph) not in li or b < t:
            continue
        shape[f"{t}-{b} {ph}"] = len(q), len(li[b, ph])
        m.add(f"{t}-{b} {ph}", [q, li[b, ph]], int(top))
    m.fix()
    out = {k: (s, set()) for k, s in shape.items()}
    at = {int(v): i for i, v in enumerate(c.v)}
    for _, lst, b, val in m.rows:
        for r, (name, i, y, g, _) in enumerate(lst):
            if (np.abs(b[r]).max() > 1e-9) if val is None else abs(val[r]) > 1e-9:
                out[name][1].add((*i, tuple(sorted({at[int(j)] for j in g[2:]}))))
    want = {k: min(s) for k, s in shape.items()}
    want["H-L 1"] -= 1
    return {k: (s, sorted(e), want[k]) for k, (s, e) in out.items()}


def massive(a, bl, top, deg=None, reward=None, hard=False, seconds=300, skip=(), gap=0.01):
    """Mixed integer programme: flat support with the most massive pairs (a matching of non-vanishing entries in every block; necessary for the rank). (on, |x|^2, {block: matched}, bound) or None."""
    import scipy.sparse as sp
    from scipy.optimize import Bounds, LinearConstraint, milp

    p, full = a.p, a.full
    n = p.n
    act = np.abs(full.co) > 1e-13 if deg is None else (np.abs(full.co) > 1e-13) & (p.ex.sum(1) <= deg)
    e = np.unique(p.ex[act], axis=0).astype(float)
    k = len(full.gen) - 2 * len(full.roots)
    d = np.array([np.real(np.diag(g)) for g in full.gen[:k]])
    t2 = top**2
    mons, edge = {}, []
    for name, (_, es, _) in bl.items():
        by = {}
        for i, j, y in es:
            by.setdefault((i, j), []).append(mons.setdefault(y, len(mons)))
        edge += [(name, i, j, ms) for (i, j), ms in by.items()]
    M, N = len(mons), len(edge)
    size = 2 * n + M + N
    R, C, V, lo, hi = [], [], [], [], []

    def row(items, a0, b0):
        for c_, v_ in items:
            R.append(len(lo))
            C.append(c_)
            V.append(v_)
        lo.append(a0)
        hi.append(b0)

    for q in e:
        row([(i, q[i]) for i in np.flatnonzero(q)], -np.inf, q.sum() - 2)
    for q, z in zip(d, full.fi[:k], strict=True):
        row([(n + i, q[i] * t2) for i in np.flatnonzero(np.abs(q) > 1e-12)], z, z)
    for i in range(n):
        row([(n + i, 1), (i, -1)], -np.inf, 0)
        row([(i, 1), (n + i, -1)], -np.inf, 1 - 1e-3)
    for y, m in mons.items():
        for i in y:
            row([(2 * n + m, 1), (i, -1)], -np.inf, 0)
    for r, (_, _, _, ms) in enumerate(edge):
        row([(2 * n + M + r, 1), *((2 * n + m, -1) for m in set(ms))], -np.inf, 0)
    for name, (s, _, want) in bl.items():
        for ax in (0, 1):
            for z in range(s[ax]):
                it = [(2 * n + M + r, 1) for r, q in enumerate(edge) if q[0] == name and q[1 + ax] == z]
                if it:
                    row(it, -np.inf, 1)
        row([(2 * n + M + r, 1) for r, q in enumerate(edge) if q[0] == name], want if hard and name not in skip else -np.inf, want)
    A = sp.csr_matrix((V, (R, C)), shape=(len(lo), size))
    w = np.zeros(size)
    w[2 * n + M :] = -1
    if reward is not None:
        w[:n] = -reward
    r = milp(w, constraints=LinearConstraint(A, lo, hi), integrality=np.r_[np.ones(n), np.zeros(n + M), np.ones(N)], bounds=Bounds(0, 1), options={"time_limit": seconds, "mip_rel_gap": gap})
    if r.x is None:
        return None
    got = {name: int(round(sum(r.x[2 * n + M + q] for q, z in enumerate(edge) if z[0] == name))) for name in bl}
    return r.x[:n] > 0.5, r.x[n : 2 * n] * t2, got, float(-r.mip_dual_bound)


def best(files, deg, vevs, top, seconds):
    a = hv.Path(files, int(deg), 0)
    bl = blocks(files, vevs)
    print({k: (s, len(e), w) for k, (s, e, w) in bl.items()}, flush=True)
    t0 = time.time()
    for name in bl:                                              # each block alone
        r = massive(a, {name: bl[name]}, float(top), seconds=60)
        print(name, "wanted", bl[name][2], "alone", None if r is None else (r[2], round(r[3], 2)), f"{time.time() - t0:.0f} s", flush=True)
    r = massive(a, bl, float(top), seconds=float(seconds))
    if r:
        print("all together", r[2], "bound", r[3], "of", sum(b[2] for b in bl.values()), "fields on", int(r[0].sum()), f"{time.time() - t0:.0f} s", flush=True)


def find(files, deg, count, seed, top, out):
    a = hv.Path(files, int(deg), 0)
    t0 = time.time()
    print("degree", deg, "monomials", int((np.abs(a.full.co) > 1e-13).sum()), "least largest vev of a flat support", least(a), f"{time.time() - t0:.0f} s", flush=True)
    rng = np.random.default_rng(int(seed))
    nm = [a.p.c.name[j] for j in a.p.c.v]
    seen = set()
    for k in range(int(count)):
        r = programme(a, rng.exponential(size=a.p.n) ** 1.0 if k else np.ones(a.p.n), float(top))
        if r is None:
            print(k, "none", flush=True)
            continue
        s, y = r
        key = tuple(np.flatnonzero(s))
        if key in seen:
            continue
        seen.add(key)
        x = np.sqrt(np.maximum(y, 0)) * s * np.exp(2j * np.pi * rng.random(len(s)))
        x = a.full.flat(x, 3000)
        a.put(a.z1)
        f = float(np.abs(a.sy.grad(x)).max())
        o = {"k": k, "on": [nm[i] for i in key], "V": float(np.sum(a.sy.res(x) ** 2)), "largest |F|": f, "largest vev": float(np.abs(x).max()), "on after the flow": int((np.abs(x) > 1e-6).sum()), "orbit": mv.numrank(mv.orbit(a.full, x))[0], "rank of W''": mv.numrank(a.sy.hess(x))[0],
             "x": [[float(q.real), float(q.imag)] for q in x]}
        with open(out, "a") as h:
            h.write(json.dumps(o) + "\n")
        print({q: v for q, v in o.items() if q not in ("x",)}, f"{time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])

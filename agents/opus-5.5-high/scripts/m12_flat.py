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
        for r, (name, i, _, g, _) in enumerate(lst):
            if (np.abs(b[r]).max() > 1e-9) if val is None else abs(val[r]) > 1e-9:
                out[name][1].add((*i, tuple(sorted({at[int(j)] for j in g[2:]}))))
    want = {k: min(s) for k, s in shape.items()}
    want["H-L 1"] -= 1
    return {k: (s, sorted(e), want[k]) for k, (s, e) in out.items()}


def massive(a, bl, top, deg=None, reward=None, hard=False, seconds=300, skip=(), gap=0.01, fixed=None, weight=None):
    """Mixed integer programme: flat support with the most massive pairs (a matching of non-vanishing entries in every block; necessary for the rank). (on, |x|^2, {block: matched}, bound) or None."""
    import scipy.sparse as sp
    from scipy.optimize import Bounds, LinearConstraint, milp

    p, full = a.p, a.full
    n = p.n
    act = np.abs(full.co) > 1e-13 if deg is None else (np.abs(full.co) > 1e-13) & (p.ex.sum(1) <= deg)
    e = np.unique(p.ex[act], axis=0).astype(float)
    if deg == 9:                                                 # every term of degree 9 that the charges allow
        e = np.vstack([e, a.nine])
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
    w[2 * n + M :] = [-(weight or {}).get(q[0], 1) for q in edge]
    if reward is not None:
        w[:n] = -reward
    b0, b1 = np.zeros(size), np.ones(size)
    for i, z in (fixed or {}).items():
        b0[i] = b1[i] = z
    r = milp(w, constraints=LinearConstraint(A, lo, hi), integrality=np.r_[np.ones(n), np.zeros(n + M), np.ones(N)], bounds=Bounds(b0, b1), options={"time_limit": seconds, "mip_rel_gap": gap})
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


def climb(files, deg, vevs, top, seed, seconds, out, free=26, heavy=""):
    """Large neighbourhood search for the support with the most massive pairs: all but FREE random components stay as they are, the programme decides the rest."""
    a = hv.Path(files, min(int(deg), 8), 0)
    if int(deg) == 9:
        a.nine = np.array([np.bincount(r, minlength=a.p.n) for r in a.p.c.terms((), 9).astype(int)], float)
    bl = blocks(files, vevs)
    nm = [a.p.c.name[j] for j in a.p.c.v]
    rng = np.random.default_rng(int(seed))
    we = {q: 3 for q in heavy.split(",") if q}                      # blocks that count three times
    t0, n, sc = time.time(), a.p.n, lambda r: sum(v * we.get(q, 1) for q, v in r[2].items()) + 0.01 * r[0].sum()
    # e-eb 0 loses one pair to the charged vector
    bl["e-eb 0"] = (*bl["e-eb 0"][:2], 2)
    cur, k = None, 0
    while cur is None:
        q = next(iter(we), list(bl)[int(rng.integers(len(bl)))])
        cur = massive(a, {q: bl[q]}, float(top), int(deg), seconds=30, reward=0.2 * rng.exponential(size=n))
    cur = (cur[0], cur[1], {}, 0)
    while time.time() - t0 < float(seconds):
        k += 1
        move = set(rng.choice(n, int(free), replace=False).tolist())
        r = massive(a, bl, float(top), int(deg), seconds=20, reward=np.full(n, 0.01), weight=we, fixed={i: float(cur[0][i]) for i in range(n) if i not in move})
        if r is not None and (not cur[2] or sc(r) >= sc(cur) - 1e-9):
            if not cur[2] or sc(r) > sc(cur) + 1e-6:
                print(k, r[2], "total", sum(r[2].values()), "of", sum(b[2] for b in bl.values()), "on", int(r[0].sum()), "largest vev", round(float(r[1].max() ** 0.5), 3), f"{time.time() - t0:.0f} s", flush=True)
            cur = r
    o = {"flat to degree": int(deg), "vevs": int(vevs), "seed": int(seed), "matched": cur[2], "on": [nm[i] for i in np.flatnonzero(cur[0])], "size": cur[1].tolist()}
    with open(out, "a") as h:
        h.write(json.dumps(o) + "\n")
    print(o["on"], flush=True)


def points(files, solutions, out, draws=6):
    """The programme's supports as points: random phases, all of D (gauge flow), F to the degree of the table, ranks, and terms of higher degree that would touch the support."""
    a = hv.Path(files, 8, 0)
    n = a.p.n
    nm = [a.p.c.name[j] for j in a.p.c.v]
    high = {d: np.array([np.bincount(r, minlength=n) for r in a.p.c.terms((), d).astype(int)]) for d in (9,)}
    print("terms allowed by the charges", {d: len(e) for d, e in high.items()}, flush=True)
    for k, r in enumerate(map(json.loads, open(solutions))):
        on = np.array([q in r["on"] for q in nm])
        best = None
        for s in range(int(draws)):
            x = np.sqrt(np.maximum(r["size"], 0)) * on * np.exp(2j * np.pi * np.random.default_rng(s).random(n))
            x = a.full.flat(x, 4000)
            v = float(np.sum(a.sy.res(x) ** 2))
            if best is None or v < best[0]:
                best = v, x
        v, x = best
        o = {"line": k, "start": k, "deg": 8, "draw": 0, "flat to degree": r["flat to degree"], "matched": r["matched"], "V": v, "largest |F|": float(np.abs(a.sy.grad(x)).max()), "on": int((np.abs(x) > 1e-6).sum()), "off component switched on by the flow": [nm[i] for i in np.flatnonzero((np.abs(x) > 1e-6) & ~on)],
             "vevs on: least, median, largest": [float(q) for q in np.quantile(np.abs(x[np.abs(x) > 1e-6]), [0, 0.5, 1])], "orbit": mv.numrank(mv.orbit(a.full, x))[0], "rank of W''": mv.numrank(a.sy.hess(x))[0]}
        s = np.abs(x) > 1e-6
        for d, e in high.items():
            outside = (e * ~s).sum(1)
            o[f"degree {d}: terms on the support, with one field off"] = [int((outside == 0).sum()), int((outside == 1).sum())]
        with open(out, "a") as h:
            h.write(json.dumps({**o, "x": {q: [str(float(z.real)), str(float(z.imag))] for q, z in zip(nm, x, strict=True)}}) + "\n")
        print(o, flush=True)


def first(c, on, f=(), off=False, most=60):
    """Least number of vevs of the fields ON (positions among the neutral ones) that the charges, the plane rotations (lower bound part) and the fixed points allow next to the fields F, or None (never).
    OFF: one more neutral field, any that is not in ON."""
    from scipy.optimize import Bounds, LinearConstraint, milp

    v = [c.v[i] for i in on]
    w = [j for i, j in enumerate(c.v) if i not in set(on)] if off else []
    f = list(f)
    n, k = len(v), len(w)
    base = lambda q: q[f].sum(0) if f else np.zeros(q.shape[1])  # noqa: E731
    al = v + w
    # variables: powers, m (3), multiples for the two fixed point rules
    pad = np.zeros
    A = [np.hstack([c.p[al].T, pad((22, 5))])]
    b = [-base(c.p)]
    A.append(np.hstack([c.r[al].T, 6 * np.eye(3), pad((3, 2))]))
    b.append(-6 - base(c.r))
    A.append(np.hstack([c.g[al][:, :2].T, pad((2, 3)), -np.diag([6, 3])]))
    b.append(-base(c.g[:, :2]))
    con = [LinearConstraint(np.vstack(A), np.concatenate(b), np.concatenate(b))]
    if off:
        con.append(LinearConstraint(np.r_[pad(n), np.ones(k), pad(5)][None], 1, 1))
    hi = np.r_[np.full(n, most), np.ones(k), np.full(3, 200), np.full(2, 200)]
    r = milp(np.r_[np.ones(n + k), pad(5)], constraints=con, integrality=np.ones(n + k + 5), bounds=Bounds(np.r_[pad(n + k + 3), np.full(2, -200)], hi), options={"time_limit": 60})
    return int(round(r.fun)) if r.x is not None else "never" if r.status == 2 else "not decided"


def orders(files, solutions, out):
    """For every support: the first degree of W on it, with one field off, and the first number of vevs for every charged pair."""
    import m12_matter as mm
    from e62f_set_rules import bar

    f = files.split(",")
    c = mm.Matter(f[0], f[1], 1).c
    nm = [c.name[j] for j in c.v]
    li = {}
    for j, t in enumerate(c.type):
        li.setdefault((t, c.phase[j]), []).append(j)
    for k, r in enumerate(map(json.loads, open(solutions))):
        on = [i for i, q in enumerate(nm) if q in r["on"]]
        o = {"line": k, "flat to degree": r["flat to degree"], "first degree of W on the support": first(c, on), "with one field off": first(c, on, off=True)}
        for (t, ph), q in li.items():
            b = bar(t)
            if t == "1" or (b, ph) not in li or b < t:
                continue
            o[f"{t}-{b} {ph}"] = [[first(c, on, (i, j)) for j in li[b, ph]] for i in q]
        with open(out, "a") as h:
            h.write(json.dumps(o) + "\n")
        print(json.dumps(o), flush=True)


def certify(files, solutions, out, seed=0):
    """The supports with 90 digits. The point starts on the support itself, where every term of F is absent, and moves only with exact elements exp(h) of the complexified hidden group
    (whole-number generators, Taylor series), so F stays zero; D with every hidden generator is solved by damped Newton. F is evaluated at the end, not solved."""
    import m12_matter as mm
    import mpmath as mp

    mp.mp.dps = 90
    a = hv.Path(files, 8, 0)
    full, m, move = mm.many(a.p, a.tab.coefficients(a.z1))
    m.co = [q if abs(q) > 1e-12 else mp.mpc(0) for q in m.co]    # rounding of the table on terms that are exactly zero
    n = a.p.n
    nm = [a.p.c.name[k] for k in a.p.c.v]
    rows = [np.array(r, float) for r in m.rows]
    es = [np.rint(e) for e in full.roots]
    assert max(np.abs(e - r).max() for e, r in zip(full.roots, es, strict=True)) < 1e-12
    gen = [np.diag(r).astype(complex) / 6 for r in rows] + [g for e in es for g in (e + e.T, 1j * (e - e.T))]
    size = lambda d: mp.fsum(q * q for q in d)  # noqa: E731
    for r in map(json.loads, open(solutions)):
        ph = np.random.default_rng(int(seed)).random(n)
        y = [mp.sqrt(mp.mpf(max(q, 0))) * mp.expjpi(2 * mp.mpf(float(t))) if k in r["on"] else mp.mpc(0) for q, t, k in zip(r["size"], ph, nm, strict=True)]

        def move_by(y, c):
            h = {}
            for g, z in zip(gen, c, strict=True):
                for i, k in zip(*np.nonzero(g), strict=True):
                    v = g[i, k]
                    h[i, k] = h.get((i, k), mp.mpc(0)) + z * (mp.mpc(mp.mpf(round(6 * v.real)) / 6, mp.mpf(round(v.imag))))
            t, o = list(y), list(y)
            for q in range(1, 400):
                w = [mp.mpc(0)] * n
                for (i, k), v in h.items():
                    if t[k]:
                        w[i] += v * t[k] / q
                t = w
                o = [u + v for u, v in zip(o, w, strict=True)]
                if max(abs(v) for v in t) < mp.mpf(10) ** -88:
                    break
            return o

        d = m.d(y)
        for it in range(200):  # noqa: B007
            if size(d) < mp.mpf(10) ** -120:
                break
            x = np.array([complex(q) for q in y])
            t = np.array([g @ x for g in gen]).T
            j = [2 * (np.array(rows) * x.conj()) @ t]
            for e in full.roots:
                z = 2 * (x.conj() @ e @ t + (e @ x) @ t.conj())
                j += [z.real[None], z.imag[None]]
            j = np.vstack([q.real for q in j])
            big = max(abs(q) for q in d)
            c = np.linalg.lstsq(j, -np.array([float(q / big) for q in d]), rcond=1e-12)[0]
            c = [mp.mpf(float(q)) * big for q in c]
            k = min(mp.mpf(1), mp.mpf(1.5 / max(np.abs(sum(float(q) * g for q, g in zip(c, gen, strict=True))).max(), 1e-300)))
            norm = lambda y: size([abs(q) for q in y]) / 2  # noqa: E731
            fi = mp.fsum(q * g / 6 for q, g in zip(c, m.goal, strict=False))
            while True:                                          # |x|^2 / 2 - FI . h is convex along the group and has its minimum at D = 0
                w = move_by(y, [k * q for q in c])
                if norm(w) - k * fi <= norm(y) * (1 + mp.mpf(10) ** -80) or k < 1e-9:
                    break
                k /= 2
            dn = m.d(w)
            y, d = w, dn
        vf = size([abs(q) for q in m.f(y)])
        o = {"on": len(r["on"]), "flat to degree": r["flat to degree"], "steps": it, "V of F": mp.nstr(vf, 5), "V of D": mp.nstr(size(d), 5), "coefficients moved by": float(move), "D equations": len(d), "largest vev": float(max(abs(q) for q in y))}
        with open(out, "a") as h_:
            h_.write(json.dumps(o) + "\n")
        print(o, flush=True)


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

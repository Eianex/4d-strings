# ruff: noqa: E402, E501, I001
r"""The branch of zeros of M15 = 3D9BBDB6B447 along which the series of W comes under control, and what it needs (task m15-exact).

pool      zeros of W to degree 9 from random starts, each moved to the smallest rho it reaches (m15_exact_zero.control)
down      the leading terms of ANY degree that are missing (integer programme, m15_exact.Branch.least) put in after every step, rho lowered again: a branch is under control if rho keeps falling and no new terms appear
complete  at one point: every missing term of any degree whose effect on the logarithm of a vev, |J^+| times its share, passes EFFECT; exact zeros of the closed rule are left out by hand (OUT)
judge     70 digits; residual when terms are added WITHOUT moving the point, by degree and by size; box of the drawn coefficients; every drawn coefficient taken away one at a time; masses with drawn coefficients
State files: JSON {seed, rho, vevs {name: [log, phase]}, added [[equation, "vevs"]]}.  Law of sizes for what is not calculated: (g_st Lambda)^(k - 3), one drawn number per hidden invariant.
Run: python FILE pool LABELS FIELDS CACHE SEED STARTS OUT.pkl | down LABELS FIELDS CACHE POOL.pkl START ROUNDS OUT.pkl | complete LABELS FIELDS CACHE PATH.pkl NUMBER EFFECT OUT.json | judge LABELS FIELDS CACHE STATE.json OUT.json DRAWS | store LABELS FIELDS CACHE STATE.json JUDGED.json OUT.json
"""

import json
import pickle
import sys
import time
import types
from math import lgamma

import m15_exact as mx  # before controlled_sets_zero
import m15_exact_box as xb
import m15_exact_zero as mz
import controlled_sets_zero as cz
import m1_m4_vacuum as mv
import mpmath as mp
import numpy as np

SAME = ("12.1", "56.0", "56.2")                                             # these three equations follow from the others (hidden gauge symmetry)


def build(files, seed=1, added=(), top=9):
    p = mz.scaled(mx.problem(*files, top, seed))
    p.val = p.val.copy()
    b = mx.Branch(p)
    ex = lambda s: tuple(np.bincount([b.names.index(v) for v in s.split()], minlength=b.n).tolist())  # noqa: E731
    mz.add(p, [(f, ex(s) if isinstance(s, str) else tuple(s)) for f, s in added], seed)
    return p, b


def pool(files, seed, starts, out):
    p, _ = build(files, seed)
    n, res = p.t.n, []
    for s in range(starts):
        rng = np.random.default_rng(s)
        y0 = mz.load(p, s % 5) + np.r_[0.5 * rng.normal(size=n), rng.uniform(-1, 1, n)]
        _, c, y = cz.start(p, (0.36, 0.45, 0.55)[s % 3], s, 250, y0)
        z = p.newton(y) if c < 1e-2 else None
        if z is None:
            print(s, "no zero", flush=True)
            continue
        now, z, _ = mz.control(p, z, 40)
        res.append((now, s, z))
        print(s, "rho", round(float(np.exp(now)), 3), "largest vev", round(float(np.exp(z[:n].max())), 3), flush=True)
        pickle.dump(res, open(out, "wb"))


def down(files, zeros, start, rounds, out, seed=1):
    p, b = build(files, seed)
    now, _, z = next(a for a in pickle.load(open(zeros, "rb")) if a[1] == start)
    n, rec, path, t0 = p.t.n, [], [], time.time()
    for k in range(rounds):
        new = mz.renew(p, b, z, record=rec, seed=seed)
        u = p.newton(z)
        if u is None:
            _, c, u = cz.start(p, 0.62, 0, 300, z)
            u = p.newton(u) if c < 1e-2 else None
        if u is None:
            print(k, "lost", flush=True)
            break
        now, z, _ = mz.control(p, u, 40, width=0.4, low=np.log(1e-60), goal=now - 1.0)
        path.append((now, z.copy()))
        print(k, "new terms", new, "rho", f"{np.exp(now):.3g}", "vevs", f"{np.exp(z[:n].max()):.2g} {np.exp(z[:n].min()):.0e}", f"{time.time() - t0:.0f} s", flush=True)
        pickle.dump((path, rec), open(out, "wb"))
        if k > 2 and now > path[-3][0] - 0.05 or now < np.log(0.02) and not new:
            break


def shift(p, y):
    """Largest change of the logarithm of a vev per unit of every normalised F equation."""
    j = np.linalg.pinv(p.every(y)[1], rcond=1e-12)
    return np.array([np.abs(j[: p.t.n, [i, p.ne + i]]).max() for i in range(p.ne)])


def complete(files, path, number, effect, out, rounds=6, more=6, seed=1, forbid=(), y=None, rec=None):
    """See the head; FORBID: [(equation, "vevs")] that the closed rule makes zero."""
    if rec is None:
        path, rec = pickle.load(open(path, "rb"))
        y = path[number][1]
    p, b = build(files, seed)
    word = lambda e: e if isinstance(e, str) else b.word(e)  # noqa: E731
    no = {(f, word(e)) for f, e in forbid}
    rec = [(f, word(e)) for f, e in rec if (f, word(e)) not in no]
    p, b = build(files, seed, rec)
    for f, e in no:
        b.out.setdefault(f, []).append(tuple(np.bincount([b.names.index(v) for v in e.split()], minlength=b.n).tolist()))
    n, r, g, t0 = p.t.n, mz.Rho(p), float(np.log(mv.GST * mv.LAM)), time.time()
    y = p.newton(y)
    for it in range(rounds):
        r(y[:n])
        cost, eff = np.maximum(r.even, 1e-3), shift(p, y)
        size = np.bincount(p.r, np.abs(np.exp(p.e @ y[:n]) * p.val), p.ne)
        new, left = [], []
        for i, f in enumerate(b.eqs):
            if f in SAME:
                continue
            q = np.flatnonzero(p.r == i)
            c = p.e[q] @ cost
            lim, cuts = c.min() + max(1.0, np.log(eff[i] / effect)), []
            for e in sorted({tuple(p.e[k].astype(int).tolist()) for k, x in zip(q, c, strict=True) if x < lim}, key=lambda e: (sum(e), e)):
                if not any(all(x <= v for x, v in zip(a, e, strict=True)) for a in cuts):
                    cuts.append(e)
            for _ in range(more):
                z = b.least(f, cost, cuts)
                if z is None or z[0] > lim:
                    break
                e = np.array(z[1])
                cuts.append(z[1])
                new.append((f, b.word(e), float(np.exp(e @ y[:n] + (e.sum() - 2) * g - sum(lgamma(a + 1) for a in e)) / size[i] * eff[i])))
            else:
                left.append(f)
        ex = [(f, tuple(np.bincount([b.names.index(v) for v in s.split()], minlength=n).tolist())) for f, s, _ in new]
        k = mz.add(p, ex, seed)
        rec += [a[:2] for a in new]
        res = float(np.abs(p.every(y)[0][: 2 * p.ne]).max())
        u = p.newton(y)
        if u is None:
            u = p.newton(cz.start(p, 0.62, 0, 300, y)[2])
        print(it, "missing", len(new), "terms", k, "residual without moving", round(res, 4), "more in", left, f"{time.time() - t0:.0f} s", "LOST" if u is None else "", flush=True)
        if u is None:
            return None
        print("   moved by a factor", round(float(np.exp(np.abs(u - y)[:n].max())), 2), "rho", round(float(np.exp(r(u[:n])[0])), 4), flush=True)
        y = u
        json.dump({"seed": seed, "effect": effect, "rho": float(np.exp(r(y[:n])[0])), "missing in the last round": len(new), "vevs": {b.names[j]: [float(y[j]), float(y[n + j])] for j in range(n)}, "added": [list(a) for a in rec]}, open(out, "w"), indent=0)
        if not new:
            break
    return y


def residual(p, y, keep):
    w = np.exp(p.e @ (y[: p.t.n] + 1j * y[p.t.n :])) * p.val * keep
    f = np.abs(np.bincount(p.r, w.real, p.ne) + 1j * np.bincount(p.r, w.imag, p.ne)) / np.maximum(np.bincount(p.r, np.abs(w), p.ne), 1e-300)
    return round(float(f.max()), 3), round(float(np.median(f)), 3)


def steps(p, y):
    """A step without moving the point: the zero of W cut at a size (or a degree) and the residual once the next block is added: {cut: [largest and middle residual without moving, factor of the largest move after solving again]}."""
    w = np.abs(np.exp(p.e @ y[: p.t.n]) * p.val)
    share = w / np.array([w[p.r == i].max() for i in range(p.ne)])[p.r]
    val, out = p.val.copy(), {}
    for name, cuts, x in (("degree", range(8, int(p.k.max())), p.k), ("size", (0.1, 0.03, 0.01, 0.003, 0.001), -share)):
        for c in cuts:
            keep = x <= (c if name == "degree" else -c)
            p.val = np.where(keep, val, 0)
            u = p.newton(y)
            p.val = val
            if u is None:
                out[f"{name} {c}"] = None
                continue
            nxt = x <= (c + 1 if name == "degree" else -c / 3)
            v = p.newton(u)
            out[f"{name} {c}"] = [*residual(p, u, nxt), *residual(p, u, True), None if v is None else round(float(np.exp(np.abs(v - u)[: p.t.n].max())), 2)]
    return out


def judge(files, state, out, draws=20):
    o = json.load(open(state))
    p, b = build(files, o["seed"], o["added"])
    n, r, g = p.t.n, mz.Rho(p), xb.groups(p)
    y = p.newton(np.array([o["vevs"][k] for k in b.names]).T.ravel())
    good, p.every = p.every, types.MethodType(type(p).every, p)
    v, y = p.sharp(y)
    flat = p.flat(y)
    p.every = good
    w = np.abs(np.exp(p.e @ y[:n]) * p.val)
    share = w / np.array([w[p.r == i].max() for i in range(p.ne)])[p.r]
    res = {"V": mp.nstr(v, 3), "rho": float(np.exp(r(y[:n])[0])), "flat": [int(a) for a in flat[:4]], "largest vev": float(np.exp(y[:n].max())), "smallest vev": float(np.exp(y[:n].min())), "terms": len(p.k), "calculated terms": int(p.known.sum()),
           "invariant products": int(g.max() + 1), "calculated products": len(set(g[p.known])), "singular values": np.linalg.svd(good(y)[1], compute_uv=False)[60:67].tolist(),
           "leading": {f: [[b.word(p.e[k]), int(p.k[k]), bool(p.known[k]), round(float(share[k]), 3)] for k in sorted(np.flatnonzero((p.r == i) & (share > 0.05)), key=lambda k: -share[k])[:8]] for i, f in enumerate(b.eqs)},
           "drawn products above 5 %": len(set(g[(share > 0.05) & ~p.known])), "calculated products above 5 %": len(set(g[(share > 0.05) & p.known]))}
    print({k: v for k, v in res.items() if k != "leading"}, flush=True)
    res["steps"] = steps(p, y)
    print("steps", res["steps"], flush=True)
    json.dump(res, open(out, "w"), indent=0)
    res["box"] = {}
    for size, phase in ((0.3, False), (0.3, True), (1.0, True)):
        d = xb.box(p, y, size, draws, seed=1, phase=phase)
        res["box"][f"{size} {'phase' if phase else 'no phase'}"] = d
        print("box", size, phase, sum(a[0] for a in d), "of", len(d), "largest factor of a vev", [a[2] and round(a[2], 1) for a in d], "rho", [a[3] and round(a[3], 2) for a in d], flush=True)
    json.dump(res, open(out, "w"), indent=0)
    away = []
    for a in sorted(set(g[share > 0.05])):                                 # every product that leads somewhere is taken down by 1000
        z, s = xb.follow(p, y, np.where(g == a, 1e-3, 1) * p.val, r)
        k = max(np.flatnonzero(g == a), key=lambda k: share[k])
        away.append({"F": b.eqs[p.r[k]], "vevs": b.word(p.e[k]), "degree": int(p.k[k]), "calculated": bool(p.known[k]), "share": round(float(share[k]), 3), "kept": z is not None, "way": round(float(s), 3), "rho": None if z is None else round(float(np.exp(r(z[:n])[0])), 3)})
    res["away"] = away
    for a in away:
        if not a["kept"]:
            print("needed (lost when taken down by 1000):", a, flush=True)
    print("taken away one by one:", len(away), "kept", sum(a["kept"] for a in away), flush=True)
    json.dump(res, open(out, "w"), indent=0)


BLOCK = {"d": ("T", "Tb", "d71"), "e": ("e",), "L": ("Hu", "Hd", "L46"), "W": ("W",)}


def moves(p, y, mass=None):
    """Change of the logarithms of the vevs and of the mass determinants per unit change of log c, for every product of multiplets: dG + J dy = 0, smallest dy."""
    g = xb.groups(p)
    f, j = p.every(y)
    inv = np.linalg.pinv(j, rcond=1e-9)
    w = np.exp(p.e @ (y[: p.t.n] + 1j * y[p.t.n :])) * p.val * p.w
    size = np.bincount(p.r, np.abs(w), p.ne)
    grad = {} if mass is None else {k: sum(mass.logdet(b, y)[1] for b in v) for k, v in BLOCK.items()}
    names, out = [p.t.c.name[i] for i in p.t.on], []
    for a in range(g.max() + 1):
        s = np.flatnonzero(g == a)
        d = np.bincount(p.r[s], w[s].real, p.ne) + 1j * np.bincount(p.r[s], w[s].imag, p.ne)
        d /= size
        rhs = np.zeros((len(f), 2))
        rhs[: p.ne] = np.c_[d.real, -d.imag]
        rhs[p.ne : 2 * p.ne] = np.c_[d.imag, d.real]
        dy = -inv @ rhs
        big = s[np.argmax(np.abs(w[s]) / size[p.r[s]])]
        out.append({"F": p.t.c.name[p.f[big]], "vevs": " ".join(names[i] for i in np.repeat(np.arange(p.t.n), p.e[big].astype(int))), "degree": int(p.k[big]), "calculated": bool(p.known[s].all()),
                    "share": float(np.abs(w[big]) / size[p.r[big]]), "vev": float(np.linalg.norm(dy[: p.t.n], axis=1).max()), "which": names[int(np.argmax(np.linalg.norm(dy[: p.t.n], axis=1)))],
                    "masses": {k: float(np.linalg.norm(v @ dy)) for k, v in grad.items()}, "group": a})
    return sorted(out, key=lambda o: -o["vev"])


def store(files, state, judged, out):
    """The zero with 50 digits, all terms of F (a second program can check it), the judgement and the products that move it most."""
    import copy

    import m15_window as mw                                                # scripts/m15_window.py of task m15-window (branch opus-5.5-high/m15-window) must be in PYTHONPATH

    o, j = json.load(open(state)), json.load(open(judged))
    p, b = build(files, o["seed"], o["added"])
    n = p.t.n
    y = p.newton(np.array([o["vevs"][k] for k in b.names]).T.ravel())
    good, p.every = p.every, types.MethodType(type(p).every, p)
    v, y = p.sharp(y)
    check = mv.export(p, p.last, 50)
    p.every = good
    q = copy.copy(p)
    q.val, q.c = p.val.copy(), list(p.c)
    m = mw.Masses(q, 9, o["seed"])
    masses = {k: [float(f"{x:.2g}") for x in np.linalg.svd(m.matrix(k, y)[0], compute_uv=False)] for k in mw.BLOCKS}
    s = moves(p, y, m)
    print("masses in units of g_st M_s", masses)
    print("products that move a vev by more than 0.5 / 0.1 per unit of log c: calculated", *(sum(a["calculated"] and a["vev"] > x for a in s) for x in (0.5, 0.1)), "drawn", *(sum(not a["calculated"] and a["vev"] > x for a in s) for x in (0.5, 0.1)), "of", len(s))
    json.dump({"model": "3D9BBDB6B447 (M15)", "seed": o["seed"], "V": mp.nstr(v, 4), "rho": o["rho"], "vevs": {b.names[i]: [float(y[i]), float(y[n + i])] for i in range(n)}, "added": o["added"], "judged": j, "masses": masses, "moves": s[:40], "check": check}, open(out, "w"), separators=(",", ":"))


def main(what, labels, fields, cache, *a):
    f = labels, fields, cache
    if what == "pool":
        pool(f, int(a[0]), int(a[1]), a[2])
    elif what == "down":
        down(f, a[0], int(a[1]), int(a[2]), a[3])
    elif what == "complete":
        complete(f, a[0], int(a[1]), float(a[2]), a[3], forbid=json.load(open(a[4])) if len(a) > 4 else ())
    elif what == "store":
        store(f, *a)
    else:
        judge(f, a[0], a[1], int(a[2]))


if __name__ == "__main__":
    main(*sys.argv[1:])

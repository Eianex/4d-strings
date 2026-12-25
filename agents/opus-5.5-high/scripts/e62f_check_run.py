# ruff: noqa: E501, E741, B007
"""The runs of task e62f-check, in order (own code). Scratch in /tmp/e62f-check, results in data/e62f_check.json.

  class            characters left by the 37 vevs, the 58 invariant neutral fields, terms of W with none or one of the others
  terms            neutral terms of the class to degree 10 (w3..w10.npy)
  eight SEED SEC   F = 0 from random points, rescaling to D = 0, both together; walk to small |v|; multiple precision
  nine SEED SEC    the term of degree 9 switched on slowly from the points of degree 8, on the 46 fields of ON9
  ten SEED SEC [1] the same for degree 10, on the 46 fields or on all 58
  top SEED [WEIGHT] walk that enlarges the part of the cubic top field in the light H_u
  physics SEED N K [KN]  masses, light states, Yukawa matrices with up to K vevs, forces; neutrinos with up to KN vevs
"""

import itertools
import json
import pickle
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np
from e62f_check_rules import Model
from e62f_check_spectrum import hnf
from e62f_check_vacuum import SET, Potential
from mpmath import mp

T = "/tmp/e62f-check/"
DATA = Path(__file__).resolve().parents[1] / "data" / "e62f_check.json"
OFF9 = "6.2 11.0 86.0 106.1 89.0 99.1 103.5 71.0 50.0 54.0 15.0 69.0".split()  # stay at zero at degree 9


def snf(a):
    """U a V = diagonal; returns the diagonal and V."""
    a = [[int(x) for x in r] for r in a]
    r, c = len(a), len(a[0])
    v = [[int(i == j) for j in range(c)] for i in range(c)]
    k, diag = 0, []
    while k < min(r, c):
        p = [(abs(a[i][j]), i, j) for i in range(k, r) for j in range(k, c) if a[i][j]]
        if not p:
            break
        _, i, j = min(p)
        a[k], a[i] = a[i], a[k]
        for m in (a, v):
            for row in m:
                row[k], row[j] = row[j], row[k]
        done = True
        for i in range(k + 1, r):
            q = a[i][k] // a[k][k]
            if q:
                a[i] = [x - q * y for x, y in zip(a[i], a[k], strict=True)]
            done &= a[i][k] == 0
        for j in range(k + 1, c):
            q = a[k][j] // a[k][k]
            if q:
                for m in (a, v):
                    for row in m:
                        row[j] -= q * row[k]
            done &= a[k][j] == 0
        if done:
            bad = [i for i in range(k + 1, r) for j in range(k + 1, c) if a[i][j] % a[k][k]]
            if bad:
                a[k] = [x + y for x, y in zip(a[k], a[bad[0]], strict=True)]
            else:
                diag.append(abs(a[k][k]))
                k += 1
    return diag, v


def classes(names=SET, short=False):
    m = Model()
    on = [m.at[x] for x in names]
    print("rank of the vev charges", np.linalg.matrix_rank(m.q[on].astype(float)), "largest |Y|", np.abs(m.q[on] @ m.gl @ m.y).max())
    print("roots orthogonal to all vevs", sum(all(int(x @ m.gl @ m.q[i]) == 0 for i in on) for x in m.roots))
    lab = np.hstack([m.q, m.g]).astype(object)
    mods = np.zeros((2, 24), dtype=object)
    mods[0, 22], mods[1, 23] = 6, 3
    b = hnf(np.vstack([lab, mods]))

    def coord(v):
        v, out = [int(a) for a in v], []
        for x in b:
            c = next(i for i, a in enumerate(x) if a)
            q, re = divmod(v[c], x[c])
            assert re == 0
            out.append(q)
            v = [a - q * y for a, y in zip(v, x, strict=True)]
        assert not any(v)
        return out

    c = np.array([coord(v) for v in lab], dtype=object)
    diag, v = snf(np.vstack([c[on], np.array([coord(v) for v in mods], dtype=object)]))
    z = c @ np.array(v, dtype=object)
    tors = [i for i, d in enumerate(diag) if d > 1]
    free = list(range(len(diag), len(b)))
    print("characters left: torsion", [diag[i] for i in tors], "continuous", len(free), "(colour, weak, hypercharge: 4)")
    assert len(tors) == 1
    ph = np.array([int(z[f][tors[0]]) % diag[tors[0]] for f in range(m.n)])
    cl = [i for i in m.neutral if ph[i] == 0]
    print("invariant neutral fields", len(cl), "of", len(m.neutral), "phases", Counter(ph[m.neutral].tolist()))
    if short:
        return
    np.save(T + "class58.npy", np.array(cl))
    # one representative, constant on colour and weak multiplets
    f = np.array([[int(z[i][j]) % 3 for j in [tors[0], *free]] for i in range(m.n)])
    vis = [r for r in m.roots if int(r @ m.gl @ m.y) == 0 and all(int(r @ m.gl @ x) == 0 for x in (*m.simple["h3"], *m.simple["s2"]))]
    adj = [(i, j) for i in range(m.n) for j in range(m.n) if i != j and m.mult[i] == m.mult[j] and any((m.q[i] - m.q[j] == r).all() for r in vis)]
    best = []
    for k in itertools.product(range(3), repeat=len(free)):
        p = (f @ np.array((1, *k))) % 3
        if all(p[i] == p[j] for i, j in adj):
            t = {}
            for i in m.name:
                t.setdefault((int(m.col[i]), int(m.t3[i]), int(m.y6[i])), Counter())[int(p[i])] += 1
            print(k, {x: dict(y) for x, y in sorted(t.items())})
            best.append(p)
    np.save(T + "z3.npy", np.array(best))
    off = [i for i in m.neutral if i not in on]
    for n in range(3, 10):
        a = m.terms(on, n)
        x = m.terms(on, n, [(i,) for i in off])
        print(n, "fully on", len(a.get((), [])), [[m.name[i] for i in t] for t in a.get((), [])], "one other field", {m.name[k[0]]: len(v) for k, v in x.items()}, flush=True)


def terms():
    m = Model()
    cl = np.load(T + "class58.npy")
    for n in range(3, 11):
        t = m.terms(cl, n).get((), np.zeros((0, n), int))
        np.save(T + f"w{n}.npy", t)
        print(n, len(t), flush=True)


def setup(seed, top):
    m = Model()
    p = Potential(m, np.load(T + "class58.npy"), top, seed)
    n = [m.name[i] for i in p.cl]
    return p, np.array([x in SET for x in n]), np.array([x not in OFF9 for x in n]), n


def store(key, val):
    d = json.loads(DATA.read_text()) if DATA.exists() else {}
    d[key] = val
    DATA.write_text(json.dumps(d, indent=1, sort_keys=True) + "\n")


def keep(p, on, y, n, seed, top):
    v, pot, rel, _ = p.fine(on, y)
    w = np.array([complex(x) for x in v])
    print("seed", seed, "degree", top, "fields", on.sum(), "V", mp.nstr(pot, 3), "largest relative residual", mp.nstr(rel, 3), "|v|", np.abs(w).max().round(4), np.abs(w).min(), flush=True)
    names = [x for x, q in zip(n, on, strict=True) if q]
    store(f"point seed {seed} degree {top}", {"V": mp.nstr(pot, 3), "relative residual": mp.nstr(rel, 3), "v": {a: [z.real, z.imag] for a, z in zip(names, w, strict=True)}})


def eight(seed, sec):
    p, on, _, n = setup(seed, 8)
    rng, k, hits, tries, t0 = np.random.default_rng(100 + seed), int(on.sum()), [], 0, time.time()
    while time.time() - t0 < sec and len(hits) < 6:
        tries += 1
        y, c = p.solve(on, np.concatenate([rng.uniform(-3, 0, k), rng.uniform(0, 2 * np.pi, k)]), d_terms=False, steps=150)
        if c > 1e-18:
            continue
        y[:k] = p.moment(on, y[:k])
        y, c = p.solve(on, y, steps=400)
        if c < 1e-20:
            hits.append(y)
    print("tries", tries, "solutions", len(hits))
    out = sorted(((float(np.exp(z[:k]).max()), z) for z in (p.shrink(on, y) for y in hits)), key=lambda t: t[0])
    with open(T + f"small{seed}_8.pkl", "wb") as h:
        pickle.dump(out, h)
    keep(p, on, out[0][1], n, seed, 8)


def first(p, p8, c0, on, off, v):
    """Order t: dW9/dv_on + sum_j x_j d2W8/dv_on dv_j = 0 by least squares; x and the relative residual."""
    p.c = c0 * (p.deg == 9)
    g9 = p.f(v + 0, on)[0][on]
    p.c = c0
    h = np.zeros((int(on.sum()), int(off.sum())), complex)
    z = np.flatnonzero((p8.E[:, off].sum(1) == 1) & (p8.E[:, ~on & ~off].sum(1) == 0))
    jo = np.argmax(p8.E[z][:, off] > 0, 1)
    val = p8.c[z] * np.exp(p8.E[z][:, on] @ np.log(v[on]))
    for a in range(len(h)):
        np.add.at(h[a], jo, val * p8.E[z][:, on][:, a] / v[on][a])
    x = np.linalg.lstsq(h, -g9, rcond=1e-10)[0]
    return x, np.linalg.norm(h @ x + g9) / np.linalg.norm(g9)


def nine(seed, sec, cap=1.0):
    p, on, al, n = setup(seed, 9)
    p8, *_ = setup(seed, 8)
    c0, d9, k, off = p.c.copy(), p.deg == 9, int(on.sum()), al & ~on
    with open(T + f"small{seed}_8.pkl", "rb") as h:
        start = [z for _, z in pickle.load(h)]
    rng, t0, tries, best = np.random.default_rng(31 + seed), time.time(), 0, []
    oa, fa = on[al], off[al]
    while time.time() - t0 < sec and len(best) < 2:
        y0 = start[tries % len(start)].copy()
        tries += 1
        if tries > len(start):  # another point of the same family
            _, j = p8.eqs(y0, on)
            _, s, vt = np.linalg.svd(j)
            x = vt[int((s > 1e-7 * s[0]).sum()) :]
            y0, c = p8.solve(on, y0 + rng.normal(size=len(x)) @ x * rng.uniform(0.3, 3), steps=200)
            if c > 1e-18:
                continue
        v = np.zeros(len(p.cl), complex)
        v[on] = np.exp(y0[:k] + 1j * y0[k:])
        x, _ = first(p, p8, c0, on, off, v)
        t = 1e-5
        u = v.copy()
        u[off] = np.where(np.abs(x) > 1e-9, x, 1e-9) * t
        y = np.concatenate([np.log(np.abs(u[al])), np.angle(u[al])])
        p.c = np.where(d9, t, 1) * c0
        y, c = p.solve(al, y, steps=250, cap=cap, soft=0.1)
        if c > 1e-18:
            continue
        h = 3.0
        while t < 1 and h > 1.01:
            t2 = min(1, t * h)
            p.c = np.where(d9, t2, 1) * c0
            z = y.copy()
            z[: len(oa)][fa] += np.log(t2 / t)
            z, c = p.solve(al, z, steps=60)
            if c < 1e-18:
                t, y, h = t2, z, min(h * 1.5, 10)
            else:
                h = h**0.5
        m0, m1 = np.exp(y[: len(oa)].max()), np.exp(y[: len(oa)].min())
        print("try", tries, "followed to weight", t, "largest", m0, "smallest", m1, f"{time.time() - t0:.0f}s", flush=True)
        if t == 1 and m1 > 1e-9:
            best.append(y)
    p.c = c0
    print("seed", seed, "tries", tries, "solutions at full weight", len(best), flush=True)
    if not best:
        return
    na = len(oa)
    out = sorted(((float(np.exp(z[:na]).max()), z) for z in (p.shrink(al, y, steps=150) for y in best)), key=lambda t: t[0])
    s = p.rank_info(al, out[0][1])
    r = int((s > 1e-9 * s[0]).sum())
    print("rank", r, "gap", s[r - 1] / s[0], s[r] / s[0] if r < len(s) else 0, "free real directions beyond gauge", 2 * na - p.rank - r)
    keep(p, al, out[0][1], n, seed, 9)


def ten(seed, sec, every=0, cap=1.5):
    """The terms of degree 10 switched on slowly from the point of degree 9: on its 46 fields, or on all 58 (every = 1)."""
    p, _, on, n = setup(seed, 10)
    p9, *_ = setup(seed, 9)
    al = np.ones(len(p.cl), bool) if every else on
    c0, d10, k = p.c.copy(), p.deg == 10, int(on.sum())
    assert np.abs(p9.c - p.c[~d10]).max() == 0
    d = json.loads(DATA.read_text())[f"point seed {seed} degree 9"]["v"]
    w = np.array([complex(*d[x]) for x, q in zip(n, on, strict=True) if q])
    base = np.concatenate([np.log(np.abs(w)), np.angle(w)])
    rng, t0, tries, best = np.random.default_rng(77 + seed), time.time(), 0, []
    fa = (~on)[al]
    na = int(al.sum())
    far, costs = Counter(), []
    while time.time() - t0 < sec and len(best) < 2:
        y0 = base.copy()
        tries += 1
        if tries > 1:
            _, j = p9.eqs(y0, on)
            _, s, vt = np.linalg.svd(j)
            x = vt[int((s > 1e-7 * s[0]).sum()) :]
            y0, c = p9.solve(on, y0 + rng.normal(size=len(x)) @ x * rng.uniform(0.3, 3), steps=200)
            if c > 1e-18:
                far["family"] += 1
                continue
        t = 1e-5
        u = np.full(len(p.cl), 1e-6 * t, complex) * np.exp(2j * np.pi * rng.random(len(p.cl)))
        u[on] = np.exp(y0[:k] + 1j * y0[k:])
        y = np.concatenate([np.log(np.abs(u[al])), np.angle(u[al])])
        p.c = np.where(d10, t, 1) * c0
        y, c = p.solve(al, y, steps=250, cap=cap, soft=0.1)
        costs.append(c)
        if c > 1e-18:
            far["start"] += 1
            continue
        h = 3.0
        while t < 1 and h > 1.01:
            t2 = min(1, t * h)
            p.c = np.where(d10, t2, 1) * c0
            z = y.copy()
            z[:na][fa] += np.log(t2 / t)
            z, c = p.solve(al, z, steps=60)
            if c < 1e-18:
                t, y, h = t2, z, min(h * 1.5, 10)
            else:
                h = h**0.5
        a = np.exp(y[:na])
        print("try", tries, "followed to weight", t, "largest", a.max(), "smallest", np.sort(a)[:14], f"{time.time() - t0:.0f}s", flush=True)
        if t == 1:
            best.append(y)
    p.c = c0
    print("seed", seed, "fields", na, "tries", tries, dict(far), "solutions at full weight", len(best), "lowest costs at small weight", np.sort(costs)[:4], flush=True)
    with open(T + f"ten{seed}_{na}.pkl", "wb") as f:
        pickle.dump(best, f)
    if best:
        y = min(best, key=lambda z: z[:na].max())
        small = np.zeros(len(p.cl), bool)
        small[al] = np.exp(y[:na]) < 1e-9
        print("fields that go to zero", [x for x, q in zip(n, small, strict=True) if q])
        y = np.concatenate([y[:na][~small[al]], y[na:][~small[al]]])
        al = al & ~small
        na = int(al.sum())
        y, c = p.solve(al, y, steps=200)
        assert c < 1e-18, c
        y = p.shrink(al, y, steps=100)
        s = p.rank_info(al, y)
        r = int((s > 1e-9 * s[0]).sum())
        print("rank", r, "gap", s[r - 1] / s[0], "free real directions beyond gauge", 2 * na - p.rank - r)
        keep(p, al, y, n, seed, 10 if not every else 1058)


def top(seed, weight=30):
    """From the point of degree 10 with 69.0 on: raise 4.0 31.0 69.0 / 41.0, which decides how much of field 21 (cubic top) is in the light H_u."""
    p, _, _, n = setup(seed, 10)
    d = json.loads(DATA.read_text())[f"point seed {seed} degree 1058"]["v"]
    on = np.array([x in d for x in n])
    names = [x for x in n if x in d]
    w = np.array([complex(*d[x]) for x in names])
    lin = np.zeros(len(w))
    for x, c in (("4.0", -1), ("31.0", -1), ("69.0", -1), ("41.0", 1)):
        lin[names.index(x)] = c * weight / 100
    y = p.shrink(on, np.concatenate([np.log(np.abs(w)), np.angle(w)]), steps=300, linear=lin)
    a = dict(zip(names, np.exp(y[: len(w)]), strict=True))
    big = np.exp(y[: len(w)]) > 1e-9
    if not big.all():
        print("fields that go to zero", [x for x, q in zip(names, big, strict=True) if not q])
        y = np.concatenate([y[: len(w)][big], y[len(w) :][big]])
        on = np.array([x in d and a[x] > 1e-9 for x in n])
        y, c = p.solve(on, y, steps=200)
        assert c < 1e-18, c
        y = p.shrink(on, y, steps=150)
        s = p.rank_info(on, y)
        r = int((s > 1e-9 * s[0]).sum())
        print("rank", r, "gap", s[r - 1] / s[0], "free real directions beyond gauge", 2 * int(on.sum()) - p.rank - r)
    print("largest", max(a.values()), {x: round(float(a[x]), 4) for x in ("4.0", "31.0", "69.0", "41.0")}, "ratio", a["4.0"] * a["31.0"] * a["69.0"] / a["41.0"])
    keep(p, on, y, n, seed, 1000 + weight)


def physics(seed, deg, yk, nk=None):  # deg 1058: the point of degree 10 started from all 58 fields; 1000 + weight: walked by top()
    import e62f_check_physics as ph

    np.set_printoptions(precision=3, linewidth=170)
    p, _, _, n = setup(seed, min(deg, 10))
    d = json.loads(DATA.read_text())[f"point seed {seed} degree {deg}"]["v"]
    v = np.array([complex(*d[x]) if x in d else 0 for x in n])
    r = ph.physics(p, v, yk, neutrinos=nk)
    for a, b in r.items():
        if a != "light vectors":
            print(a, b)
    pr = [("Q", s) for s in r["Q", "Qb"] if s > 1e-12] + [("d", s) for s in r["db", "d"]] + [("e", s) for s in r["eb", "e"]]
    pr += [("L", s) for s in r["H", "Hd"][:-1]] + [("L", s) for s in r["Hb", "L"][:-1]]  # the last one is the pair eaten by the broken weak roots
    out = {"pairs": [[a, float(f"{s:.3g}")] for a, s in pr], "Hu": r["Hu parts"], "y_t/g cubic": r.get("y_t/g cubic"), "light": r["light"]}
    for x in ("up", "down", "lepton"):
        out[x] = [float(f"{s:.3g}") for s in r[x]]
        out[x + " rank by vevs"] = r[x + " rank by vevs"]
    out["goldstone check"] = [float(f"{s:.2g}") for s in r["goldstone"]]
    if nk is not None:
        out["neutrino"] = [float(f"{s:.3g}") for s in r["neutrino Yukawa by vevs"][-1]]
    for l, b in ph.forces(pr).items():
        out[f"miss {l} loop"] = None if b is None else [round(b[0], 2), float(f"{b[1]:.2g}")]
        print("loops", l, "no perturbative solution" if b is None else (round(b[0], 3), f"m_susy {b[1]:.1e}", b[2].round(2), round(b[3], 2)))
    store(f"physics seed {seed} degree {deg} vevs {yk}", out)


if __name__ == "__main__":
    a = sys.argv[2:]
    if sys.argv[1] in ("class", "terms"):
        {"class": classes, "terms": terms}[sys.argv[1]]()
    elif sys.argv[1] == "left":  # characters left at a stored point
        classes(list(json.loads(DATA.read_text())[f"point seed {a[0]} degree {a[1]}"]["v"]), True)
    else:
        {"eight": eight, "nine": nine, "ten": ten, "top": top, "physics": physics}[sys.argv[1]](*[int(x) for x in a])

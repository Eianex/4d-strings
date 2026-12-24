"""All the invariant lattices of the Z6-I class with two exchanged E6 blocks (task z6i-class).

An extra shift delta (any order) replaces the invariant lattice I by another even lattice I' of
rank 14 and det 768, or 192 if delta is in I* (then the rank of the gauge group is larger than 14).
A second step of that kind gives det 48, not studied here.
So the whole class is (I', h), and the lattices I' are finitely many.

`closure`   isometry types of the 2-neighbours, and of the neighbours of these, until no new type
            appears. A type is recognised by det, the number of vectors of norm 4 and the root
            system (long roots: norm 2; short roots, level 2: F / 2 in I'* with F^2 = 4). Two
            lattices with the same invariants are taken as the same.
`realise`   extra shifts of order 1, 2, 3, 6 on N(E6^4), case A or B, that give each type.
`source`    for one type, all h modulo the Weyl group of I' (reflections in long and short roots).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE closure OUT
     ... python FILE scan OUT LOG [type ...] [/STEP]
"""

import json
import sys
import time
from collections import Counter

import e6_z6i_index as zi
import e6_z6i_scan as sc
import numpy as np

from strings4d.front_a3 import _lll
from strings4d.leech import _int_row_reduce

EPS = 1e-6


def reduced(g):
    u = np.array(_lll(np.array(g, float)).tolist(), float)
    return np.round(u @ g @ u.T)


def invariants(g, simple=False):
    """(det, vectors of norm 4, root system) and the reflections (matrices on the basis;
    all, or the simple ones)."""
    v = np.round(zi.short(g, np.zeros(14), 4.0))
    n = np.einsum("ni,ij,nj->n", v, g, v)
    four = v[np.abs(n - 4) < EPS]
    half = four[(np.abs((four @ g / 2) - np.round(four @ g / 2)) < EPS).all(1)] / 2
    roots = np.vstack([v[np.abs(n - 2) < EPS], half])
    e = np.linalg.cholesky(g)
    name = " ".join(f"{sc.label(*y[:2])}_{y[2]}" for y in sc.components(roots @ e))
    refl, w = [], np.random.default_rng(4).normal(size=14)
    pos = roots[roots @ w > 0]
    # the simple roots first: x is simple if its reflection makes one positive root negative
    turned = [((pos - 2 * np.outer(pos @ g @ x, x) / (x @ g @ x)) @ w < 0).sum() for x in pos]
    for x in pos[np.argsort(turned, kind="stable")]:
        m = np.eye(14) - 2 / (x @ g @ x) * np.outer(g @ x, x)
        assert np.abs(m - np.round(m)).max() < EPS, "reflection not integral"
        refl.append(np.round(m).astype(int))
    return (round(np.linalg.det(g)), len(four), name), refl[:turned.count(1)] if simple else refl


def neighbour(g, c):
    """Gram matrix of {v in I: v.delta integer} + Z delta, delta = c / 2."""
    v = np.round(g @ c).astype(int) % 2
    k = int(np.flatnonzero(v)[0])
    b = np.eye(14, dtype=int)
    b[v == 1] -= b[k]
    b[k] = 2 * np.eye(14, dtype=int)[k]
    h, _, r = _int_row_reduce(np.vstack([2 * b, c]).astype(object).tolist())
    b = np.array([[int(x) for x in y] for y in h[:r]], float) / 2
    return reduced(b @ g @ b.T)


def overlattices(g):
    """Gram matrices of I' + Z delta, delta = c / 2 in I'* with delta^2 even (det / 4)."""
    e = (np.arange(2**14)[:, None] >> np.arange(14)) & 1
    e = e[1:][~((e[1:] @ g.astype(int)) % 2).any(1)]
    for c in e:
        if (c @ g @ c) % 8 == 0:
            h, _, r = _int_row_reduce(np.vstack([2 * np.eye(14, dtype=int), c]).astype(
                object).tolist())
            b = np.array([[int(x) for x in y] for y in h[:r]], float) / 2
            yield reduced(b @ g @ b.T)


def closure(start=None):
    """({invariants: number}, 2-neighbours, Gram matrices)."""
    found, todo, grams = {}, [], []
    for g in start or [reduced(np.round(sc.space("A").g))]:
        key, refl = invariants(g)
        if key not in found:
            found[key] = len(found)
            todo.append((key, g, refl))
    print(len(found), "types to start", flush=True)
    e = (np.arange(2**14)[:, None] >> np.arange(14)) & 1
    w = 1 << np.arange(14)
    edges = {}
    while todo:
        key, g, refl = todo.pop(0)
        grams.append((found[key], g))
        gi = g.astype(int)
        lab = sc.orbits(e.astype(np.int32), lambda x: x @ w, refl, 2)
        cnt = Counter()
        for r, size in zip(*np.unique(lab, return_counts=True), strict=True):
            c = e[r].astype(int)
            if (c @ gi @ c) % 4 or not ((gi @ c) % 2).any():       # delta in I'*: det changes
                continue
            if (c @ gi @ c) % 8:
                i = int(np.flatnonzero((gi @ c) % 2)[0])
                c = c + 2 * np.eye(14, dtype=int)[i]
            assert (c @ gi @ c) % 8 == 0
            new = neighbour(g, c)
            k, f = invariants(new)
            cnt[k] += int(size)
            if k not in found:
                found[k] = len(found)
                todo.append((k, new, f))
                print("new type", found[k], k, flush=True)
        edges[found[key]] = {found[k]: v for k, v in cnt.items()}
    return found, edges, [g for _, g in sorted(grams, key=lambda t: t[0])]


def lattice_type(lat):
    return invariants(np.round(lat.g))


def realise(found, tries=20000):
    """{type: [case, p, c]} from shifts of order 2 and random ones of order 6."""
    out = {}
    for case in "AB":
        sp = sc.space(case)
        rng, g = np.random.default_rng(7), np.round(sp.g).astype(int)
        todo = [(p, c) for p in (2, 3) for c, _, _ in sc.delta_classes(sp, p)]
        for _ in range(tries):
            c = rng.integers(0, 6, 14)
            if (c @ g @ c) % 72 == 0:
                todo.append((6, c))
        for p, c in todo:
            lat = sc.Lattice(sp, c, p)
            if round(lat.det) not in (768, 192):
                continue
            k = lattice_type(lat)[0]
            assert k in found, ("type outside the closure", k)
            out.setdefault((found[k], case), [case, p, [int(x) for x in c]])
    return out


def h_classes(sp, lat):
    """[(h, size of the h3 orbit)] modulo the reflections of I'."""
    refl, few = (invariants(np.round(lat.g), t)[1] for t in (False, True))
    g = np.round(lat.g).astype(int)
    inv = np.linalg.inv(lat.g)
    rad = next(np.round(3 * x).astype(int) % 3 for x in inv * 256
               if np.abs(3 * x - np.round(3 * x)).max() < 1e-4 and (np.round(3 * x) % 3).any())
    span = {tuple(t * rad % 3) for t in range(3)}
    h2 = [np.round(2 * x @ sc.G24 @ lat.b.T @ inv).astype(int) for x in lat.two_parts()]
    dual = np.round(6 * inv).astype(int) % 2                       # 2-part of I'* mod I'
    words = {tuple(np.zeros(14, int))}
    for r in dual:
        words |= {tuple((np.array(x) + r) % 2) for x in words}
    where = {tuple((x + np.array(y)) % 2): i for i, x in enumerate(h2) for y in words}
    out = []
    for c, size in sc.three_parts(sp, few, lat.b, g, own=True):
        fix = [m for m in refl if tuple((c @ m - c) % 3) in span]
        lab = list(range(len(h2)))
        for m in fix:
            for i, x in enumerate(h2):
                j = where[tuple(x @ m % 2)]
                a, b = lab[i], lab[j]
                if a != b:
                    lab = [min(a, b) if t in (a, b) else t for t in lab]
        out += [(c @ lat.b / 3 + h2[i] @ lat.b / 2, size) for i in sorted(set(lab))]
    return out


def source(which, types, names):
    for t in which:
        case, p, c = types[t]
        sp = sc.space(case)
        lat = sc.Lattice(sp, np.array(c), p)
        t0 = time.time()
        hs = h_classes(sp, lat)
        head = {"type": t, "roots": names[t], "case": case, "p": p, "18 delta": np.round(
            18 * lat.delta).astype(int).tolist(), "delta class": t, "classes": len(hs),
            "s": round(time.time() - t0)}
        yield head, lat, [h for h, _ in hs]


def main():
    mode, path = sys.argv[1:3]
    if mode == "closure":
        found, edges, grams = closure()
        second, more, _ = closure([x for g in grams for x in overlattices(g)])
        n = len(found)
        found.update({k: i + n for k, i in second.items()})
        edges.update({i + n: {j + n: v for j, v in x.items()} for i, x in more.items()})
        real = realise(found)
        with open(path, "w") as f:
            json.dump({"types": [{"type": i, "det": k[0], "norm 4": k[1], "roots": k[2],
                                  "2-neighbours": edges[i], **{f"case {a}": real.get((i, a)) for a
                                                               in "AB"}}
                                 for k, i in found.items()]}, f, indent=1)
        return
    d = json.load(open(path))["types"]
    arg = sys.argv[4:]
    case = "B" if "B" in arg else "A"
    step = next((int(x[1:]) for x in arg if x[0] == "/"), 1)
    which = [int(x) for x in arg if x.isdigit()] or range(len(d))
    types = {t: d[t][f"case {case}"] or d[t]["case A"] or d[t]["case B"] for t in which}
    for t in which:
        c, p, _ = types[t]
        sc.scan(c, p, sys.argv[3], None, step, source([t], types, [x["roots"] for x in d]))


if __name__ == "__main__":
    main()

# ruff: noqa: E501
r"""Task a2cubed-37, part 2: every term of W, mass and Yukawa entry of one symmetry class, made of the invariant neutral components, stored as arrays.

Terms related by the hidden SU(2) (the one without hypercharge) come as invariants: the products of components of one multiset of multiplets are combined with the
kernel of the raising operator, so W is exactly invariant. A random draw gives one coefficient to each invariant.
Run: python FILE FIELDS.json CLASSES.json CLASS OUT.npz [degree of W = 6] [vevs in masses = 6] [vevs in H L = 7]
"""

import json
import sys
import time
from collections import Counter, defaultdict

import numpy as np
from a2cubed_37_model import OPS, Model, Terms, memory


def invariants(m, terms, hid):
    """[[(coefficient, term), ...], ...]: a basis of the invariants of the hidden SU(2) number `hid` inside the span of `terms` (tuples of components)."""
    grp = defaultdict(list)
    for t in terms:
        grp[tuple(sorted(m.comp[k][0] for k in t))].append(t)
    out, lost = [], 0
    for g, ts in grp.items():
        if not any(m.f[i]["spins"][hid] for i in g):
            out += [[(1.0, t)] for t in ts]
            continue
        rows, e = {}, []
        for c, t in enumerate(ts):
            for k, n in Counter(t).items():
                i, j = m.comp[k]
                js = m.f[i]["comps"][j]["down"]
                if js[hid]:
                    assert m.f[i]["spins"][hid] == 1
                    up = m.at[i, next(b for b, x in enumerate(m.f[i]["comps"]) if x["down"] == [z - (a == hid) for a, z in enumerate(js)])]
                    s = list(t)
                    s[s.index(k)] = up
                    e.append((rows.setdefault(tuple(sorted(s)), len(rows)), c, n))
        a = np.zeros((max(1, len(rows)), len(ts)))
        for r, c, n in e:
            a[r, c] += n
        _, s, vt = np.linalg.svd(a)
        null = vt[int((s > 1e-9).sum()):]
        lost += len(null) == 0
        for v in null:
            out.append([(float(x), t) for x, t in zip(v, ts, strict=True) if abs(x) > 1e-9])
    return out, lost


def main(path, classes, number, out, kw=6, km=6, kh=7):
    t0, kw, km, kh = time.time(), int(kw), int(km), int(kh)
    m = Model(path)
    chi = json.loads(open(classes, encoding="utf8").read())["classes"][int(number)]["chi"]
    inv = [k for k in m.by["1"] if chi[k] == 0 and m.q[k].any()]
    zero = [k for k in m.by["1"] if chi[k] == 0 and not m.q[k].any()]
    hid = next(s for s in range(len(m.hid)) if m.d["6Y of hidden roots"][s] == 0)
    r = [i for i, f in enumerate(m.f) if f["spins"][hid]]
    print("invariant neutral components", len(inv), "without any charge", len(zero), "| hidden doublets", len(r), "with both components invariant", sum(all(chi[m.at[i, j]] == 0 for j in range(2)) for i in r), "charge of the root", {(chi[m.at[i, 1]] - chi[m.at[i, 0]]) % 3 for i in r})
    f = Terms(m, inv, (max(kw, km, kh) + 1) // 2)
    pos = {k: n for n, k in enumerate(inv)}
    data = {"inv": inv, "chi": chi}
    pad = len(inv)

    def store(name, items, width, where=None):
        c, t, w, g = [], [], [], []
        for n, z in enumerate(items):
            for x, s in z:
                c.append(x)
                t.append([pos[k] for k in s] + [pad] * (width - len(s)))
                g.append(n)
                if where is not None:
                    w.append(where[n])
        data[name + " c"], data[name + " t"], data[name + " g"] = np.array(c), np.array(t, np.int16).reshape(-1, width), np.array(g, np.int32)
        if where is not None:
            data[name + " w"] = np.array(w, np.int32)

    for n in range(3, kw + 1):
        ts = f.find([], n)
        iv, lost = invariants(m, ts, hid)
        store(f"W{n}", iv, n)
        print(f"  W degree {n}: {len(ts)} terms, {len(iv)} invariants, {lost} groups without one [{memory()} MB, {time.time() - t0:.0f} s]", flush=True)
    for o in ("Qb Q", "ub u", "db d", "eb e", "H L", "Q u H", "Q d L", "L L e"):
        (names, wt), top = zip(*OPS[o], strict=True), kh if o == "H L" else km
        rows = [m.by[n] for n in names]
        shape = [len(x) for x in rows]
        items, where = [], []
        for t in np.ndindex(*shape):
            ids = [rows[a][i] for a, i in enumerate(t)]
            if sum(chi[k] for k in ids) % 3 or (o == "L L e" and t[0] >= t[1]):
                continue
            for k in range(max(0, 3 - len(ids)), top + 1):
                iv, _ = invariants(m, f.find(ids, k, list(wt)), hid)
                items += iv
                where += [int(np.ravel_multi_index(t, shape))] * len(iv)
        store(o, items, top, where)
        data[o + " shape"] = shape
        print(f"  {o}: {len(items)} invariants [{memory()} MB, {time.time() - t0:.0f} s]", flush=True)
    np.savez_compressed(out, **data)


if __name__ == "__main__":
    main(*sys.argv[1:])

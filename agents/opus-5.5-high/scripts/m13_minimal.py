# ruff: noqa: E501
r"""Which pairs must stay out of W for a neutral mu and three massive families, by classes alone, with the exact Z3 of a model (task m13, question Q4).

t of order 3 and mu of class 0 ask n_Q + n_d + n_8 - n_L - n_e - n_W = 1 (mod 3) of the pairs with mass from K (E1, relations.md).  Here every R character of order 3 of the invariant neutral fields is asked,
without D and without F: pairs left out of W, are all of them of class 0 (mass from K), is mu of class 0, what are the term ranks of the three matrices.  Then the same with D = 0 and with the cubic F.
A term is allowed if its charges lie in the kernel of the character; the set of fields left on can generate less than the kernel, so this is an upper bound (it can only allow more).
Run: python FILE LABELS.pkl CLASS OUT.json WORST
"""

import json
import sys
import time
from collections import Counter

import numpy as np
from generic_count_lib import Model, hnf
from generic_count_sets import Count, null
from m13_classes import certificate, term_rank
from m13_nogo import cubics
from m13_screen import FI, support


class Rows:
    """Every sum of fields as a linear form on the characters: value 0 = in the kernel, None = outside of the lattice of the invariant fields."""

    def __init__(self, ct, inv):
        m = self.m = ct.m
        self.base = hnf([*m.x[ct.neu[inv]].tolist(), m.t.tolist(), *m.mods])
        ker = null(np.array([self.coord(v) for v in m.mods]) % 3, 3)
        tv = np.array(self.coord(m.t)) @ ker.T % 3
        r = next(i for i in range(len(ker)) if tv[i])
        ker = np.array([ker[i] if i == r else (ker[i] - tv[i] * tv[r] * ker[r]) % 3 for i in range(len(ker))])
        ker[r] = ker[r] * tv[r] % 3
        self.ker, self.r, self.memo = ker, r, {}

    def coord(self, v):
        v, out = [int(z) for z in v], []
        for col, r in self.base:
            f, z = divmod(v[col], r[col])
            if z:
                return None
            out.append(f)
            v = [s - f * y for s, y in zip(v, r, strict=True)]
        return None if any(v) else out

    def __call__(self, fields, t=0):
        key = tuple(sorted(fields)), t
        if key not in self.memo:
            c = self.coord(sum(self.m.x[j] for j in fields) - t * self.m.t)
            self.memo[key] = None if c is None else np.array(c) @ self.ker.T % 3
        return self.memo[key]


def out_of_w(rw, a, b, es):
    """Pairs of one kind left out of W for every character (rows of ES): fields a and b meet inside a coset when their charges add up to t."""
    same, out, todo = a == b, np.zeros(len(es), int), list(a)
    if same:
        return sum(((es @ r % 3 != 0) if (r := rw([j, j], 1)) is not None else np.ones(len(es), bool)).astype(int) for j in a) if a else out
    while todo:
        x0 = todo[0]
        ys = [y for y in b if rw([x0, y], 1) is not None]
        if not ys:
            out += 1
            todo.pop(0)
            continue
        xs = [x for x in todo if rw([x, ys[0]], 1) is not None]
        todo = [x for x in todo if x not in xs]
        vx = np.array([es @ rw([x, ys[0]], 1) % 3 for x in xs])
        vy = np.array([-(es @ (rw([x0, y], 1) - rw([x0, ys[0]], 1))) % 3 for y in ys])
        out += len(xs) - sum(np.minimum((vx == v).sum(0), (vy == v).sum(0)) for v in range(3))
    return out


def main(labels, which, out, worst):
    t0 = time.time()
    base = Count(Model(labels, 0))
    ct = Count(Model(labels, base.m.d["classes"][int(which)]["first"]))
    m = ct.m
    inv = np.array([i for i, j in enumerate(ct.neu) if m.c.phase[j] == 0])
    rw = Rows(ct, inv)
    k = len(rw.ker)
    u = float(m.c.d["U"])
    q, d = m.c.q[ct.neu].astype(float) / u, -np.array(m.c.d["trace"], float) / u * FI
    w = cubics(ct, list(inv))
    fv = np.array([rw([int(ct.neu[i])]) for i in inv])
    ph, want = m.c.phase, m.c.char["phases"]
    st = {t: [j for j, z in enumerate(m.type) if z == t] for t in ("Q", "Qb", "u", "d", "db", "e", "eb", "L", "H", "T0,0,2,0", "T1,1,0,0")}
    blocks = [("Q", "Qb", "Q"), ("d", "db", "d"), ("e", "eb", "e"), ("L", "H", "L"), ("W", "T0,0,2,0", "T0,0,2,0"), ("8", "T1,1,0,0", "T1,1,0,0")]
    assert not ct.gold and len(st["u"]) == 3, "written for a content without broken vectors with Standard Model charge and without extra u"
    val = lambda f, t, e: (r := rw(f, t)) is not None and not int(r @ e) % 3  # noqa: E731
    free = [i for i in range(k) if i != rw.r]
    least = int(np.linalg.matrix_rank(m.gauge[[j for j, t in enumerate(m.type) if t != "1"]].astype(float), tol=1e-6)) - 1
    keep, sets, stat, tab, total = [], [], Counter(), {}, 3 ** (k - 1)
    for lo in range(0, total, 1 << 16):
        es = np.zeros((min(total, lo + (1 << 16)) - lo, k), np.int64)
        es[:, free], es[:, rw.r] = np.array(np.unravel_index(np.arange(lo, lo + len(es)), (3,) * (k - 1))).T, 1
        es = es[(es @ fv.T % 3 == 0).sum(1) >= least]              # fields left on
        stat["with enough fields on"] += len(es)
        n = sum(np.maximum(z - 1, 0) if name == "L" else z for name, a, b in blocks for z in [out_of_w(rw, st[a], st[b], es)])
        keep.append(es[n <= int(worst)])
    es = np.concatenate(keep)
    zero = es @ fv.T % 3 == 0
    print("symmetry", m.c.char["symmetry"], "invariant", len(inv), "cubics", len(w), "characters", total, "dimension", k, "left", len(es), f"{time.time() - t0:.0f} s", flush=True)
    for e, on in zip(es, zero, strict=True):
        left, n, light = {}, 0, {}
        for name, a, b in blocks:
            if a == b:
                lost = [j for j in st[a] if not val([j, j], 1, e)]
                rem, ys = lost, []
            else:
                ys, rem = list(st[b]), []
                for i in st[a]:
                    g = next((y for y in ys if val([i, y], 1, e)), None)
                    if g is None:
                        rem.append(i)
                    else:
                        ys.remove(g)
            left[name], light[name] = rem, ys
            n += len(rem) if name != "L" else max(len(rem) - 1, 0)
        if n > int(worst):
            continue
        stat["few pairs out of W"] += 1
        if any(not val([j, j], 0, e) for z in "W8" for j in left[z]) or not left["L"]:
            continue
        fam = {"u": st["u"]}
        for name in "Qde":
            ys = list(light[name])
            for i in left[name]:
                g = next((y for y in ys if val([i, y], 0, e)), None)
                if g is None:
                    break
                ys.remove(g)
            else:
                fam[name] = ys
        if len(fam) < 4:
            continue
        stat["pairs of Q, d, e, W, 8 in W or K"] += 1
        got = set()
        for hu in left["L"]:
            if ph[hu] != want["Hu"]:
                continue
            for hd in light["L"]:
                if ph[hd] != want["Hd"] or not val([hu, hd], 0, e):
                    continue
                ys, ok = [y for y in light["L"] if y != hd], True
                for i in left["L"]:
                    if i != hu:
                        g = next((y for y in ys if val([i, y], 0, e)), None)
                        if g is None:
                            ok = False
                            break
                        ys.remove(g)
                if ok and len(ys) == 3:
                    mat = lambda a, b, h: [[val([x, y, h], 1, e) for y in b] for x in a]  # noqa: E731, B023
                    r = term_rank(mat(fam["Q"], fam["u"], hu)), term_rank(mat(fam["Q"], fam["d"], hd)), term_rank(mat(ys, fam["e"], hd))
                    kp = {z: len(v) - (z == "L") for z, v in left.items() if len(v) - (z == "L")}
                    got.add((r, json.dumps(kp, sort_keys=True)))
        if not got:
            continue
        stat["mu and every pair in W or K"] += 1
        pos = [int(i) for i in inv[on]]
        flat = certificate(q[pos], d) is None
        cub = flat and support(q, d, pos, w)[0] == "yes"
        for g in got:
            c = tab.setdefault(g, Counter())
            c["characters"] += 1
            c["D = 0"] += flat
            c["D = 0 and cubic F = 0"] += cub
            if cub:
                sets.append({"term ranks u d e": g[0], "pairs with mass from K": json.loads(g[1]), "on": [m.c.name[ct.neu[i]] for i in pos]})
    res = [{"term ranks u d e": r, "pairs with mass from K": json.loads(kp), **c} for (r, kp), c in tab.items()]
    for z in res:
        kp = z["pairs with mass from K"]
        z["E1 count mod 3"] = sum({"Q": 1, "d": 1, "8": 1, "L": -1, "e": -1, "W": -1}[a] * b for a, b in kp.items()) % 3
    res.sort(key=lambda z: (-sum(z["term ranks u d e"]), sum(z["pairs with mass from K"].values())))
    print(dict(stat), "rows", len(res), f"{time.time() - t0:.0f} s")
    for z in res[:30]:
        print("  ", z)
    json.dump({"key": m.d["key"], "class": int(which), "symmetry": m.c.char["symmetry"], "WORST": int(worst), **stat, "mu of class 0, every pair in W or K": res, "sets with D = 0 and cubic F = 0": [z for z in sets if sum(z["term ranks u d e"]) > 7]}, open(out, "w"), indent=0)


if __name__ == "__main__":
    main(*sys.argv[1:])

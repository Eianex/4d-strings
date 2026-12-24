"""Extra pairs, multiplets of the colour group, breaking and proton decay in one Z6-I model without
supersymmetry (task z6i-yukawa-orders). Selection rules only (e6_z6i_yukawa.py).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE LOG ROW   (LOG = `stored` or JSON lines)
"""

import itertools
import json
import sys
from collections import Counter, defaultdict

import e6_z6i_odd as od
import e6_z6i_rank as rk
import e6_z6i_scan as sc
import e6_z6i_states as st
import e6_z6i_yukawa as yk
import numpy as np
from scipy.optimize import linear_sum_assignment

WEIGHTS = {3: [(1, 0), (-1, 1), (0, -1)], -3: [(-1, 0), (1, -1), (0, 1)], 1: [(0, 0)]}
KIND = {"Q": (-3, 1, 1), "u": (3, 0, -4), "d": (3, 0, 2), "L": (1, 1, -3), "e": (1, 0, 6),
        "N": (1, 0, 0), "T": (1, 2, 0), "X": (-3, 1, -5), "O": (8, 0, 0)}


def kind_of(lab, y):
    """Name of the multiplet of a weight; b = conjugate."""
    c, t, y = (int(lab[0]), int(lab[1])), abs(int(lab[2])), round(float(y))
    for name, (col, tt, yy) in KIND.items():
        for s, end in ((1, ""), (-1, "b")):
            if col == 8:
                ok = c not in [w for v in WEIGHTS.values() for w in v]
            else:
                ok = c in WEIGHTS[col * s if abs(col) == 3 else col]
            if ok and t == tt and y == s * yy:
                return name + (end if name not in ("N", "T", "O") else "")
    return str((c, t, y))


def ranks(o, has, pair, top=3):
    """[rank with entries of order <= n for n = 1..top, rank at any order, wanted]."""
    a, b = o.f[pair], o.f[pair + "b"]
    m = yk.cost(o, has, a, b, (), top)
    out = []
    for lim in [*range(1, top + 1), yk.BIG]:
        i, j = linear_sum_assignment((m <= lim).astype(float), maximize=True)
        out.append(int((m <= lim)[i, j].sum()))
    return out, min(len(a), len(b)), m


def gauge_exchange(o, sign, roots):
    """{charge type of a root: pairs of fermion types it connects}."""
    s, on = o.s, np.flatnonzero(np.round(2 * o.s["r"][:, 0]).astype(int) == sign)
    a, b, w, f = o.frame
    out = defaultdict(Counter)
    for x in roots:
        lab = np.round([2 * x @ a, 2 * x @ b, 2 * x @ w]).astype(int)
        y = 6 * x @ f - 4 * lab[0] - 2 * lab[1] - 3 * lab[2]
        if not lab[:2].any() or abs(y) < 1e-3:
            continue
        for i in on:
            d = np.abs(s["q"][on] - s["q"][i] - x).max(1) < 1e-3
            d &= np.abs(s["P"][on] - s["P"][i]).max(1) < 1e-3
            d &= np.abs(s["r"][on] - s["r"][i]).max(1) < 1e-3
            for j in on[d]:
                out[kind_of(lab, y)][" - ".join(sorted((kind_of(o.lab[i], o.y[i]), kind_of(
                    o.lab[j], o.y[j]))))] += 1
    return {k: dict(v) for k, v in out.items()}


def fermion(o, sign, name):
    """{weight (colour, 2T): indices} of a fermion type."""
    col, t, y = KIND[name]
    r0 = np.round(2 * o.s["r"][:, 0]).astype(int) == sign
    return {(c, tt): o.pick(r0, (*c, tt), y) for c in WEIGHTS[col] for tt in ({t, -t})}


def four(o, sign, op, top=2):
    """Lowest order of a four-fermion operator without derivatives and the number of weight
    products at that order."""
    f = [fermion(o, sign, x) for x in op]
    combos = []
    for ws in itertools.product(*f):
        if not sum(w[1] for w in ws) and not np.sum([w[0] for w in ws], 0).any():
            if len({(op[i], ws[i]) for i in range(4)}) == 4:
                combos.append(ws)
    for n in range(top + 1):
        hit = Counter()
        tab = o.table(n)
        for ws in combos:
            for t in itertools.product(*(x[w] for x, w in zip(f, ws, strict=True))):
                g = o.key(-o.G[list(t)].sum(0))
                for v in tab.get(g, ()):
                    h = -int(o.D[[*t, *v]].sum(0) @ o.w5)
                    if (h == 0 if n == 0 else o.walk(h, list(v)) or (n >= 2 and h in
                                                                     o.reach[n - 2])):
                        hit[tuple(sorted(int(z) for z in t))] += 1
                        break
        if hit:
            return n, len(hit)
    return f"> {top}", 0


def triplets(o, sign, top=1):
    """Lowest orders of the couplings of each coloured scalar (3, 1) with 6Y = 2 (and conjugate)
    to pairs of light-type fermions."""
    ops = {"QQ": ("Q", "Q"), "QL": ("Q", "L"), "ud": ("u", "d"), "ue": ("u", "e")}
    fam = {k: fermion(o, sign, k) for k in "QudLe"}
    s0 = np.round(2 * o.s["r"][:, 0]).astype(int) == 0
    out = []
    for i in o.pick(s0, (1, 0, 0), 2):
        (j,) = [j for j in o.pick(s0, (-1, 0, 0), -2) if np.abs(o.s["q"][j] + o.s["q"][i]).max()
                < 1e-3 and np.abs(o.s["r"][j] + o.s["r"][i]).max() < 1e-3
                and np.abs(o.s["P"][j] + o.s["P"][i]).max() < 1e-3]
        row = {}
        for name, (a, b) in ops.items():
            best = None
            for w1, x1 in fam[a].items():
                for w2, x2 in fam[b].items():
                    for z, c, y in ((i, (1, 0), 2), (j, (-1, 0), -2)):
                        if (np.add(w1[0], w2[0]) + c).any() or w1[1] + w2[1] or (
                                KIND[a][2] + KIND[b][2] + y):
                            continue
                        for p in x1:
                            for q in x2:
                                n = o.lowest((p, q), (z,), top if best is None else best, 1)
                                if n is not None and (best is None or n < best):
                                    best = n
            row[name] = best
        out.append(((int(o.s["a"][i]), int(o.s["k"][i])), row))
    return out


def main(log, i):
    if log == "stored":
        row = json.loads(od.DATA.read_text())["(-1)^F e(p.delta), three families without tachyon"][i]
    else:
        row = [json.loads(x) for x in open(log)][i]
    m = st.Model(row)
    roots = rk.roots_of(m)
    w, sign = rk.frames(m, roots)[0]
    o = yk.Orders(m, w, sign)
    if len(o.f["Q"]) - len(o.f["Qb"]) != 3:
        sign = -sign
        o = yk.Orders(m, w, sign)
    o.type, o.frame = 1, w
    has = o.span()
    print(" x ".join(f"{sc.label(*y[:2])}_{y[2]}" for y in sc.components(roots)))
    for p in ("Q", "u", "d", "L", "e", "T", "X", "O"):
        if len(o.f[p]) and len(o.f[p + "b"]):
            r, want, mat = ranks(o, has, p)
            print("  pairs", p, "rank with orders <= 1, 2, 3, any:", r, "wanted", want,
                  "(Majorana)" if p in "TO" else "", dict(Counter(mat.ravel().tolist())))
    print("  gauge bosons with colour and hypercharge connect:", gauge_exchange(o, sign, roots))
    for op in (("Q", "Q", "Q", "L"), ("u", "u", "d", "e")):
        print("  four fermions", "".join(op), "lowest order, products:", four(o, sign, op))
    t = Counter()
    for sec, r in triplets(o, sign):
        bad = [max(r[a], r[b]) for a in ("QQ", "ud") for b in ("QL", "ue")
               if r[a] is not None and r[b] is not None]
        t[sec, tuple(r.items()), min(bad, default=None)] += 1
    for k, v in sorted(t.items(), key=str):
        print("  triplet scalar", v, "x", k)


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]))

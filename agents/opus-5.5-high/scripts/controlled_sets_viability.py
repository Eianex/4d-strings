# ruff: noqa: E501
r"""One point, everything at once: light states after the masses of W and of K, Yukawas, lepton and baryon number couplings between them, and the anomaly identity on the set (task controlled-sets, joint viability).

Masses of K: every pair of light states of opposite charges whose classes add up to 0 gets one drawn number times the partner scale (K has no holomorphy: classes are the only condition).  The light combination
left over is orthogonal to it.  For H: the two light H_u also get K masses with the L of their classes; the pair with the top coupling is the Higgs pair, the other a heavier doublet pair.
Couplings: products to VEVS vevs, one drawn number per invariant.  "never": no product of the set at any degree (integer programme) for any member of the class.
Run: python FILE LABELS.pkl SETS.jsonl LINE POINTS.json POINT DRAWS VEVS OUT.json
"""

import json
import sys
from collections import Counter, defaultdict

import controlled_sets_point as cp
import controlled_sets_zero as cz
import m1_m4_physics as ph
import numpy as np
from generic_count_lib import inside, reduce

C = {"L": 1, "H": 1, "e": 1, "eb": 1, "Q": -1, "Qb": -1, "d": -1, "db": -1}


def main(labels, sets, line, points, point, draws, vevs, out):
    rec, pts = [json.loads(x) for x in open(sets)][int(line)], json.load(open(points))
    p = cz.Zero(labels, rec["on"], pts["degree"], 1 + pts["seed"], use=False)
    m, c, n = p.ct.m, p.t.c, p.t.n
    b = m.lattice(p.t.on)
    red = lambda v: tuple(int(z) for z in reduce(b, v))  # noqa: E731
    t, zero = red(m.t), red(0 * m.t)
    y = np.array(pts["points"][int(point)]["vevs"]).T.ravel()
    st = defaultdict(list)
    for j, ty in enumerate(c.type):
        st[ty].append(j)
    cls = {j: red(m.x[j]) for j in range(len(c.type))}
    names = {}
    for k in st:
        if k != "1":
            for j in st[k]:
                names.setdefault((k, cls[j]), f"{k}{len({v for q, v in names if q == k})}")
    # K has no holomorphy but the same charges: names of classes only
    res = {"key": rec["key"], "on": rec["on"], "classes": {}, "draws": []}
    for (k, v), q in names.items():
        res["classes"][q] = {"fields": [c.name[j] for j in st[k] if cls[j] == v], "class": v}
    print({k: v["fields"] for k, v in res["classes"].items()})
    print("order of the class of W", next(i for i in range(1, 99) if inside(b, i * m.t)))
    for s in range(int(draws)):
        q = ph.Physics(None, None, None, 100 + s, False, p)
        q.x = np.exp(y[:n] + 1j * y[n:])
        rng, light, spare = np.random.default_rng(s), {}, {}
        for r, w in p.ct.blocks.values():
            z = q.tensor((r, w), 7, b).sum(0)
            for a, side in ((z.T, r), (z, w)):
                by = defaultdict(list)
                for i, j in enumerate(side):
                    by[cls[j]].append(i)
                for v, ix in by.items():
                    u = ph.null(a[:, ix], 1e-12)
                    for g in u.T:
                        x = np.zeros(len(side), complex)
                        x[ix] = g
                        light.setdefault(m.type[side[0]], []).append((v, x))
        for k in "QudeLH":
            light.setdefault(k, [(cls[j], np.eye(len(st[k]))[i].astype(complex)) for i, j in enumerate(st[k])])
        got = {k: Counter(names[k, v] for v, _ in z) for k, z in light.items() if z}
        left = []
        for a, side in (("H", "L"), ("Qb", "Q"), ("db", "d"), ("ub", "u"), ("eb", "e")):
            for v, _ in light.get(a, []):
                part = [i for i, (w, _) in enumerate(light[side]) if red(np.array(v) + np.array(w)) == zero]
                if a == "H":
                    left.append((names[a, v], [names[side, light[side][i][0]] for i in part]))
                if not part:
                    if a != "H":
                        left.append((names[a, v], "no mass from K either"))
                    continue
                g = rng.normal(size=len(part)) + 1j * rng.normal(size=len(part))
                g /= np.linalg.norm(g)
                heavy = sum(z.conjugate() * light[side][i][1] for z, i in zip(g, part, strict=True))
                spare.setdefault(side, []).append((light[side][part[0]][0], heavy, names[a, v]))
                _, _, w = np.linalg.svd(g[None])
                new = [(light[side][part[0]][0], sum(z.conjugate() * light[side][i][1] for z, i in zip(r_.conjugate(), part, strict=True))) for r_ in w[1:].conj()]
                light[side] = [z for i, z in enumerate(light[side]) if i not in part] + new
        o = {"light under W": {k: dict(v) for k, v in got.items()}, "H and their partners in K": left, "light after K": {k: dict(Counter(names[k, v] for v, _ in light[k])) for k in "QudeL"},
             "heavy by K": {k: [(names[k, v], a) for v, _, a in z] for k, z in spare.items()}}
        ny = int(vevs)
        tq = {k: q.tensor(tuple(st[x] for x in k), ny, b).sum(0) for k in ("QuH", "QdL", "LLe", "udd")}
        o_ = np.sign(np.subtract.outer(np.arange(len(st["d"])), np.arange(len(st["d"]))))      # epsilon of colour and of weak isospin: antisymmetric in the two equal fields
        tq["udd"] = tq["udd"] * o_[None]
        o_ = np.sign(np.subtract.outer(np.arange(len(st["L"])), np.arange(len(st["L"]))))
        tq["LLe"] = tq["LLe"] * o_[:, :, None]
        base = {k: np.array([x for _, x in light[k]]).T for k in "QudeL"}
        if s == 0:
            o["base"] = {k: [names[k, v] for v, _ in light[k]] for k in "QudeL"}
        top = max(light["H"], key=lambda z: ph.numbers(ph.put(tq["QuH"], base["Q"], base["u"], z[1]))[0])
        o["up"] = ph.numbers(ph.put(tq["QuH"], base["Q"], base["u"], top[1]))
        hd = [x for x in spare.get("L", []) if x[2] == names["H", top[0]]]
        o["Higgs pair"] = [names["H", top[0]], [names["L", x[0]] for x in hd]]
        for _, x, _ in hd[:1]:
            o["down"] = ph.numbers(ph.put(tq["QdL"], base["Q"], base["d"], x))
            o["leptons"] = ph.numbers(ph.put(tq["LLe"].transpose(0, 2, 1), base["L"], base["e"], x))
        f = {}
        for k in ("QdL", "LLe", "udd"):
            z = np.einsum("abc,ai,bj,ck->ijk", tq[k], *(base[x] for x in k))
            f[k] = {}
            for i in np.argwhere(np.abs(z) > 1e-12):
                w = " ".join(f"{names[a, light[a][g][0]]}" for a, g in zip(k, i, strict=True))
                f[k][w] = max(f[k].get(w, 0), float(f"{abs(z[tuple(i)]):.2g}"))
        o["couplings between light states, largest"] = f
        zz = [np.einsum("abc,ai,bj,ck->ijk", tq[k], *(base[x] for x in k)) for k in ("QdL", "udd")]
        o["largest product through one squark of the light d"] = float(max(np.abs(np.einsum("ik,uv->ikuv", zz[0][:, q], zz[1][:, q].conj())).max() for q in range(len(light["d"]))))
        # heavy d states: both couplings, exchange at the scale of their own mass
        hv = spare.get("d", [])
        o["the same through the d pairs with mass from K"] = [float(np.abs(np.einsum("ik,uv->ikuv", np.einsum("abc,ai,b,ck->ik", tq["QdL"], base["Q"], x, base["L"]), np.einsum("abc,ai,b,cj->ij", tq["udd"], base["u"], x, base["d"]).conj())).max()) for _, x, _ in hv]
        res["draws"].append(o)
        for k, v in o.items():
            print("  ", k, v, flush=True)
    # least number of vevs of every coupling class by class
    tab = {}
    for k in ("QuH", "QdL", "LLe", "udd"):
        for a in {names[k[0], cls[j]] for j in st[k[0]]}:
            for d in {names[k[1], cls[j]] for j in st[k[1]]}:
                for e in {names[k[2], cls[j]] for j in st[k[2]]}:
                    v = [np.array(res["classes"][x]["class"]) for x in (a, d, e)]
                    if red(sum(v)) == t:
                        f = [cp.first(m, p.t.on, [i, j, h]) for i in st[k[0]] if names[k[0], cls[i]] == a for j in st[k[1]] if names[k[1], cls[j]] == d for h in st[k[2]] if names[k[2], cls[h]] == e and (k != "udd" or h != j)]
                        g = [x for x in f if isinstance(x, int)]
                        tab[f"{a} {d} {e}"] = min(g) if g else "never"
    res["least vevs of every coupling allowed by the classes"] = tab
    print("least vevs by classes", tab)
    json.dump(res, open(out, "w"), indent=0, default=str)


if __name__ == "__main__":
    main(*sys.argv[1:])

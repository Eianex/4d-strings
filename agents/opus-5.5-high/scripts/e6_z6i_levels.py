"""The Z6-I class with two exchanged E6 blocks at levels (k3, k2) = (2, 1) and (1, 2).

Uses the 46 lattices, the classes of h and the net index of z6i-class (branch z6i-class 0f86e1c9:
e6_z6i_types.py, e6_z6i_scan.py, e6_z6i_index.py, data e6_z6i_class.json); nothing of it is redone.
Charges in orthonormal coordinates: gauge roots have norm 2 at level 1 and norm 1 at level 2.

algebras      for each lattice: does its root system (all h = 0 roots) hold an A2 of level k3
              orthogonal to an A1 of level k2, and in which simple factors. The unbroken roots of
              any h are a subset, so a lattice without such a pair is excluded for every h.
reversed      roots turned into minus themselves: gauge bosons without charge, hidden rank
scan LOG      [type ...] [sSTEP oOFFSET]: every class of h, every pair (colour, weak) up to the
              unbroken Weyl group, net content under SU(3) x SU(2) only (no hypercharge assumed).
              A hit has net 3 (3,2) + 6 (3bar,1) and nothing else coloured.
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts;DIR_OF_Z6I_CLASS python FILE CLASS_JSON MODE ...
"""

import json
import sys
import time
from collections import Counter

import e6_z6i_scan as sc
import e6_z6i_types as ty
import numpy as np

EPS = 1e-5
LEVELS = ((2, 1), (1, 2))
KINDS = (*LEVELS, (2, 1, "diagonal"), (1, 2, "diagonal"))
WANT = {(0, 1, 1): 3, (1, 0, 0): 6}


def three_parts(_, gens, b, gram, own=True):
    """e6_z6i_scan.three_parts for a lattice of its own (own = True), with small arrays."""
    assert own
    inv = np.linalg.inv(gram)
    rad = next(np.round(3 * x).astype(int) % 3 for x in inv * 256 if np.abs(3 * x - np.round(3 * x)
               ).max() < 1e-4 and (np.round(3 * x) % 3).any())
    piv = int(np.flatnonzero(rad)[0])
    rad = rad * rad[piv] % 3
    keep = [i for i in range(14) if i != piv]
    w = np.zeros(14, np.int32)
    w[keep] = 3 ** np.arange(13)
    k = np.arange(3**13, dtype=np.int32)
    e = np.zeros((len(k), 14), np.int8)
    for i, j in enumerate(keep):
        e[:, j] = k // 3**i % 3
    del k

    def index(x):
        return ((x - x[:, piv:piv + 1] * rad) % 3) @ w
    lab = sc.orbits(e, index, gens, 3)
    first, size = np.unique(lab, return_counts=True)
    g = np.round(gram).astype(int)
    reps = [(e[r].astype(int), int(z)) for r, z in zip(first, size, strict=True)]
    return [(c, z) for c, z in reps if (c @ g @ c) % 3 == 0]


sc.three_parts = three_parts                           # same result, a third of the memory


def lattice(t):
    case, p, c = t["case A"] or t["case B"]
    sp = sc.space(case)
    return sp, sc.Lattice(sp, np.array(c), p), case


def lead(x, sub):
    return x[(x @ sub.T > -EPS).all(1)] if len(sub) and len(x) else x


GEN = np.random.default_rng(8).normal(size=18)


def frames(r, k3, k2):
    """[(a, b, w)]: simple colour roots of norm 2/k3, weak root of norm 2/k2, one for each orbit of
    the Weyl group of the roots r."""
    n2 = (r**2).sum(1)
    c, s = r[np.abs(n2 - 2 / k3) < EPS], r[np.abs(n2 - 2 / k2) < EPS]
    pos = r[r @ GEN > 0]
    out = []
    if len(c) < 6 or len(s) < 2:
        return out
    for a in lead(c, pos):
        s1 = pos[np.abs(pos @ a) < EPS]
        for b in lead(c[np.abs(c @ a + 1 / k3) < EPS], s1):
            s2 = s1[np.abs(s1 @ b) < EPS]
            w = s[(np.abs(s @ a) < EPS) & (np.abs(s @ b) < EPS)]
            out += [(a, b, x) for x in lead(w, s2)]
    return out


def orth(x, *z):
    return x[np.all([np.abs(x @ y) < EPS for y in z], axis=0)]


def diagonal_frames(r, k3, k2):
    """The same for the diagonal subgroups, as coroots (a, b, w): (1, 2) with the weak force in two
    orthogonal SU(2) of level 1, (2, 1) with colour in two orthogonal SU(3) of level 1."""
    one = r[np.abs((r**2).sum(1) - 2) < EPS]
    pos = r[r @ GEN > 0]
    out = []
    if len(one) < (14 if k3 == 2 else 10):
        return out

    def colours(x, p):
        for a in lead(x, p):
            p1 = orth(p, a)
            for b in lead(x[np.abs(x @ a + 1) < EPS], p1):
                yield a, b, orth(p1, b)
    for a, b, p in colours(one, pos):
        x = orth(one, a, b)
        if k2 == 2:
            for w in lead(x, p):
                out += [(a, b, w + v) for v in lead(orth(x, w), orth(p, w))]
        else:
            for c, d, q in colours(x, p):
                out += [(a + c, b + d, w) for w in lead(orth(x, c, d), q)]
    return out


def dynkin(q, fr, coroots=False):
    """Dynkin labels (l1, l2, lw) of the charges q."""
    x = np.stack([z if coroots else 2 * z / (z @ z) for z in fr], 1)
    lab = q @ x
    assert not len(lab) or np.abs(lab - np.round(lab)).max() < 1e-4, "label not integer"
    return np.round(lab).astype(int)


LOW = {(0, 0): {}, (1, 0): {}, (0, 1): {}, (1, 1): {(0, 0): 2}, (2, 0): {(0, 1): 1},
       (0, 2): {(1, 0): 1}}


def net_content(q, n, fr, coroots=False):
    """Net coloured content {(l1, l2, lw): number > 0}, highest weights, without hypercharge."""
    w = Counter()
    for t, k in zip(map(tuple, dynkin(q, fr, coroots).tolist()), n.tolist(), strict=True):
        w[t] += k
        w[tuple(-x for x in t)] -= k
    out = {}
    for t in sorted(w, key=lambda t: (-t[0] - t[1], -t[2])):
        k = round(w[t], 4)
        if min(t) < 0 or t[:2] == (0, 0) or abs(k) < 1e-3:
            continue
        if t[:2] not in LOW:
            out["other"] = 1
            break
        if k > 0:
            out[t] = round(k)
        for z in range(t[2], -1, -2):
            w[(*t[:2], z)] -= k
            for x, m in LOW[t[:2]].items():
                w[(*x, z)] -= k * m
    return out


def oriented(c):
    """Put the net (3, 2) in (0, 1; 1)."""
    if c.get((1, 0, 1), 0):
        c = {(t[1], t[0], t[2]) if t != "other" else t: k for t, k in c.items()}
    return c


def factor_of(comp, z):
    """(name_level, long or short) of the simple factor that contains the root z."""
    for rank, n, k, x in comp:
        if np.abs(x - z).max(1).min() < 1e-4:
            return f"{sc.label(rank, n)}_{k}"
    raise AssertionError


def algebras(types):
    for t in types:
        _, lat, _ = lattice(t)
        r = sc.unbroken(lat, np.zeros(24))
        comp = sc.components(r)
        n2 = (r**2).sum(1)
        row = {"type": t["type"], "det": t["det"], "roots": t["roots"], "level 1": int(
            (np.abs(n2 - 2) < EPS).sum()), "level 2": int((np.abs(n2 - 1) < EPS).sum()),
            "neutral vectors of norm 2 projected to 0": int((np.abs(lat.x).max(1) < EPS).sum())}
        for k3, k2 in LEVELS:
            row[f"{k3}{k2}"] = sorted({(factor_of(comp, a), factor_of(comp, w))
                                       for a, _, w in frames(r, k3, k2)})
        print(json.dumps(row), flush=True)


def reversed_roots(types):
    """Roots of the left lattice N' that the twist sends to minus themselves. Each pair gives one
    gauge boson E_a + E_-a without any charge under the Cartan of I: the rank can exceed 14.
    They lie in the projection of N on the reversed plane; N' is unimodular, so a vector is in N'
    if its products with generators of N' are integers."""
    from strings4d import niemeier_e6 as ne
    from strings4d.front_a3 import _lll

    turn = np.zeros((24, 24))
    turn[:6, 6:12] = turn[6:12, :6] = turn[12:18, 12:18] = np.eye(6)
    turn[18:, 18:] = sc.zi.FLIP
    n0 = np.array(ne.niemeier_e6_basis().tolist(), float)[:, :24]
    half = sc.zi.hnf_basis(n0 @ (np.eye(24) - turn) / 2, 36)
    g = half @ sc.G24 @ half.T
    half = np.array(_lll(9 * g).tolist(), float) @ half
    g = half @ sc.G24 @ half.T
    x = sc.zi.short(g, np.zeros(len(g)), 2.) @ half
    x = x[np.abs(np.einsum("ni,ij,nj->n", x, sc.G24, x) - 2) < 1e-6]
    print("vectors of norm 2 in the projection", len(x), "rank", len(g))
    for t in types:
        _, lat, _ = lattice(t)
        v = np.round(lat.m * n0 @ sc.G24 @ lat.delta).astype(int) % lat.m
        c = int(np.gcd.reduce([*v, lat.m]))
        v, m = v // c, lat.m // c
        gen = np.vstack([m * n0, *[v[j] * n0[i] - v[i] * n0[j] for i in range(24)
                                   for j in range(i)], lat.delta])
        p = x @ sc.G24 @ gen.T
        y = x[(np.abs(p - np.round(p)) < 1e-5).all(1)]
        ip = np.abs(y @ sc.G24 @ y.T)
        print(json.dumps({"type": t["type"], "det": t["det"], "reversed roots": len(y),
                          "mutually orthogonal": bool(((ip < 1e-6) | (np.abs(ip - 2) < 1e-6)
                                                       ).all())}), flush=True)


def trim(limit=40e6):
    """Empty the point caches of e6_z6i_index when they are large (memory)."""
    zi = sc.zi
    cos = [c for c in vars(zi).values() if isinstance(c, zi.Coset)]
    size = sum(a.nbytes + 200 for c in cos for a in c.cache.values())
    size += sum(a.nbytes + 100 for t in zi.EXCHANGE.values() for a in t)
    if size > limit:
        zi.EXCHANGE.clear()
        for c in cos:
            c.cache.clear()


def scan(types, log, step=1, offset=0):
    t0 = time.time()
    for t in types:
        sp, lat, case = lattice(t)
        hs = [h for h, _ in ty.h_classes(sp, lat)]
        stat = Counter({"classes": len(hs)})
        nq, kinds = ({k: Counter() for k in KINDS} for _ in range(2))
        for i in range(offset, len(hs), step):
            h = hs[i]
            stat["done"] += 1
            if stat["done"] % 20 == 0:
                trim()
            r = sc.unbroken(lat, h)
            fr = {k: (frames if len(k) == 2 else diagonal_frames)(r, *k[:2]) for k in KINDS}
            if not any(fr.values()):
                continue
            m = sc.zi.Model(case, h, lat.delta, lat.m)
            m.dd = lat.d1
            q, n = sc.net_index(m)
            assert sc.gs_defect(q, n, sp.b) < 1e-6 * max(1, n.sum()), ("Green-Schwarz", h.tolist())
            for k, fs in fr.items():
                stat[f"with frame {k}"] += bool(fs)
                seen = set()
                for f in fs:
                    c = oriented(net_content(q, n, f, len(k) == 3))
                    nq[k][c.get((0, 1, 1), 0) - c.get((1, 0, 1), 0)] += 1
                    kinds[k][str(sorted(c.items(), key=str))] += 1
                    if c != WANT:
                        continue
                    comp = sc.components(r)
                    key = (stat[f"hit {k}"],)
                    if len(k) == 2:
                        key = tuple(factor_of(comp, z) for z in (f[0], f[2]))
                    stat[f"hit {k}"] += key not in seen
                    if key in seen:
                        continue
                    seen.add(key)
                    with open(log, "a") as fo:
                        fo.write(json.dumps({
                            "type": t["type"], "case": case, "p": lat.m, "class": i, "levels": k,
                            "216 h": np.round(216 * h).astype(int).tolist(),
                            "216 delta": np.round(216 * lat.delta).astype(int).tolist(),
                            "group": " x ".join(f"{sc.label(*x[:2])}_{x[2]}" for x in comp),
                            "factors": key, "a": f[0].tolist(), "b": f[1].tolist(),
                            "w": f[2].tolist()}) + "\n")
        print(json.dumps({"type": t["type"], "roots": t["roots"], **stat, "net Q by level": {
            str(k): dict(sorted(c.items())) for k, c in nq.items()}, "net coloured content": {
            str(k): dict(c.most_common()) for k, c in kinds.items()}}), round(time.time() - t0),
            "s", flush=True)


if __name__ == "__main__":
    T = json.load(open(sys.argv[1]))["invariant lattices"]
    if sys.argv[2] == "algebras":
        algebras(T)
    elif sys.argv[2] == "reversed":
        reversed_roots(T)
    else:
        arg = sys.argv[4:]
        st = [int(x[1:]) for x in arg if x[0] in "so"] or [1, 0]
        pick = [int(x) for x in arg if x.isdigit()]
        scan([T[i] for i in pick] if pick else T, sys.argv[3], *st)

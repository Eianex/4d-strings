"""All shifts of the four-planes orbifold that keep SU(3) x SU(2) at level 2 with k_Y/k_2 = 5/3.

Colour and the weak force sit in the diagonal of the exchanged E6 pair, hypercharge is
Y = K.t + C.z with t the T8 direction of the left SU(3) and z a minimal weight of the third E6
(case (b) of R5033).  Run: python four_planes_scan.py OUT.json
"""

import itertools
import json
import sys
from collections import Counter
from pathlib import Path

import four_planes_engine as fp
import numpy as np

DATA = Path(__file__).resolve().parents[1] / "data" / "four_planes_links.json"
E6, INV6 = fp.E6, fp.INV6
UNIT = np.eye(6)
THETA = np.array([1, 2, 2, 3, 2, 1.0])  # highest root, labels 1..6 with node 2 the branch leg
COL, LEFT = (UNIT[0], UNIT[2]), (UNIT[4], UNIT[5])
assert abs(THETA @ E6 @ THETA - 2) < 1e-9 and abs(THETA @ E6 - INV6[1] @ E6).max() < 1e-9


def frame():
    a, b = COL
    omega = (2 * a + b) / 3
    for sign in (1, -1):
        t = sign * (LEFT[0] + 2 * LEFT[1]) / 6
        x = omega + LEFT[0] / 2 + t
        val = x @ E6
        if abs(val - np.round(val)).max() < 1e-9:
            cls = next(c for c in (1, 2) if near_int(x - fp.REPS6[c]))
            return t, cls
    raise AssertionError


def near_int(x):
    return abs(x - np.round(x)).max() < 1e-6


T, CLS = frame()
ZS = fp.short(E6, fp.REPS6[CLS], 1.34)
assert len(ZS) == 27


def weyl():
    gens = [np.round(UNIT - np.outer(E6[k], UNIT[k])).astype(int) for k in range(6)]
    seen, todo = {np.eye(6, dtype=int).tobytes(): np.eye(6, dtype=int)}, [np.eye(6, dtype=int)]
    while todo:
        new = []
        for m in todo:
            for g in gens:
                x = m @ g
                k = x.tobytes()
                if k not in seen:
                    seen[k] = x
                    new.append(x)
        todo = new
    return np.array(list(seen.values()))


def halves():
    half = [np.array(x) / 2 for x in itertools.product(range(2), repeat=6)]
    kind = {tuple(x): round((x @ E6 @ x) % 1, 3) for x in half}
    t1 = next(x for x in half if kind[tuple(x)] == 0.5)
    u1 = next(x for x in half if x.any() and kind[tuple(x)] == 0 and kind[tuple((x + t1) % 1)] == 0)
    return t1, u1


def label(s0, s1, t0):
    g = fp.REPS6[1]
    return (
        tuple(np.round(3 * s0 @ E6).astype(int) % 3)
        + tuple(np.round(3 * s1 @ E6).astype(int) % 3)
        + (int(np.round(3 * (2 * s0 + s1) @ E6 @ g)) % 3,)
        + tuple(np.round(2 * t0 @ E6).astype(int) % 2)
    )


def shifts():
    """One (s0, s1, t0) of each class."""
    t1, u1 = halves()
    w = weyl()
    fixes = [m for m in w if near_int(t1 @ m - t1) and near_int(u1 @ m - u1)]
    # Weyl elements of the pair that keep the frame: all that fix colour, the weak root and T
    keep = [
        m
        for m in w
        if all(abs(r @ m - r).max() < 1e-9 for r in (*COL, T))
        and (abs(LEFT[0] @ m - LEFT[0]).max() < 1e-9 or abs(LEFT[0] @ m + LEFT[0]).max() < 1e-9)
    ]
    dual = INV6  # rows: fundamental weights
    s0s, t0s = [], []
    for n in itertools.product(range(3), repeat=6):
        x = np.array(n) @ dual / 3
        if near_int(np.array([x @ E6 @ r for r in (*COL, LEFT[0])])):
            s0s.append(x)
    for n in itertools.product(range(2), repeat=6):
        x = np.array(n) / 2
        if near_int(np.array([x @ E6 @ r for r in (*COL, LEFT[0])])):
            t0s.append(x)
    s1s = [np.array(n) @ dual / 3 for n in itertools.product(range(3), repeat=6)]

    def cls(x):
        return next(c for c in range(3) if near_int(3 * x - fp.REPS6[c]))

    c1 = [cls(x) for x in s1s]
    seen, out, total = set(), [], 0
    for s0 in s0s:
        c0 = cls(s0)
        for s1, c in zip(s1s, c1, strict=True):
            if c != c0:
                continue
            for extra in range(3):
                x1 = s1 + fp.REPS6[extra]
                n = 2 * s0 @ E6 @ s0 + x1 @ E6 @ x1
                if abs(1.5 * n - round(1.5 * n)) > 1e-6:
                    continue
                for t0 in t0s:
                    total += 1
                    lab = label(s0, x1, t0)
                    if lab in seen:
                        continue
                    out.append((s0, x1, t0))
                    front = [(s0, x1, t0)]
                    left = [(s0 @ m, t0 @ m) for m in keep]
                    del front
                    pairs = {}
                    for p0, q0 in left:
                        for sg in (1, -1):
                            pairs[label(sg * p0, x1, q0)] = (sg * p0, sg, q0)
                    rights = {}
                    for m in fixes:
                        y = x1 @ m
                        rights[label(s0, y, t0)] = y
                    for p0, sg, q0 in pairs.values():
                        for y in rights.values():
                            seen.add(label(p0, sg * y, q0))
    return out, total, (t1, u1), len(fixes), len(keep)


KINDS = {
    (3, 2, 1): "Q",
    (-3, 1, -4): "u",
    (-3, 1, 2): "d",
    (1, 2, -3): "L",
    (1, 1, 6): "e",
}


def content(charges, numbers, z):
    """Net number of left-handed multiplets by (colour, weak dimension, 6Y), from highest weights:
    colour 1, 3, -3, 8, 6, -6 and any weak spin."""
    k, c = charges[:, :6], charges[:, 6:]
    dy = np.stack([k @ E6 @ r for r in (*COL, LEFT[0])], axis=1)
    y6 = 6 * (k @ E6 @ T + c @ E6 @ z)
    count = Counter()
    for lab, y, n in zip(np.round(dy).astype(int), np.round(y6, 2), numbers, strict=True):
        if n:
            count[(*map(int, lab), float(y) + 0.0)] += int(n)
    out = {}
    # peel highest weights: colour Dynkin labels (p, q), weak label l
    while left := [w for w, n in count.items() if n and min(w[:3]) >= 0]:
        w = min(left, key=lambda w: (-(w[0] + w[1]) * 10 - w[2], w))
        n = count[w]
        p, q, lw, y = w
        out[(p, q, lw + 1, y)] = n
        for cw, mult in irrep(p, q).items():
            for m in range(-lw, lw + 1, 2):
                count[(*cw, m, y)] -= n * mult
    assert not any(count.values()), {k: v for k, v in count.items() if v}
    return out


def irrep(p, q, kept={}):  # noqa: B006
    """Weights of SU(3) irreps by Freudenthal's tensor trick (small ones are enough)."""
    if (p, q) not in kept:
        w = Counter()
        tri = [(1, 0), (-1, 1), (0, -1)]

        def sym(n, sign):
            c = Counter()
            for comb in itertools.combinations_with_replacement(tri, n):
                c[sign * sum(x[0] for x in comb), sign * sum(x[1] for x in comb)] += 1
            return c

        def prod(a, b):
            c = Counter()
            for x, m in a.items():
                for y, n in b.items():
                    c[x[0] + y[0], x[1] + y[1]] += m * n
            return c

        w = prod(sym(p, 1), sym(q, -1))
        if p and q:
            w.subtract(prod(sym(p - 1, 1), sym(q - 1, -1)))
        kept[p, q] = {k: v for k, v in w.items() if v}
    return kept[p, q]


SECTORS = [g for g in fp.G if g[1] != 2]  # the sectors with omega^2 are the conjugates


def index(model, table):
    """Net left-handed charges of the massless spectrum for the two torsions: [(array, numbers)].
    Only half of the twisted sectors is computed; charges count left-handed fields once."""
    eps, orbit, bad = fp.fast_phases(model, table)
    assert bad < 1e-6
    parts = {}
    for g in SECTORS:
        for o in (0, 1, 2):
            some = {k: v for k, v in eps.items() if k[0] == g and orbit[k] == o}
            parts[g, o] = fp.spectrum(g, some, model) if some else {}
    keys = {g: sorted(set().union(*(parts[g, o] for o in (0, 1, 2)))) for g in SECTORS}
    val = {
        g: np.array([[parts[g, o].get(k, 0) for k in keys[g]] for o in (0, 1, 2)]).reshape(3, -1)
        for g in SECTORS
    }

    def far(g, x1, x2):
        v = val[g][0] + fp.e(x1 / 72) * val[g][1] + fp.e(x2 / 72) * val[g][2]
        return (np.abs(v - np.round(v.real)).max() if v.size else 0), np.round(v.real).astype(int)

    firsts = [g for g in SECTORS if g[1] == 0]
    seconds = [g for g in SECTORS if g[1] == 1]
    good2 = [x for x in range(0, 72, 3) if all(far(g, 0, x)[0] < 1e-6 for g in seconds)]
    out = []
    for x2 in good2:
        for x1 in range(0, 72, 3):
            if all(far(g, x1, x2)[0] < 1e-6 for g in firsts):
                rows, nums = [], []
                for g in SECTORS:
                    # real sectors hold a field and its conjugate with opposite sign
                    n = far(g, x1, x2)[1]
                    rows += [k for k, m in zip(keys[g], n, strict=True) if m]
                    nums += [2 * m if g[1] else m for m in n if m]
                out.append(((x1, x2), np.array(rows), np.array(nums)))
    return out


def anomaly(rows, nums, seed=0):
    """t3 = t1 (z, z)/24 for the charge sums in random directions: relative failure."""
    rng = np.random.default_rng(seed)
    worst = 0
    for _ in range(4):
        z = rng.normal(size=12)
        q = rows[:, :6] @ E6 @ z[:6] + rows[:, 6:] @ E6 @ z[6:]
        size = 2 * z[:6] @ E6 @ z[:6] + z[6:] @ E6 @ z[6:]
        t1, t3 = nums @ q, nums @ q**3 / 6
        worst = max(worst, abs(t3 - t1 * size / 24) / (abs(nums) @ abs(q) ** 3 / 6))
    return worst


def main(path, step=1):
    table = {
        (tuple(g), tuple(h), n): (tuple(map(tuple, new)), k)
        for g, h, n, new, k in json.loads(DATA.read_text())
    }
    out, total, (t1, u1), *_ = shifts()
    hits, nets, stats, parity = [], Counter(), Counter(), Counter()
    for num, (s0, s1, t0) in enumerate(out[::step]):
        found = index((s0, s1, t0, t1, u1), table)
        stats["torsions", len(found)] += 1
        for tor, rows, nums in found:
            if not len(rows):
                stats["no chiral charge"] += 1
                continue
            if anomaly(rows, nums) > 1e-3:
                stats["anomaly fails"] += 1
                continue
            seen = set()
            quarks = doublets(content(rows, nums, ZS[0]))
            parity[quarks % 2, abs(quarks)] += 1
            for zn, z in enumerate(ZS):
                c = {k: v for k, v in content(rows, nums, z).items() if v and k != (0, 0, 1, 0.0)}
                # a field and its conjugate appear with opposite numbers: keep one of them
                key = tuple(sorted(c.items()))
                if key in seen:
                    continue
                seen.add(key)
                net = read(c)
                nets[str(net)] += 1
                if net[0] == "families" and net[1]:
                    hits.append(
                        {
                            "shift": num * step,
                            "torsion": tor,
                            "z": zn,
                            "families": net[1],
                            "s0": list(s0),
                            "s1": list(s1),
                            "t0": list(t0),
                        }
                    )
        if num % 100 == 0:
            print(num, dict(stats), nets.most_common(12), flush=True)
    json.dump(
        {
            "level_matched": total,
            "classes": len(out),
            "t1": list(t1),
            "u1": list(u1),
            "stats": {str(k): v for k, v in stats.items()},
            "net_quark_doublets": {str(k[1]): v for k, v in sorted(parity.items())},
            "nets": dict(nets.most_common()),
            "hits": hits,
        },
        open(path, "w"),
    )


def read(c):
    """('families', N) if the net content is N families, else ('other', net quark doublets).
    The input counts fields minus conjugates in any split between the two."""
    names = {
        (1, 0, 2, 1.0): "Q",
        (0, 1, 1, -4.0): "u",
        (0, 1, 1, 2.0): "d",
        (0, 0, 2, -3.0): "L",
        (0, 0, 1, 6.0): "e",
    }
    net = Counter()
    for (p, q, w, y), v in c.items():
        net[p, q, w, y] += v
        net[q, p, w, -y + 0.0] -= v
    ns = [net.pop(k, 0) // 2 for k in names]
    for p, q, w, y in names:
        net.pop((q, p, w, -y), 0)
    if not any(net.values()) and len(set(ns)) == 1:
        return "families", ns[0]
    return "other", doublets(c)


def doublets(c):
    """Net number of quark doublets; a field and its conjugate are both in the list."""
    n = sum(v for (p, q, w, _), v in c.items() if (p, q, w) == (1, 0, 2))
    n -= sum(v for (p, q, w, _), v in c.items() if (p, q, w) == (0, 1, 2))
    return int(n) // 2


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 1)

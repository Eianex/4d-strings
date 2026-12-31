"""build-nine3: why three families, and what is left when the same line breaks the visible E6.

Uses build_e6cube (E6 vectors as Dynkin labels). V = (0, x, 0)/3 fixed, x = r - 3 w.
Line W = (t, y, z)/3 in plane 1; the classes of t, y, z in E6*/E6 are equal.
"""

from __future__ import annotations

import itertools
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Fr

import numpy as np
from build_e6cube import CI3, CLS, N3, ROOTS, WT, C, anomaly_ok, dot9, level, near, reduce, twisted
from scipy.optimize import linprog

ZERO = np.zeros(6, int)
R0 = ROOTS[0]
X = next(R0 - 3 * u for u in WT[(CLS == 1) & (N3 == 4)] if int(dot9(R0, u)) == 3)


def law():
    """The three by hand: E6 / 3 E6* is a space of 243 vectors with a length modulo 3."""
    keep = (CLS == 0) & (N3 <= 18)
    seen = {}
    for v, n in sorted(zip(map(tuple, WT[keep]), N3[keep], strict=True), key=lambda a: a[1]):
        key = tuple(int(dot9(np.array(v), w)) // 3 % 3 for w in np.eye(6, dtype=int))
        # v.w modulo 3 for every weight w fixes v modulo 3 E6
        seen.setdefault(key, (v, n // 3))
    rad = defaultdict(list)
    for v, n in seen.values():
        rad[tuple((np.array(v) @ CI3 @ C // 3) % 3)].append(n)  # products with roots: modulo 3 E6*
    print(
        "classes modulo 3 E6*:",
        len(rad),
        " shortest square -> classes:",
        dict(Counter(min(v) for v in rad.values())),
    )
    print("roots per class of square 2:", len(ROOTS) / sum(min(v) == 2 for v in rad.values()))
    perp = [
        k
        for k, v in rad.items()
        if np.dot(k, np.array(R0) @ CI3 // 3) % 3 == 0 and min(v) in (0, 6)
    ]
    n = len(perp)
    print(
        "vectors of zero length orthogonal to the root:",
        n,
        " exceptions 3 x 3 x that =",
        9 * n,
        "of which one third with nine:",
        3 * n,
    )
    level_v = 2 * 81 * 72 + 90 * 90
    print(
        "shifts V with the first E6 whole, modulo 3 E6*:",
        level_v,
        " with nine 27:",
        144,
        "x 2/3 of the lifts",
    )


def cosets(cls):
    """Short representatives of all 729 elements of the E6* class cls modulo 3 E6."""
    base = ZERO if cls == 0 else WT[(CLS == cls) & (N3 == 4)][0]
    return [reduce(base + np.array(g) @ C) for g in itertools.product(range(3), repeat=6)]


def kept_by(a, b):
    return int(dot9(np.array(a), np.array(b))) % 9 == 0


def hist(v):
    return tuple(sorted(Counter((c, n) for c, n, _ in near(v)).items()))


def fields(w):
    """{(3 x labels): number}, split as untwisted, n = 0, n = 1, n = 2."""
    v = [ZERO, X, ZERO]
    parts = [Counter() for _ in range(4)]
    for k in range(3):
        for r in ROOTS:
            if kept_by(r, w[k]) and int(dot9(r, v[k])) % 9 == 3:
                p = [(0,) * 6] * 3
                p[k] = tuple(map(int, 3 * r))
                parts[0][tuple(p)] += 3
    for n in range(3):
        s = [v[k] + n * np.array(w[k]) for k in range(3)]
        assert level(s)
        for p, m in twisted(s):
            parts[1 + n][p] += 3 * m
    return parts


def components(roots):
    roots, out = [tuple(r) for r in roots], []
    while roots:
        comp, i = [roots.pop()], 0
        while i < len(comp):
            hit = [q for q in roots if int(dot9(np.array(q), np.array(comp[i])))]
            roots = [q for q in roots if q not in hit]
            comp, i = comp + hit, i + 1
        out.append(comp)
    return sorted(out, key=len, reverse=True)


NAME = {
    (6, 72): "E6",
    (5, 40): "SO10",
    (5, 30): "SU6",
    (4, 24): "SO8",
    (4, 20): "SU5",
    (3, 12): "SU4",
    (2, 6): "SU3",
    (1, 2): "SU2",
}


def groups(w):
    """[(slot, name, roots)] of the unbroken simple factors."""
    out = []
    for k, v in enumerate((ZERO, X, ZERO)):
        kept = [r for r in ROOTS if kept_by(r, v) and kept_by(r, w[k])]
        for c in components(kept):
            rank = int(np.linalg.matrix_rank(np.array(c)))
            out.append((k, NAME[rank, len(c)], c))
    return out


def beta(f, k, comp):
    rank = int(np.linalg.matrix_rank(np.array(comp)))
    h = np.array(comp[0])
    t = sum(m * Fr(int(dot9(np.array(q[k]), h)), 9) ** 2 for q, m in f.items()) / 4
    return 3 * Fr(len(comp), rank) - t


GI = np.linalg.inv(C)
FAMILY = {
    ("3", 2, Fr(1, 6)): 1,
    ("3b", 1, Fr(-2, 3)): 1,
    ("3b", 1, Fr(1, 3)): 2,
    ("3", 1, Fr(-1, 3)): 1,
    ("1", 2, Fr(-1, 2)): 2,
    ("1", 2, Fr(1, 2)): 1,
    ("1", 1, Fr(1)): 1,
    ("1", 1, Fr(0)): 2,
}
TABLE = {
    ("3", 2, Fr(1, 6)): "Q",
    ("3b", 1, Fr(-2, 3)): "u",
    ("3b", 1, Fr(1, 3)): "d",
    ("1", 2, Fr(-1, 2)): "L",
    ("1", 1, Fr(1)): "e",
    ("3b", 2, Fr(-1, 6)): "Q*",
    ("3", 1, Fr(2, 3)): "u*",
    ("3", 1, Fr(-1, 3)): "d*",
    ("1", 2, Fr(1, 2)): "L*",
    ("1", 1, Fr(-1)): "e*",
    ("1", 1, Fr(0)): "N",
}


def ip(a, b):
    return a @ GI @ b


def embeddings(kept):
    """Our forces with the usual hypercharge inside the kept part of the first E6.

    One colour pair (both orders) and one weak root per simple factor: the kept Weyl group
    moves any other choice onto these. Yields (two colour roots, weak root, 6 x hypercharge)."""
    for comp in components(kept):
        a = np.array(comp[0])
        partner = [np.array(r) for r in comp if round(ip(a, np.array(r))) == -1]
        for a1, b1 in [(a, partner[0]), (partner[0], a)] if partner else []:
            rest = [r for r in kept if abs(ip(r, a1)) + abs(ip(r, b1)) < 1e-9]
            two = components([r for r in ROOTS if abs(ip(r, a1)) + abs(ip(r, b1)) < 1e-9])
            for wk in [np.array(c[0]) for c in components(rest)]:
                lft, rgt = two if tuple(wk) in two[0] else two[::-1]
                sums = [
                    [
                        np.array(q) + np.array(u)
                        for q in side
                        for u in side
                        if round(ip(np.array(q), np.array(u))) == 1
                    ]
                    for side in (lft, rgt)
                ]
                left = {tuple(q) for q in sums[0] if abs(ip(q, wk)) < 1e-9}
                for yl, yr in itertools.product(left, {tuple(q) for q in sums[1]}):
                    # each sum is 3 x a weight of SU(3); y = weight/2 + weight
                    yield a1, b1, wk, np.array(yl) + 2 * np.array(yr)


def content(f, emb):
    """Multiplets under our forces, from highest weights of the first slot."""
    a, b, wk, y6 = emb
    m = GI @ np.array([a, b, wk, y6]).T / 3
    out = Counter()
    for (x, y, w, h), n in zip(np.array([p[0] for p in f]) @ m, f.values(), strict=True):
        x, y, w = round(x), round(y), round(w)
        if min(x, y, w) < 0:
            continue
        col = {(0, 0): "1", (1, 0): "3", (0, 1): "3b"}.get((x, y), "other")
        out[col, w + 1, Fr(h / 6).limit_denominator(36)] += n
    return out


def distinct_embeddings(t):
    """One embedding per different reading of the states that a line with first part t can give."""
    whole = {(p, (0,) * 6, (0,) * 6): 1 for c, n, p in near(ZERO) if c == 2 and n == 36}
    if not any((3 * WT[CLS == 2] == np.array(p[0])).all(axis=1).any() for p in whole):
        raise ValueError
    sites = [np.array([[*p, n * k] for _, n, p in near(k * t)]) for k in (1, 2)]
    allp = np.concatenate(sites)
    kept = [r for r in ROOTS if kept_by(r, t)]
    out = {}
    for e in embeddings(kept):
        m = GI @ np.array(e).T / 3
        q = np.rint(np.array([p[0] for p in whole]) @ m * 6).astype(int)
        # Q = highest weights (1, 0, 1) with 6 Y = 1, in units of 1/6
        top = ((q[:, 0] == 6) & (q[:, 1] == 0) & (q[:, 2] == 6)).nonzero()[0]
        if len(top) != 1 or q[top[0], 3] != 6:
            continue
        c = content(whole, e)
        if any(c[k] != n for k, n in FAMILY.items()):
            continue
        r = np.column_stack([np.rint(allp[:, :6] @ m * 18).astype(int), allp[:, 6]])
        out.setdefault(np.unique(r, axis=0, return_counts=True)[0].tobytes(), e)
    return list(out.values())


def nice(c):
    out = Counter()
    for k, n in c.items():
        out[TABLE.get(k, "loose charge")] += n
    return {
        k: int(out[k])
        for k in ("Q", "Q*", "u", "u*", "d", "d*", "L", "L*", "e", "e*", "loose charge")
    }


def flat(f, emb, shield=()):
    """Neutral fields that can be on together with D = 0 for every commuting charge.

    shield: roots (slot, root) of a hidden force that must stay whole."""
    a, b, wk, y6 = emb
    m = GI @ np.array([a, b, wk, y6]).T
    ps = [
        p
        for p in f
        if not np.any(np.abs(np.array(p[0]) @ m) > 1e-9)
        and not any(int(dot9(np.array(p[k]), r)) for k, r in shield)
    ]
    q = np.array([np.concatenate(p) for p in ps], float) / 3
    tr = sum(n * np.concatenate(p) for p, n in f.items()) / 3
    if np.abs(tr).max() > 1e-9:  # anomalous U(1): its own D term is met by the dilaton
        big = np.kron(np.eye(3), GI)
        q = q - np.outer(q @ big @ tr, tr) / (tr @ big @ tr)
    own = list(range(len(ps)))
    if not own:
        return []
    # sizes v >= 0 with D = 0; s_i <= v_i, s_i <= 1, largest sum: every field that can be on is on
    n, k = len(ps), len(own)
    pick = np.zeros((k, n + k))
    for j, i in enumerate(own):
        pick[j, i], pick[j, n + j] = -1, 1
    res = linprog(
        np.r_[np.zeros(n), -np.ones(k)],
        A_ub=pick,
        b_ub=np.zeros(k),
        A_eq=np.c_[q.T, np.zeros((q.shape[1], k))],
        b_eq=np.zeros(q.shape[1]),
        bounds=[(0, None)] * n + [(0, 1)] * k,
        method="highs",
    )
    return [ps[i] for j, i in enumerate(own) if res.x[n + j] > 1e-6]


def left_over(w, on):
    """Roots of the kept group that no switched-on field feels: slot one and hidden."""
    v = (ZERO, X, ZERO)
    out = []
    for k in range(3):
        kept = [
            r
            for r in ROOTS
            if kept_by(r, w[k])
            and kept_by(r, v[k])
            and not any(int(dot9(np.array(p[k]), r)) for p in on)
        ]
        out.append(
            [
                NAME.get((int(np.linalg.matrix_rank(np.array(c))), len(c)), len(c))
                for c in components(kept)
            ]
        )
    return out


def parity(f, emb, on):
    """A sign on the charge lattice: + on every field that is on, - on Q, u, e. Exists?"""
    rows = [np.concatenate(p) for p in f]
    basis = []  # integer row reduction (Hermite form) of the charge lattice
    mat = [list(map(int, r)) for r in rows]
    col = 0
    while mat and col < 18:
        while sum(r[col] != 0 for r in mat) > 1:
            mat.sort(key=lambda r: (r[col] == 0, abs(r[col])))
            piv = mat[0]
            mat = [piv] + [
                [a - (r[col] // piv[col]) * b for a, b in zip(r, piv, strict=True)] for r in mat[1:]
            ]
        mat.sort(key=lambda r: r[col] == 0)
        if mat[0][col]:
            basis.append((col, mat.pop(0)))
        mat = [r for r in mat if any(r)]
        col += 1

    def bits(p):
        r, out = list(map(int, np.concatenate(p))), []
        for c, b in basis:
            q, rem = divmod(r[c], b[c])
            assert rem == 0
            r = [x - q * y for x, y in zip(r, b, strict=True)]
            out.append(q % 2)
        return out

    odd = [
        p
        for p in f
        if content({p: 1}, emb)
        and next(iter(content({p: 1}, emb)))
        in (("3", 2, Fr(1, 6)), ("3b", 1, Fr(-2, 3)), ("1", 1, Fr(1)))
    ]
    eqs = [[*bits(p), 0] for p in on] + [[*bits(p), 1] for p in odd]
    row = 0
    for c in range(len(basis)):
        piv = next((i for i in range(row, len(eqs)) if eqs[i][c]), None)
        if piv is None:
            continue
        eqs[row], eqs[piv] = eqs[piv], eqs[row]
        for i in range(len(eqs)):
            if i != row and eqs[i][c]:
                eqs[i] = [a ^ b for a, b in zip(eqs[i], eqs[row], strict=True)]
        row += 1
    return not any(e[-1] and not any(e[:-1]) for e in eqs)


def up_order(parts, emb, on, most=4):
    """Fewest switched-on fields s in Q u H s^k allowed by all charges, by plane 1 and by the count
    of turned fields. The sharper rule of plane rotations is not applied: a lower bound."""
    where = defaultdict(set)
    for j, part in enumerate(parts):
        for p in part:
            where[p].add((0, 0) if j == 0 else (1, j - 1))
    kinds = defaultdict(list)
    a, b, wk, y6 = emb
    m = GI @ np.array([a, b, wk, y6]).T / 3
    for p in where:
        x, y, w, h = np.rint(np.array(p[0]) @ m).astype(int)
        kinds[x, y, w, h].append(p)
    q = kinds[1, 0, 1, 1]
    u = kinds[-1, 0, 0, -4]
    hu = kinds[0, 0, -1, 3]
    steps = [(np.concatenate(p), g) for p in on for g in where[p]]
    have = {}
    for x, y, z in itertools.product(q, u, hu):
        for i, j, k in itertools.product(where[x], where[y], where[z]):
            tw, n1 = sum(g[0] for g in (i, j, k)), sum(g[1] for g in (i, j, k))
            have[
                (
                    *map(int, np.concatenate(x) + np.concatenate(y) + np.concatenate(z)),
                    tw % 3,
                    n1 % 3,
                )
            ] = 1
    half = [{(0,) * 20}]
    for _ in range((most + 1) // 2):
        half.append(
            {
                (*(np.array(c[:18]) + p).tolist(), (c[18] + g[0]) % 3, (c[19] + g[1]) % 3)
                for c in half[-1]
                for p, g in steps
            }
        )
    for k in range(most + 1):
        a1, b1 = k // 2, k - k // 2
        first = {
            (
                *(np.array(h[:18]) + np.array(c[:18])).tolist(),
                (h[18] + c[18]) % 3,
                (h[19] + c[19]) % 3,
            )
            for h in have
            for c in half[a1]
        }
        if any((*(-np.array(c[:18])).tolist(), -c[18] % 3, -c[19] % 3) in first for c in half[b1]):
            return k
    return None


def census():
    lists = {c: cosets(c) for c in range(3)}
    print("cosets per class", {c: len(v) for c, v in lists.items()})
    kinds = []
    for cls in (0, 1):
        ts, ys, zs = {}, {}, {}
        for t in lists[cls]:
            kept = tuple(
                sorted(
                    NAME[int(np.linalg.matrix_rank(np.array(c))), len(c)]
                    for c in components([r for r in ROOTS if kept_by(r, t)])
                )
            )
            sig = (int(t @ CI3 @ t) % 18, hist(t), hist(2 * t), kept)
            ts.setdefault(sig, [t, 0])[1] += 1
            zs = ts
            if int(dot9(X, t)) % 9 == 0:
                k2 = sum(kept_by(r, X) and kept_by(r, t) for r in ROOTS)
                s2 = (sig[0], hist(X + t), hist(X + 2 * t), k2)
                ys.setdefault(s2, [t, 0])[1] += 1
        print("class", cls, "kinds of t or z:", len(ts), " of y:", len(ys))
        for (st, (t, nt)), (sy, (y, ny)), (sz, (z, nz)) in itertools.product(
            ts.items(), ys.items(), zs.items()
        ):
            if (st[0] + sy[0] + sz[0]) % 18 == 0:
                kinds.append((st[3], [t, y, z], nt * ny * nz))
    return kinds


def second_line(w):
    """Add W' = (t', 0, 0)/3 in plane 3, the only kind of t' that keeps the levels: SU(3)^3."""
    t2 = next(
        np.array(v)
        for v in cosets(0)
        if (v @ CI3 @ v) % 18 == 0 and any(v) and sum(kept_by(r, v) for r in ROOTS) == 18
    )
    kept = [r for r in ROOTS if kept_by(r, t2)]
    total = [Counter() for _ in range(3)]
    for m in range(3):
        for n in range(3):
            s = [np.array(a) + n * np.array(b) for a, b in zip((ZERO, X, ZERO), w, strict=True)]
            s[0] = s[0] + m * t2
            assert level(s)
            for p, k in twisted(s):
                total[m][p] += k
    for e in distinct_embeddings(t2)[:1]:
        for m in range(3):
            r = nice(content(total[m], e))
            print("    point", m, "of plane 3:", {k: v for k, v in r.items() if v})
    print("    visible roots kept:", len(kept))


def rest():
    """Hidden forces and order of the up masses, for lines that leave the first E6 whole."""
    zero = cosets(0)
    kinds = {}
    for y, z in itertools.product(zero[:243], zero[:81]):
        w = [ZERO, y, z]
        if not all(level([ZERO, X + n * y, n * z]) for n in (1, 2)):
            continue
        sig = (hist(X + y), hist(X + 2 * y), hist(z), hist(2 * z))
        kinds.setdefault(sig, w)
    e = distinct_embeddings(ZERO)[0]
    seen = Counter()
    first = None
    for w in kinds.values():
        parts = fields(w)
        full = sum(parts, Counter())
        r = nice(content(full, e))
        if (r["Q"], r["Q*"]) != (3, 0):
            continue
        first = first or w
        text = []
        for k, g, comp in groups(w):
            if not k:
                continue
            both = sum(
                n
                for p, n in full.items()
                if any(p[0]) and any(int(dot9(np.array(p[k]), np.array(q))) for q in comp)
            )
            text.append(f"{g} b={beta(full, k, comp)} with ours {both}")
        neutral = [p for p in full if not any(p[0])]
        on = [p for p in flat(full, e) if not any(p[0])]
        seen[
            "; ".join(text),
            f"up mass, any neutral fields >= {up_order(parts, e, neutral, 3)}",
            f"with D = 0 >= {up_order(parts, e, on, 3)}",
            "parity" if parity(full, e, on) else "no parity",
        ] += 1
    print("== first E6 whole, three families: hidden forces")
    for k, n in seen.items():
        print("    ", *k, "| kinds", n)
    print("== second line in plane 3 on top of W", [[int(i) for i in v] for v in first])
    second_line(first)


def loose_kind(c):
    """Do the states of fractional charge come in pairs under our forces?"""
    flip = {"3": "3b", "3b": "3", "1": "1"}
    odd = {k: n for k, n in c.items() if k not in TABLE}
    pairs = all(odd.get((flip[k[0]], k[1], -k[2]), 0) == n for k, n in odd.items() if k[0] in flip)
    return "loose charges in pairs" if pairs else "loose charges unpaired"


def main():
    law()
    kinds = census()
    print("kinds of line W = (t, y, z):", len(kinds), " choices:", sum(k[2] for k in kinds))
    table = defaultdict(list)
    for first, w, n in kinds:
        table[first].append((w, n))
    cache = {}
    for first, items in sorted(table.items()):
        rows, best = Counter(), []
        for w, _ in items:
            parts = fields(w)
            full = sum(parts, Counter())
            assert anomaly_ok(full, 1), w
            key = tuple(w[0])
            if key not in cache:
                cache[key] = distinct_embeddings(w[0])
            hid = [(k + 1, g, beta(full, k, c)) for k, g, c in groups(w) if k]
            seen = set()
            for e in cache[key]:
                c = content(full, e)
                mark = tuple(sorted(c.items(), key=str))
                if mark in seen:
                    continue
                seen.add(mark)
                r = nice(c)
                on = flat(full, e)
                left = left_over(w, on)
                ours = sorted(left[0], key=str) == ["SU2", "SU3"]
                net = tuple(r[k] - r[k + "*"] for k in ("Q", "u", "d", "L", "e"))
                rows[
                    net,
                    loose_kind(c) if r["loose charge"] else "whole charges",
                    "OUR FORCES" if ours else "ends in " + "+".join(map(str, left[0])),
                ] += 1
                if ours:
                    best.append((r, hid, w, e, full, parts, on))
        print("==", first, "| kinds of line", len(items), "| choices", sum(n for _, n in items))
        for k, n in rows.most_common(12):
            print("    net (Q,u,d,L,e)", *k, "| readings", n)
        for r, hid, w, e, full, parts, on in best:
            safe = []
            for k, g, comp in groups(w):
                if not k:
                    continue
                sub = flat(full, e, [(k, np.array(q)) for q in comp])
                if sorted(left_over(w, sub)[0], key=str) == ["SU2", "SU3"]:
                    sm = np.array(e).T
                    both = sum(
                        n
                        for p, n in full.items()
                        if any(int(dot9(np.array(p[k]), np.array(q))) for q in comp)
                        and np.any(np.abs(np.array(p[0]) @ GI @ sm) > 1e-9)
                    )
                    safe.append(
                        (
                            f"{g} b={beta(full, k, comp)} states with our charge {both}",
                            "parity" if parity(full, e, sub) else "no parity",
                            "up mass with fields on >=",
                            up_order(parts, e, sub),
                        )
                    )
            print(
                "   ",
                {k: v for k, v in r.items() if v},
                "| hidden",
                [f"{g[1]}:{g[2]}" for g in hid],
            )
            print(
                "        all on:",
                "parity" if parity(full, e, on) else "no parity",
                "| up mass with fields on >=",
                up_order(parts, e, on),
                "| W",
                [[int(i) for i in v] for v in w],
            )
            for x in safe:
                print("        whole:", *x)


if __name__ == "__main__":
    if "rest" in sys.argv:
        rest()
    else:
        main()

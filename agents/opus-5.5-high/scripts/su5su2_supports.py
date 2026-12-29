"""Search of supports of vevs in string 219 (torsion 24, 12).

A support is a set of components.  Necessary conditions, by selection rules, coefficients free:
D = 0 with the anomalous U(1); no slope of W with exactly one monomial; ranks 19 and 7 of the
5 x 5b and 10 x 10b masses; and one tuning that splits the doublet from the triplet: an irreducible
square block of the 5 x 5b matrix whose determinant has, at its lowest order, the 24 or its neutral
partner N8 (they always come together, as N8 + y A1 with y the hypercharge, so one number makes the
doublet massless and leaves the triplet massive).
The 24 (A1) is always on.  Run: python su5su2_supports.py ORDER MAXIMUM OUT.json [still]
"""

import itertools
import json
import sys

import numpy as np
import su5su2_orders as so
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components, maximum_bipartite_matching

FI = np.array([0, 10, 1, 0])  # minus the traces of (T3, X, A, B), over 24


def units():
    doublets = ["E1", "E2", "E3", "E4+", "E4-", "E5+", "E5-", "E6+", "E6-", "E7", "E8"]
    return [f + s for f in doublets for s in "ud"] + [f"N{i}" for i in range(1, 9)] + ["W1"]


def slopes(t, order):
    """{field: (masks of distinct monomials, masks without A1, N8, W1, whether each is bare)}.

    A1, N8 and W1 carry no charge.  Monomials that differ only by them are one group; a group is
    bare if one of its monomials has none of them.  One single A1 has no invariant."""
    a = t.names.index("A1")
    calm = {a, t.names.index("N8"), t.names.index("W1")}
    out = {}
    for x in t.v:
        if t.kind[x] not in "NEW":
            continue
        rows, groups = set(), {}
        for i in t.of(x):
            m = [int(j) for j in t.mono[i] if j >= 0]
            if len(m) > order or m.count(a) == 1:
                continue
            rows.add(tuple(j for j in m if j != a))
            rest = tuple(j for j in m if j not in calm)
            groups[rest] = groups.get(rest, False) or len(rest) == len(m)
        if rows:
            bits = [
                np.array([sum({1 << j for j in r}) for r in z], np.int64) for z in (rows, groups)
            ]
            out[x] = (*bits, np.array(list(groups.values())))
    return out


def quiet(s, groups, bare):
    """With N8 = W1 = 0: the groups with a term free of A1, N8 and W1 are none, or two or more."""
    keep = np.zeros(len(s), bool)
    for start in range(0, len(s), 500000):
        b = s[start : start + 500000]
        q = sum(((m & ~b) == 0).astype(np.int16) for m, k in zip(groups, bare, strict=True) if k)
        keep[start : start + 500000] = q != 1
    return keep


def solvable(s, masks, groups, bare, calm):
    """No single monomial; a single group must have no term free of A1, N8 and W1, and then both N8
    and W1 (bits in calm) are needed to cancel it."""
    keep = np.zeros(len(s), bool)
    for start in range(0, len(s), 500000):
        b = s[start : start + 500000]
        n = sum(((m & ~b) == 0).astype(np.int16) for m in masks)
        on = [(m & ~b) == 0 for m in groups]
        g = sum(z.astype(np.int16) for z in on)
        q = sum(z.astype(np.int16) for z, k in zip(on, bare, strict=True) if k)
        keep[start : start + 500000] = (n != 1) & ~((g == 1) & ((q == 1) | ((b & calm) != calm)))
    return keep


def dflat(charges):
    c = np.array(charges, float).T
    r = linprog(np.zeros(c.shape[1]), A_eq=c, b_eq=FI, bounds=(1e-2, None))
    return r.status == 0


def blocks(m):
    """(rank, irreducible square blocks) of a boolean matrix with more columns than rows."""
    r2c = maximum_bipartite_matching(csr_matrix(m.astype(int)), perm_type="column")
    rank = int((r2c >= 0).sum())
    if rank < len(m):
        return rank, []
    owner = {int(c): r for r, c in enumerate(r2c)}
    seen, stack = set(), [c for c in range(m.shape[1]) if c not in owner]
    while stack:
        c = stack.pop()
        for r in np.nonzero(m[:, c])[0]:
            if r not in seen:
                seen.add(int(r))
                stack.append(int(r2c[r]))
    rows = [r for r in range(len(m)) if r not in seen]
    if not rows:
        return rank, []
    n, lab = connected_components(
        csr_matrix(m[np.ix_(rows, r2c[rows])].astype(int)), connection="strong"
    )
    out = []
    for k in range(n):
        r = [rows[i] for i in range(len(rows)) if lab[i] == k]
        out.append((r, [int(r2c[i]) for i in r]))
    return rank, out


def rows_alive(mats, s, order):
    """Supports with at least one monomial in every row of the 10b x 10 and 5 x 5b matrices, and
    enough different columns: every 3b row and every pair of rows with the same field."""
    t, keep = mats.t, np.ones(len(s), bool)
    a1 = t.bit["A1"]
    for which, src in (("tq", mats.ten), ("PD", mats.five)):
        for r in mats.pick[which]:
            k = np.concatenate([x for (a, b), x in src.items() if r in (a, b)])
            masks = {int(m) & ~a1 for m, n in zip(t.mask[k], t.order[k], strict=True) if n <= order}
            masks = [m for m in masks if not any(h != m and h & m == h for h in masks)]
            some = np.zeros(len(s), bool)
            for m in masks:
                some |= (m & ~s) == 0
            keep &= some
            print("    row", r, len(masks), int(keep.sum()), flush=True)
    return keep


def order_table(mats, support, order):
    """Lowest order of every entry, and whether A1 or N8 are in one of its lowest monomials."""
    t = mats.t
    rows, cols = mats.pick["PD"], mats.pick["pd"]
    split = t.bit["A1"] | t.bit["N8"]
    low = np.full((len(rows), len(cols)), 99)
    both = np.zeros(low.shape, bool)
    for i, a in enumerate(rows):
        for j, b in enumerate(cols):
            k = mats.five[a, b]
            k = k[(t.mask[k] & ~support == 0) & (t.order[k] <= order)]
            if len(k):
                low[i, j] = t.order[k].min()
                both[i, j] = bool((t.mask[k[t.order[k] == low[i, j]]] & split).any())
    return low, both


def splitting(low, both, block):
    """(lowest order of the determinant, extra order of the first term that knows the 24)."""
    rows, cols = block
    if len(rows) > 6:
        return None
    best, know = 999, 999
    for p in itertools.permutations(cols):
        n = sum(int(low[r, c]) for r, c in zip(rows, p, strict=True))
        if n >= 99:
            continue
        best = min(best, n)
        if any(both[r, c] for r, c in zip(rows, p, strict=True)):
            know = min(know, n)
    return best, know - best


def main(order, biggest, path, still=False):
    """N8 and W1 are on in every support (off if `still`); `biggest` counts the other fields."""
    un = units()
    t = so.Terms(219, (24, 12), order, [*un, "A1"])
    mats = so.Matrices(t)
    neutral = (1 << un.index("N8")) | (1 << un.index("W1"))
    s = np.array([0 if still else neutral], np.int64)
    every = [s]
    top = np.zeros(1, np.int64)
    for _ in range(biggest):
        new, tops = [], []
        for i in range(len(un)):
            if un[i] in ("N8", "W1"):
                continue
            pick = s[top <= i]
            new.append(pick | (1 << i))
            tops.append(np.full(len(pick), i + 1))
        s, top = np.concatenate(new), np.concatenate(tops)
        every.append(s)
    s = np.concatenate(every[1:])
    print(len(s), "supports", flush=True)
    # E7 (N8 + W1) E8 changes the sign of N8 between the slopes of E7 and E8: not both on
    e7, e8 = (sum(1 << un.index(x + c) for c in "ud") for x in ("E7", "E8"))
    if not still:
        s = s[((s & e7) == 0) | ((s & e8) == 0)]
    # D = 0 needs both signs of T3
    up = sum(1 << i for i, x in enumerate(un) if x[-1] == "u")
    down = sum(1 << i for i, x in enumerate(un) if x[-1] == "d")
    s = s[((s & up) > 0) & ((s & down) > 0)]
    for x, z in sorted(slopes(t, order).items(), key=lambda z: len(z[1][0])):
        s = s[quiet(s, *z[1:]) if still else solvable(s, *z, neutral)]
        print("  after the slope of", x, len(z[0]), "monomials:", len(s), flush=True)
    s = s[rows_alive(mats, s, order)]
    print("  no empty row in the mass matrices:", len(s), flush=True)
    rng = np.random.default_rng(1)
    rows, stat = [], {"slopes": len(s), "ranks": 0, "D": 0, "one tuning": 0, "split": 0}
    a1 = t.bit["A1"]
    for count, b in enumerate(s):
        if count % 20000 == 0:
            print("   ", count, stat, flush=True)
        real = int(b) | a1  # units are the first names of the table, in the same order
        if mats.rank("ten", real, order, rng)[0] < 7:
            continue
        low, both = order_table(mats, real, order)
        rank, sq = blocks(low < 99)
        if rank < 19:
            continue
        stat["ranks"] += 1
        on = [x for i, x in enumerate(un) if b >> i & 1]
        if not dflat([t.v[x][11:] for x in on]):
            continue
        stat["D"] += 1
        stat["one tuning"] += bool(sq)
        for q in sq:
            z = splitting(low, both, q)
            if z and (still or z[1] == 0) and z[1] < 9:
                stat["split"] += 1
                names = [mats.pick["PD"][r] for r in q[0]], [mats.pick["pd"][c] for c in q[1]]
                rows.append({"on": on, "block": names, "order of the determinant": z[0]})
    print(stat)
    rows.sort(key=lambda r: (r["order of the determinant"] / len(r["block"][0]), len(r["on"])))
    for r in rows[:30]:
        print(r)
    with open(path, "w") as f:
        json.dump({"order": order, "biggest": biggest, "stat": stat, "rows": rows[:3000]}, f)


if __name__ == "__main__":
    main(int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], "still" in sys.argv)

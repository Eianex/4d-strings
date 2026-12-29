# ruff: noqa: E501, E741
r"""CORE-7, third part: every chiral field of a string of core_families_h, state by state, read under the Standard Model  (R10820-R10839).

The states come from the lattice of core_families and the stored right movers (sixth_susy_engine.RIGHT); cubic terms by momentum conservation.
"""
from collections import Counter

import numpy as np
from core_families import (
    TOL,
    YY,
    ZERO,
    Net,
    commute,
    comps,
    exact,
    group,
    name,
    readings,
    right,
    whole,
)
from core_families_h import common, e6_elements, element, even, torsion
from sixth_susy_engine import FLOW, RIGHT, ST, cubics

R = right()[0]


def build(k1, k2, x, t):
    U = np.array([element(k1), element(k2), e6_elements()[x]])
    U = even(U)
    return Net(torsion(np.array([YY, YY, ZERO]), U, t), U).net(R)


def chirals(S):
    V2 = S.V2 - ST.x @ ST.x - ST.s @ ST.s
    out, seen = [], {}
    for a in range(6):
        for c, k, r, b, en, ph in RIGHT[a]:
            h = (r + FLOW)[1:]
            if b or r[0] < 0 or abs(en) > TOL or a == 0 and h.sum() > 2.9:
                continue
            if (a, c) not in seen:
                seen[a, c] = S.points(a, c, 2)
            p = seen[a, c]
            z = p @ S.v + ph - a * V2 / 2
            out += [(a, y, k, h) for y in p[whole(z)]]
    n = Counter()
    for _a, p, _, _ in out:
        n[tuple(np.round(36 * p).astype(int))] += 1
        n[tuple(np.round(-36 * p).astype(int))] -= 1
    m = Counter()
    for p, k in zip(S.P, S.n, strict=False):
        m[tuple(np.round(36 * p).astype(int))] += int(k)
    n, m = ({x: y for x, y in z.items() if y} for z in (n, m))
    assert n == m or n == {x: -y for x, y in m.items()}, "states and index disagree"
    return out


def sm_labels(P, A, B, W):
    d1, d2 = sum(np.round(P @ x.T) for x in A).T.astype(int)
    return [tuple(map(int, z)) for z in zip(d1, d2, sum(np.round(P @ y) for y in B).astype(int), np.round(P @ W).astype(int), strict=False)]


def irreps(labels):
    """Standard Model irreducible representations of a list of weights: {(d1, d2, t, 6Y): multiplicity} by top weight."""
    m, out = Counter(labels), {}
    for (l1, l2, t, w) in [k for k in m if min(k[:3]) >= 0]:
        tot = 0
        for (x, y, s) in ((l1, l2, 1), (l1 + 2, l2 - 1, -1), (l1 - 1, l2 + 2, -1), (l1 + 3, l2, 1), (l1, l2 + 3, 1), (l1 + 2, l2 + 2, -1)):
            for tt, s2 in ((t, 1), (t + 2, -1)):
                tot += s * s2 * m.get((x, y, tt, w + round((2 * (x - l1) + y - l2) / 3 + (tt - t) / 2)), 0)
        if tot:
            out[l1, l2, t, round(6 * (w - (2 * l1 + l2) / 3 - t / 2))] = tot
    return out


NAMES = {(0, 1, 1, 1): "Q", (1, 0, 1, -1): "Qb", (1, 0, 0, -4): "u", (0, 1, 0, 4): "ub", (1, 0, 0, 2): "d", (0, 1, 0, -2): "db", (0, 0, 1, -3): "L", (0, 0, 1, 3): "Lb", (0, 0, 0, 6): "e", (0, 0, 0, -6): "eb", (0, 0, 0, 0): "1", (1, 1, 0, 0): "8", (0, 0, 2, 0): "3w"}
nice = lambda d: {NAMES.get(k, str(k)): v for k, v in sorted(d.items(), key=lambda z: NAMES.get(z[0], "~"))}   # noqa: E731


def report(args, reading=0):
    """The string with h = args, in the reading of core-bridge (colour and weak force = what g leaves in both blocks)."""
    S = build(*args)
    S.fac = comps(S.roots())
    print("string h =", args, "| group", [name(c) for c in S.fac], f"| anomaly {S.anomaly():.0e}")
    print("    left lattice L':", group(S.points(0, 0, 2)))
    ch = chirals(S)
    P = np.array([p for _, p, _, _ in ch])
    r = readings(S, choices=[common()[reading]])
    for l, c in r.items():
        print("    ", l, dict(c))
    key = next((l[0], l[1], l[2], x) for l, c in r.items() for x in c)
    A, B, W = S.examples[key]
    print("    chiral fields", len(ch), "| states and index agree | exactly these families and nothing else net:", exact(S, key))
    where = lambda v: [name(c) + f"#{i}" for i, c in enumerate(S.fac) if abs(c @ v).max() > .5]   # noqa: E731
    print("    colour in", [where(a[0]) for a in A], "weak in", [where(b) for b in B], "| W^2 by block", [round(float(W[i:i + 8] @ W[i:i + 8]), 3) for i in (0, 8, 16)], "W touches", where(W))
    lab = sm_labels(P, A, B, W)
    print("    all:", nice(irreps(lab)))
    for a in range(6):
        for m in sorted({tuple(np.round(c[3], 3).tolist()) for c in ch if c[0] == a}) if a == 0 else [None]:
            d = [y for y, c in zip(lab, ch, strict=False) if c[0] == a and (m is None or tuple(np.round(c[3], 3).tolist()) == m)]
            if d:
                print("    sector", a, m or "", nice(irreps(d)))
    # where the net quark doublets come from: full representation of every (3, 2) weight
    rep = Counter()
    for (a, p, _, _h), y in zip(ch, lab, strict=False):
        for s, t in (("Q", (0, 1, 1, 1)), ("Qb", (1, 0, 1, 1))):
            if y == t:
                rep[s, a, dims(S, p)] += 1
    print("    top weights of Q and Qb by sector and representation", {str(k): v for k, v in sorted(rep.items())})
    # charges that stay when only the diagonal colour and weak force remain: net number of each field, by sector and hidden weight
    M = np.concatenate([*A, np.array(B)])
    Hp = P - (P @ np.linalg.pinv(M)) @ M
    H = commute(S.roots(), *M)
    print("    commuting group:", [name(c) for c in comps(H)] if len(H) else [], "x U(1), rank", 24 - 2 - 6)
    cu = cubics(ch)
    print("    cubic terms by sector", dict(Counter("".join(str(ch[i][0]) for i in t) for t in cu)))
    return S, ch, lab, (A, B, W), Hp


def top(y):
    """Name key of a weight that is the top of Q; other weights: (0, 0, 0, 0)."""
    return (0, 1, 1, 1) if y == (0, 1, 1, 1) else (0, 0, 0, 0)


def locks(P, lab, A, B, W):
    """Can light fields join the two copies of a force into their diagonal?  Counts of states neutral under the Standard Model that are charged under one copy alone: (colour, weak)."""
    n = P[[y == (0, 0, 0, 0) for y in lab]]
    return tuple(int((np.abs(n @ X[0].T).reshape(len(n), X[0].shape[0]).max(1, initial=0) > .5).sum()) if len(X) > 1 else None for X in ([a for a in A], [b[None] for b in B]))


def dims(S, p):
    """Squared length of p in each factor (which fundamental it belongs to), and the U(1) part."""
    v = [round(float((q := np.linalg.pinv(c) @ (c @ p)) @ q), 2) for c in S.fac]
    return tuple(f"{name(c)}:{x}" for c, x in zip(S.fac, v, strict=False) if x > .01)


if __name__ == "__main__":
    X = list(e6_elements())
    for k1, k2, t in (((0, 6, 0), (3, 3, 0), 0), ((0, 0, 6), (3, 0, 3), 0)):
        for i in (0, 1):
            try:
                report((k1, k2, X[6], t), i)
            except StopIteration:
                print("reading", i, "has no W of norm 4")

# ruff: noqa: E501
"""Standard Model reading of the models with only SU(3) factors (task a2-11-build).

Colour = one SU(3) factor, weak SU(2) inside another, hypercharge = a Cartan element given by the three
values on the fundamental of every factor (weak factor: (t, t, -2t); colour: 0; the rest multiples of
1/3 or 1/6, traceless).  For every choice the net chiral content under SU(3)c x SU(2) x U(1)_Y is counted
(left-handed fermions minus conjugates); a hit is N families of Q, u, d, L, e and nothing else chiral.
Levels: k_Y = 2 sum_i k_i tr(Y_i^2) (5/3 for SU(5) at level 1).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE STORE.pkl [6]   (6: steps of 1/6)
"""

import itertools
import pickle
import sys
from collections import Counter
from fractions import Fraction as Fr

import a2_11_read as rd


def content(f):
    """[(labels per factor, number)] of all left-handed fermions, and the levels."""
    r = rd.Reader(pickle.loads(open(f, "rb").read()))
    assert all(len(c) == 2 for c, _ in r.factors) and not r.u1
    tot = Counter()
    for st in r.left.values():
        c = Counter()
        for (ch, _), k in st.items():
            c[ch] += k
        for (w, _), k in r.decompose(c).items():
            tot[tuple((w[2 * i], w[2 * i + 1]) for i in range(len(r.factors)))] += k
    return tot, [lev for _, lev in r.factors], r.name()


def weights(lab):
    """Weights of an SU(3) representation as exponents (n1, n2, n3) of the fundamental weights."""
    a, b = lab
    return {tuple(k): m for k, m in _su3(a, b).items()}


def _su3(a, b):
    out = Counter()
    # Gelfand-Tsetlin patterns of the row (a + b, b, 0)
    for p, q in itertools.product(range(b, a + b + 1), range(0, b + 1)):
        for s in range(q, p + 1):
            out[(s, p + q - s, a + 2 * b - p - q)] += 1
    return out


def net(tot, col, weak, ys):
    """Net content {(colour label, SU(2) dimension, Y): number}; ys = values on each fundamental."""
    full = Counter()
    for labs, k in tot.items():
        rest = {Fr(0): 1}
        for i, lab in enumerate(labs):
            if i in (col, weak) or lab == (0, 0):
                continue
            new = Counter()
            for w, m in _su3(*lab).items():
                y = sum(n * v for n, v in zip(w, ys[i], strict=True))
                for y0, m0 in rest.items():
                    new[y0 + y] += m * m0
            rest = new
        # SU(3) -> SU(2) x U(1): highest weights in the first two entries
        wk = Counter()
        ws = _su3(*labs[weak])
        for (n1, n2, n3), m in ws.items():
            if n1 >= n2:
                wk[n1 - n2, (n1 + n2) * ys[weak][0] + n3 * ys[weak][2]] += m
        dims = Counter()
        for (d, y), m in wk.items():
            above = wk.get((d + 2, y), 0)
            if m - above:
                dims[d + 1, y] += m - above
        for (d, y), m in dims.items():
            for y0, m0 in rest.items():
                full[labs[col], d, y + y0] += k * m * m0
    out = {}
    for (c, d, y), n in full.items():
        x = n - full.get(((c[1], c[0]), d, -y), 0)
        if x > 0:
            out[c, d, y] = x
    return out


def standard(sign):
    """One family, colour triplet = (1, 0) or (0, 1), hypercharges as measured."""
    c, b = ((1, 0), (0, 1)) if sign > 0 else ((0, 1), (1, 0))
    return {(c, 2, Fr(1, 6)): 1, (b, 1, Fr(-2, 3)): 1, (b, 1, Fr(1, 3)): 1, ((0, 0), 2, Fr(-1, 2)): 1, ((0, 0), 1, Fr(1)): 1}


def main():
    tot, levels, name = content(sys.argv[1])
    den = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    print(name)
    n = len(levels)
    rng = range(-(2 * den // 3), 2 * den // 3 + 1)
    trip = [tuple(Fr(x, den) for x in t) for t in itertools.product(rng, repeat=3) if sum(t) == 0 and list(t) == sorted(t, reverse=True)]
    active = {i for labs in tot for i, lab in enumerate(labs) if lab not in ((0, 0), (1, 1))}
    hits = Counter()
    ex = {}
    for col, weak in itertools.permutations(sorted(active), 2):
        # net number of coloured doublets, blind to hypercharge
        zero = net(tot, col, weak, [(Fr(0),) * 3] * n)
        q = {k: v for k, v in zero.items() if k[1] == 2 and k[0] in ((1, 0), (0, 1))}
        print("colour", col, "weak in", weak, "levels", levels[col], levels[weak], "net without Y:", {str(k[:2]): v for k, v in zero.items()})
        if not q:
            continue
        others = [i for i in sorted(active) if i not in (col, weak)]
        for t in (Fr(1, 6), Fr(-1, 6), Fr(1, 3), Fr(-1, 3), Fr(1, 2), Fr(-1, 2), Fr(0)):
            for ch in itertools.product(trip, repeat=len(others)):
                ys = [(Fr(0),) * 3] * n
                ys[weak] = (t, t, -2 * t)
                for i, c in zip(others, ch, strict=True):
                    ys[i] = c
                if not quick(tot, col, weak, ys):
                    continue
                got = net(tot, col, weak, ys)
                for sign in (1, -1):
                    fam = standard(sign)
                    m = got.get(((1, 0) if sign > 0 else (0, 1), 2, Fr(1, 6)), 0)
                    left = {k: v for k, v in got.items() if v != m * fam.get(k, 0) and k != ((0, 0), 1, Fr(0))}
                    if m and not left and all(k in got for k in fam):
                        ky = 2 * sum(k * sum(x * x for x in y) for k, y in zip(levels, ys, strict=True))
                        key = (col, weak, m, str(levels[col]), str(levels[weak]), str(ky))
                        hits[key] += 1
                        ex.setdefault(key, [[str(x) for x in y] for y in ys])
    for k, v in sorted(hits.items()):
        print("HIT colour", k[0], "weak", k[1], "families", k[2], "levels (k3, k2, kY)", k[3:], "choices of Y", v, "example", ex[k])
    if not hits:
        print("no hypercharge with only complete families in this range")


def quick(tot, col, weak, ys):
    """Cheap filter: the coloured doublets must be net only at |Y| = 1/6."""
    c = Counter()
    for labs, k in tot.items():
        if labs[col] not in ((1, 0), (0, 1)) or labs[weak] == (0, 0) or sum(labs[weak]) != 1:
            continue
        s = 1 if labs[col] == (1, 0) else -1
        vals = {Fr(0): 1}
        for i, lab in enumerate(labs):
            if i in (col, weak) or lab == (0, 0):
                continue
            new = Counter()
            for w, m in _su3(*lab).items():
                y = sum(n * v for n, v in zip(w, ys[i], strict=True))
                for y0, m0 in vals.items():
                    new[y0 + y] += m * m0
            vals = new
        y0 = ys[weak][0] * (1 if labs[weak] == (1, 0) else -1)
        for y, m in vals.items():
            c[s * (y + y0)] += s * k * m
    c = {k: v for k, v in c.items() if v}
    return len(c) == 1 and abs(next(iter(c))) == Fr(1, 6)


if __name__ == "__main__":
    main()

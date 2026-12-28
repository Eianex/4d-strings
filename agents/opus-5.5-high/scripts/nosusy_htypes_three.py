# ruff: noqa: E501, E741
r"""Directions made of three classes, and the lines of the affine plane behind them  (task nosusy-htypes).

Lemma (checked here by exhaustion): one line from each of three classes, not through a common letter, covers 6 letters.  No monomial of W in these fields times at most one further field has every letter
1 mod 3 times, so a direction with D = 0 on them is flat to all orders.  With four classes three lines always meet and W = a b c x (x of the fourth class, through the same letter) is allowed by the letters.
Run: python FILE lemma | python FILE FLAT.json COEF.json OUT.json   (lowest slope over three classes for the SM strings whose slopes on one and two classes are not negative)
"""
import itertools
import json
import sys

import numpy as np
from nosusy_e6_engine import Left
from nosusy_htypes_flat import Mass, low, scalars
from nosusy_htypes_mass import table

PTS = list(itertools.product(range(3), repeat=2))
CLASSES = [[[PTS.index(((p0 + k * dx) % 3, (p1 + k * dy) % 3)) for k in range(3)] for p0, p1 in {0: [(0, 0), (0, 1), (0, 2)], 1: [(0, 0), (1, 0), (2, 0)]}[int(dx == 0)]] for dx, dy in ((1, 0), (1, 1), (1, 2), (0, 1))]
LINES = [np.isin(range(9), l).astype(int) for c in CLASSES for l in c]


def force(on):
    """Is there a monomial (exponents mod 3 of the fields that are on) x (nothing or one more field) with every letter 1 mod 3 times?"""
    out = []
    for e in itertools.product(range(3), repeat=len(on)):
        s = sum(x * LINES[i] for x, i in zip(e, on, strict=True))
        if (s % 3 == 1).all():
            out.append((e, None))
        out += [(e, k) for k in range(12) if ((s + LINES[k]) % 3 == 1).all()]
    return out


def lemma():
    for n in (1, 2, 3, 4):
        r = {}
        for cl in itertools.combinations(range(4), n):
            for t in itertools.product(range(3), repeat=n):
                on = [3 * c + k for c, k in zip(cl, t, strict=True)]
                cover = sum(LINES[i] for i in on)
                key = int(cover.max()), int((cover > 0).sum())
                r.setdefault(key, set()).add(bool(force(on)))
        print(n, "classes: (largest number of lines through a letter, letters covered) -> can W act?", r)


if __name__ == "__main__":
    if sys.argv[1] == "lemma":
        lemma()
        sys.exit()
    L, mass, out = Left("E6E6E6A2A2"), Mass(sys.argv[2]), []
    todo = [o for o in json.loads(open(sys.argv[1]).read()) if o["sm"] and o["all"] is not None and o["all"] < 0 and (o["two"] is None or o["two"][0] >= 0)]
    for o in todo:
        W, C, X, _ = scalars(L, tuple(o["V"]))
        T, m = table(X), np.zeros(len(W))
        for i in range(4):
            if (C == i).any():
                m[C == i] = mass(T, i, W[C == i])[0]
        r = [(low(m[C != i], W[C != i]) or (np.inf,))[0] for i in range(4)]
        out.append({"V": o["V"], "all": o["all"], "three": None if min(r) == np.inf else min(r)})
    print(len(todo), "strings; three classes not negative:", sum(x["three"] is None or x["three"] >= 0 for x in out))
    with open(sys.argv[3], "w") as f:
        json.dump(out, f)

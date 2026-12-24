"""Yukawa orders, twins, D-flatness of the three-family Z3 x Z6 models (task z3xz6-yukawas).

A model is NAME, torsion, lift. Fields and the exact rules G, S, R, P, N, NA come from
z3xz6_check_fields.py and z3xz6_check_orders.py (task z3xz6-check).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE MODE [ARGS]
  content       net content with the stored hypercharge for all choices of the stored rows
  tables KEY K  lowest orders, doublet by doublet, all neutral fields on (KEY like A6-0-0)
"""

import itertools
import json
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np
import z3xz6_check_content as ct
import z3xz6_check_fields as zf
import z3xz6_check_flat as fl
import z3xz6_check_orders as zo
import z3xz6_check_spectrum as z

DATA = Path(__file__).resolve().parents[1] / "data" / "z3xz6_yukawas.json"
MODELS = ("A6-0-0", "A6-1-2", "B10-1-0", "A35-1-0")


def load(key):
    """Flat object (fields, neutral ids, D-flat programs) of one model."""
    name, kap, lift = key.split("-")
    ct.CHOICE[name] = int(kap), int(lift)
    return fl.Flat(name)


def flip(w):
    return (-w[0], -w[1], -w[2], -w[3])


class Model:
    """Labels in the convention where Q is (l1, l2, 2T3, 6Y) = (0, 1, 1, 1) up to conjugation."""

    def __init__(self, key):
        self.key, self.x = key, load(key)
        self.f, self.s = self.x.f, self.x.s
        t = self.f.types()
        c = Counter({w: len(v) for w, v in t.items()})
        self.sg = 1 if c[0, 1, 1, 1] > c[1, 0, 1, -1] else -1
        self.t = t

    def ids(self, l1, l2, t3, y):
        """Copies with weight (l1, l2, t3, y) in the convention Q in 3bar of the stored labels."""
        w = (l1, l2, t3, y) if self.sg == 1 else (l2, l1, t3, -y)
        return self.t.get(w, [])

    def sets(self):
        i = self.ids
        return {
            "Q": i(0, 1, 1, 1), "Q-": i(0, 1, -1, 1), "u": i(0, -1, 0, -4), "d": i(0, -1, 0, 2),
            "D": i(0, 1, 0, -2), "Hu-": i(0, 0, -1, 3), "Hu+": i(0, 0, 1, 3),
            "L-": i(0, 0, -1, -3), "L+": i(0, 0, 1, -3), "e": i(0, 0, 0, 6), "E": i(0, 0, 0, -6),
            "u1": i(1, 0, 0, -4), "d2": i(-1, 1, 0, 2), "d1": i(1, 0, 0, 2), "u2": i(-1, 1, 0, -4),
            "U": i(0, 1, 0, 4), "Qb": i(0, -1, -1, -1), "Qb+": i(0, -1, 1, -1),
        }


def content():
    for name in ("A6", "B10", "A35"):
        for kap, lift in itertools.product(range(3), range(3)):
            ch, _ = z.build(name, kap, lift).spectrum()
            print(name, kap, lift, ct.net(ct.total(ct.table(name, ch, -0.5))), flush=True)


def table(m, search, *names):
    g = m.sets()
    out = {}
    for x in itertools.product(*(enumerate(g[n]) for n in names)):
        r = search.lowest(tuple(i for _, i in x))
        if r:
            out[tuple(k for k, _ in x)] = r
    return tuple(len(g[n]) for n in names), out


OPS = {
    "Q u Hu": ("Q", "u", "Hu-"), "Q d L": ("Q", "d", "L-"), "L L e": ("L+", "L-", "e"),
    "u d d": ("u1", "d2", "d"), "D d": ("D", "d"), "Hu L": ("Hu+", "L-"), "E e": ("E", "e"),
    "Q Q D": ("Q", "Q-", None), "D u e": ("D", "u", "e"),
}


def tables(key, k=3):
    t0, m = time.time(), Model(key)
    s = zo.Search(m.f, m.s, int(k))
    print(key, "neutral fields", len(m.s), {n: len(v) for n, v in m.sets().items()})
    res = {}
    for op, names in OPS.items():
        if None in names:
            continue
        shape, t = table(m, s, *names)
        print(op, shape, Counter(o for o, _ in t.values()), round(time.time() - t0), "s", flush=True)
        a = np.full(shape, -1)
        for i, (o, _) in t.items():
            a[i] = o
        res[op] = a.tolist()
        if len(shape) == 3:
            axis = {"Q u Hu": 2, "Q d L": 2, "L L e": 0, "u d d": 0, "D u e": 0}[op]
            for i in range(shape[axis]):
                print("  copy", i, "of", names[axis], np.take(a, i, axis).tolist())
        else:
            print(a)
    return res


if __name__ == "__main__":
    {"content": content, "tables": tables}[sys.argv[1]](*sys.argv[2:])

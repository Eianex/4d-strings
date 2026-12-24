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

HERE = Path(__file__).resolve().parents[1] / "data"
MODELS = ("A6-0-0", "A6-1-2", "A8-2-1", "B10-1-0", "A35-1-0")
_stored = z.stored


def stored(name):
    """z.stored, and A8 (case A) from the files of z3xz6-siblings."""
    if name != "A8":
        return _stored(name)
    a = json.loads((HERE / "z3xz6_sib_fields.json").read_text(encoding="utf8"))
    r = json.loads((HERE / "z3xz6_siblings.json").read_text(encoding="utf8"))["rows"]
    r = next(x for x in r if x["model"] == ["A8", 2, 1])
    return {
        "row": {
            **a["A8_t2_l1"]["definition"],
            "216 delta": None,
            "Y": r["Y"],
            "a, b, w": (np.array(r["co"]) / 2).tolist(),
        }
    }


z.stored = stored


def sharp(fields):
    """The current dbar X_i uses three roots, not the nine of S_i: the twist acts on E6 through its
    A2 x A2 x A2, one A2 for each plane, as the Coxeter element of that A2 = a shift; in that basis
    dbar X_i = E_a + E_b + E_-a-b. S_i is replaced by three roots of S_i that add up to zero, those
    of different planes orthogonal. The six choices are one orbit of the Weyl group kept by both
    twists, so the choice only names degenerate fields; `frames` checks it."""
    fields.s9 = fields.s
    tri = [
        [s[list(t)] for t in itertools.combinations(range(9), 3) if not s[list(t)].sum(0).any()]
        for s in fields.s
    ]
    good = [
        t
        for t in itertools.product(*tri)
        if not any((a @ z.C @ b.T).any() for a, b in itertools.combinations(t, 2))
    ]
    assert len(good) == 6
    fields.s = list(good[0])
    return good


def load(key, exact=True):
    """Flat object (fields, neutral ids, D-flat programs) of one model."""
    name, kap, lift = key.split("-")
    ct.CHOICE[name] = int(kap), int(lift)
    x = fl.Flat(name)
    if exact:
        sharp(x.f)
    return x


def frames():
    """Lifts of the right phi that commute with theta, up to conjugation, and orbits of triples."""
    from strings4d import niemeier_e6 as ne

    rt, one = z.roots(), np.eye(6)
    phi = np.array(z.data()["phi for Z3"])
    th = np.linalg.matrix_power(np.array(ne.weyl_class("C3C6C6").tolist(), int), 2)
    a = np.linalg.inv(one - th)  # translations kept by theta, modulo E6
    img = np.array(z.row_basis(np.round(np.vstack([a @ (one - phi), one]) * 3)), float) / 3
    cls = {}
    for c in itertools.product(range(3), repeat=6):
        t = np.array(c) @ a
        k = np.round((t @ np.linalg.inv(img)) % 1, 5) % 1
        cls.setdefault(tuple(k), t)
    good = 0
    for t in cls.values():
        good += all(
            np.abs((x := rt[(rt @ g == rt).all(1)] @ z.C @ t) - np.round(x)).max() < 1e-6
            for g in (phi, th @ phi, th @ th @ phi)
        )
    print(
        "|translations kept by theta|",
        round(1 / abs(np.linalg.det(a))),
        "| classes of lifts",
        len(cls),
        "| with no phase on kept momenta",
        good,
    )
    for lift in range(3):
        load(f"A6-0-{lift}", False)
        f = zf.Fields("A6")
        st = [frozenset(tuple(x) for s in t for x in (s // 3).tolist()) for t in sharp(f)]
        x = rt @ z.C @ f.m.vr.T
        inv = rt[(np.abs(x - np.round(x)) < 1e-9).all(1)]
        left, n = set(st), 0
        while left:
            todo, n = [left.pop()], n + 1
            while todo:
                q = todo.pop()
                for r in inv:
                    w = frozenset(
                        tuple((np.array(v) - (np.array(v) @ z.C @ r) * r).tolist()) for v in q
                    )
                    if w in left:
                        left.discard(w)
                        todo.append(w)
        print("lift", lift, "| roots kept", len(inv), "| triples", len(st), "| orbits", n)


def flip(w):
    return (-w[0], -w[1], -w[2], -w[3])


class Model:
    """Labels in the convention where Q is (l1, l2, 2T3, 6Y) = (0, 1, 1, 1) up to conjugation."""

    def __init__(self, key, exact=True):
        self.key, self.x = key, load(key, exact)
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
            "Q": i(0, 1, 1, 1),
            "Q-": i(0, 1, -1, 1),
            "u": i(0, -1, 0, -4),
            "d": i(0, -1, 0, 2),
            "D": i(0, 1, 0, -2),
            "Hu-": i(0, 0, -1, 3),
            "Hu+": i(0, 0, 1, 3),
            "L-": i(0, 0, -1, -3),
            "L+": i(0, 0, 1, -3),
            "e": i(0, 0, 0, 6),
            "E": i(0, 0, 0, -6),
            "u1": i(1, 0, 0, -4),
            "d2": i(-1, 1, 0, 2),
            "d1": i(1, 0, 0, 2),
            "u2": i(-1, 1, 0, -4),
            "U": i(0, 1, 0, 4),
            "Qb": i(0, -1, -1, -1),
            "Qb+": i(0, -1, 1, -1),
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
    "Q u Hu": ("Q", "u", "Hu-"),
    "Q d L": ("Q", "d", "L-"),
    "L L e": ("L+", "L-", "e"),
    "u d d": ("u1", "d2", "d"),
    "D d": ("D", "d"),
    "Hu L": ("Hu+", "L-"),
    "E e": ("E", "e"),
    "Q Q D": ("Q", "Q-", None),
    "D u e": ("D", "u", "e"),
}


def tables(key, k=3, exact=1):
    t0, m = time.time(), Model(key, bool(int(exact)))
    s = zo.Search(m.f, m.s, int(k))
    print(key, "neutral fields", len(m.s), {n: len(v) for n, v in m.sets().items()})
    res = {}
    for op, names in OPS.items():
        if None in names:
            continue
        shape, t = table(m, s, *names)
        print(
            op, shape, Counter(o for o, _ in t.values()), round(time.time() - t0), "s", flush=True
        )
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
    {"content": content, "frames": frames, "tables": tables}[sys.argv[1]](*sys.argv[2:])

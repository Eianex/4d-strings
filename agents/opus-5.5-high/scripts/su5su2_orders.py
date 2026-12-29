"""Selection rules, order by order, for the components of a SU(5)_3 x SU(2)_3 string.

SU(5) keeps its Standard Model part once the 24 (A1) is on, so A1 may enter any chain of 5 or 10.
Components: name + u or d (T3 = +1/2, -1/2 of the second SU(2)).  A term is allowed if the sectors,
the four charges (T3, X, A, B) and the right momentum of the three planes close (m26_labels.py).
Run: python su5su2_orders.py SHIFT T1,T2 ORDER   ranks with every neutral field on
"""

import itertools
import sys

import m26_labels as lab
import m26_supports as ms
import numpy as np
import su5su2_string as ss

SPIN = {1: [("", 0)], 2: [("u", 1), ("d", -1)], 3: [("", 0), ("uu", 2), ("dd", -2)]}


def vector(f, t):
    r = []
    for x in f.right:
        n = [0, 0, 0]
        if x is not None:
            n[x[1]] = x[0]
        r += [n[0] - n[2], n[1] - n[2]]
    q = np.array([f.free[0] * 30, f.free[8] * 3, f.free[9] * 3])
    k = np.round(q).astype(int)
    assert abs(q - k).max() < 0.02
    return np.array([*f.g, *f.h, *r, t, *k])


def allowed(v):
    if v[0] % 3 or v[1] % 3 or v[11:].any():
        return False
    return all(
        v[2 + p] % 3 == 0
        and v[2 + p] >= 3
        and (v[5 + 2 * p], v[6 + 2 * p]) in lab.reachable(v[2 + p] // 3 - 1)
        for p in range(3)
    )


class Terms:
    """Monomials of the fields that may take a value, with up to `top` of them."""

    def __init__(self, shift, torsion, top, names=None, hidden=False):
        _, fields, self.cubic, _ = ss.string(shift, torsion)
        self.v, self.kind, self.field = {}, {}, {}
        for f in fields:
            if f.name[0] == "Z":
                continue
            for s, t in SPIN[f.visible[1]]:
                self.v[f.name + s] = vector(f, t)
                self.kind[f.name + s] = f.name[0]
                self.field[f.name + s] = f.name
        self.names = names or [
            n for n, k in self.kind.items() if k in "NEAW" and n not in ("W1uu", "W1dd")
        ]
        self.bit = {n: 1 << i for i, n in enumerate(self.names)}
        self.top = top
        v = np.array([self.v[n] for n in self.names])
        w, mask, order, mono = [], [], [], []
        for n in range(top + 1):
            c = np.array(list(itertools.combinations_with_replacement(range(len(v)), n)), int)
            c = c.reshape(len(c) if n else 1, n)
            w.append(v[c].sum(1) if n else np.zeros((1, v.shape[1]), int))
            mask.append(np.bitwise_or.reduce(np.int64(1) << c, axis=1) if n else np.zeros(1, int))
            order.append(np.full(len(c), n))
            mono.append(np.pad(c, ((0, 0), (0, top - n)), constant_values=-1))
        self.w, self.mask = np.concatenate(w), np.concatenate(mask)
        self.order, self.mono = np.concatenate(order), np.concatenate(mono)
        key = [tuple(x) for x in np.c_[self.w[:, :2] % 3, self.w[:, 11:]]]
        self.index = {}
        for i, k in enumerate(key):
            self.index.setdefault(k, []).append(i)
        self.index = {k: np.array(x) for k, x in self.index.items()}

    def of(self, *outer):
        base = sum((self.v[x] for x in outer), np.zeros(15, int))
        need = (*(-base[:2] % 3), *-base[11:])
        k = self.index.get(tuple(int(x) for x in need))
        if k is None:
            return np.zeros(0, int)
        return k[[allowed(x) for x in self.w[k] + base]]

    def show(self, i):
        return "*".join(self.names[j] for j in self.mono[i] if j >= 0) or "1"


class Matrices:
    """Mass matrices 5 x 5b and 10 x 10b."""

    def __init__(self, t):
        self.t = t
        pick = {k: [n for n, x in t.kind.items() if x in k] for k in ("PD", "pd", "TQ", "tq")}
        self.pick = pick
        self.five = {(a, b): t.of(a, b) for a in pick["PD"] for b in pick["pd"]}
        self.ten = {(a, b): t.of(a, b) for a in pick["tq"] for b in pick["TQ"]}
        self.slope = {x: t.of(x) for x in t.names}

    def rank(self, which, support, order, rng):
        rows, cols, src = ("PD", "pd", self.five) if which == "five" else ("tq", "TQ", self.ten)
        rows, cols = self.pick[rows], self.pick[cols]
        m = np.zeros((len(rows), len(cols)), object)
        t = self.t
        for i, a in enumerate(rows):
            for j, b in enumerate(cols):
                k = src[a, b]
                if ((t.mask[k] & ~support == 0) & (t.order[k] <= order)).any():
                    m[i, j] = int(rng.integers(1, ms.P))
        return ms.rank(m), len(rows), len(cols)


def main(shift, torsion, top):
    t = Terms(shift, torsion, top)
    print(len(t.names), "neutral components", len(t.order), "monomials")
    ch = np.array([t.v[n] for n in t.v])
    dim = np.array(
        [
            {"P": 5, "p": 5, "D": 5, "d": 5, "T": 10, "t": 10, "Q": 10, "q": 10}.get(k, 1)
            for k in t.kind.values()
        ]
    )
    print("traces of (X, A, B), hidden fields apart:", dim @ ch[:, 12:])
    m = Matrices(t)
    rng = np.random.default_rng(1)
    every = (1 << len(t.names)) - 1
    for n in range(1, top + 1):
        print(
            "up to",
            n,
            "vevs: five",
            m.rank("five", every, n, rng),
            "ten",
            m.rank("ten", every, n, rng),
        )
    for x in t.names:
        k = m.slope[x]
        print("  slope", x, [t.show(i) for i in k if t.order[i] <= 3][:12])


if __name__ == "__main__":
    main(int(sys.argv[1]), tuple(map(int, sys.argv[2].split(","))), int(sys.argv[3]))

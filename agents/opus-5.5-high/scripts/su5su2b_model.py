"""String 56 (torsion 48, 60): superpotential with one free number per invariant, and its point.

Rules: su5su2_orders.allowed (sectors, charges, right momentum).  One number of order one for each
SU(2) contraction and each way a 24 along the hypercharge acts on the legs; a single 24 needs a leg.
Numbers are equal for the three classes of the third plane (rotation of fields 1 -> 2 -> 3): charges
and right classes are symmetric under it, and in terms without N1 N2 N3 that plane only enters as a
two-point function.  Fields in units of the string scale.
"""

import hashlib
import itertools

import numpy as np
import su5su2_orders as so
import su5su2_string as ss
from su5su2_vacuum import DOWN, EPS, UP, Y5, Y10, matchings

CLASS = {
    "E": "0abccbaabc", "N": "0cba", "P": "0...abcabc", "D": "0cba", "d": "0abcabc", "p": "0.cba",
    "T": "0abc", "t": "0cba",
}  # fmt: skip
NEXT = {"a": "b", "b": "c", "c": "a"}
KINDS = {"E": [(1, 2, 3), (6, 5, 4), (7, 8, 9)], "N": [(3, 2, 1)], "P": [(4, 5, 6), (7, 8, 9)]}
KINDS |= {"D": [(3, 2, 1)], "d": [(1, 2, 3), (4, 5, 6)], "p": [(4, 3, 2)]}
KINDS |= {"T": [(1, 2, 3)], "t": [(3, 2, 1)]}
TURN = {}
for _k, _sets in KINDS.items():
    for _s in _sets:
        for _i, _n in enumerate(_s):
            TURN[f"{_k}{_n}"] = f"{_k}{_s[(_i + 1) % 3]}"


def turn(name):
    base, tail = name.rstrip("+-"), name[len(name.rstrip("+-")) :]
    return TURN.get(base, base) + tail


ON = "N1 N2 N3 E1d E4u E6u E7d E9d A1- W1- N4- A2 W2 N5".split()


class Model:
    def __init__(self, seed, top=5, on=ON):
        _, fields, *_ = ss.string(56, (48, 60))
        self.v = {f.name: so.vector(f, 0) for f in fields if f.name[0] != "Z"}
        self.comp = {x.rstrip("ud"): x for x in on}
        self.on, self.top = sorted(self.comp), top
        self.seed = seed
        self.cache = {}
        arr = np.array([self.v[n] for n in self.on])
        self.table = {}
        for n in range(top + 1):
            for c in itertools.combinations_with_replacement(range(len(self.on)), n):
                w = arr[list(c)].sum(0) if n else np.zeros(15, int)
                self.table.setdefault((w[0] % 3, w[1] % 3, *w[12:]), []).append((w, c))

    def monomials(self, outer):
        base = sum((self.v[x] for x in outer), np.zeros(15, int))
        key = (-base[0] % 3, -base[1] % 3, *(-base[12:]))
        return [
            tuple(self.on[i] for i in c)
            for w, c in self.table.get(key, [])
            if so.allowed(w + base)
        ]

    def coefficient(self, key):
        """Size 0.5 to 1.5 and a sign, fixed by the seed and the invariant (not by call order)."""
        h = hashlib.sha256(repr((self.seed, key)).encode()).digest()
        size = 0.5 + int.from_bytes(h[:6], "big") / 2**48
        return size if h[6] & 1 else -size

    @staticmethod
    def split(c):
        """(field, [(factor, spinor slots)]) of a component."""
        if c[0] in "EDdQq":
            return c[:-1], [(1.0, [UP if c[-1] == "u" else DOWN])]
        if c[0] == "W" and c[-2:] in ("uu", "dd"):
            v = UP if c[-1] == "u" else DOWN
            return c[:-2], [(1.0, [v, v])]
        if c[0] == "W":
            return c, [(0.5**0.5, [UP, DOWN]), (0.5**0.5, [DOWN, UP])]
        return c, [(1.0, [])]

    def poly(self, outer, legs=(), odd=False):
        """[(coefficient, exponents of self.on)] of the derivative of W along the components outer.

        legs: eigenvalue of the unit 24 on each coloured leg, in the order of outer.
        odd: 10 5b 5b, antisymmetric in the last two fields (SU(5) index, not flavour)."""
        key = tuple(outer), tuple(legs), odd
        if key in self.cache:
            return self.cache[key]
        parts = [self.split(c) for c in outer]
        out = []
        for m in self.monomials([p[0] for p in parts]):
            count = {x: m.count(x) for x in m}
            k = sum(x[0] == "A" for x in m)
            free = [i for i, p in enumerate(parts) if p[0][0] == "A"]
            # every field with its slots; the outer ones carry their own component
            names = [p[0] for p in parts] + list(m)
            slots = [p[1] for p in parts] + [self.split(self.comp[x])[1] for x in m]
            best = None
            ren = names
            for _ in range(3):
                full = tuple(sorted(ren))
                if best is None or full < best[0]:
                    best = full, ren
                ren = [turn(x) for x in ren]
            full, ren = best
            mult = 1.0
            for x in set(names):  # derivative of a power
                n = count.get(x, 0)
                mult *= np.prod(range(n + 1, names.count(x) + 1))
            order = sorted(range(len(ren)), key=lambda i: ren[i])
            same = {}
            for i in order:
                same.setdefault(ren[i], []).append(i)
            ways = [
                list(itertools.permutations(s))
                if ren[s[0]][0] not in "ANPTpt" or sum(i < len(legs) for i in s) > 1
                else [tuple(s)]
                for s in same.values()
            ]
            total, count_ways = {}, 0
            for w in itertools.product(*ways):
                count_ways += 1
                seq = [i for s in w for i in s]
                place = tuple(i for i in seq if i < len(legs))  # coloured legs, canonical order
                sign = -1 if odd and place.index(1) > place.index(2) else 1
                for pick in itertools.product(*(slots[i] for i in seq)):
                    c = sign * np.prod([p[0] for p in pick])
                    q = [s for p in pick for s in p[1]]
                    for p in matchings(len(q)) if len(q) % 2 == 0 else ():
                        z = c
                        for i, j in p:
                            z *= q[i] @ EPS @ q[j]
                            if z == 0:
                                break
                        if z:
                            total[p, place] = total.get((p, place), 0.0) + z
            value = 0.0
            for (p, place), z in total.items():
                z = z / count_ways
                if not legs:
                    if k + len(free) != 1:
                        value += z * self.coefficient((full, p, ()))
                    continue
                where = (0,) if len(legs) == 2 else place
                for js in itertools.product(range(k + 1), repeat=len(where)):
                    if k - sum(js) == 1 or sum(js) > k:
                        continue
                    leg = np.prod([legs[i] ** j for i, j in zip(where, js, strict=True)])
                    value += z * leg * self.coefficient((full, p, js))
            if value:
                out.append((mult * value, [count.get(x, 0) for x in self.on]))
        c = np.array([x[0] for x in out])
        e = np.array([x[1] for x in out], int).reshape(len(out), len(self.on))
        self.cache[key] = c, e
        return c, e

    def value(self, outer, x, legs=(), top=99, odd=False):
        c, e = self.poly(outer, legs, odd)
        if not len(c):
            return 0.0
        use = e.sum(1) <= top
        return (c[use] * np.prod(x ** e[use], axis=1)).sum()

    def components(self, kinds):
        out = []
        for n in self.v:
            if n[0] in kinds:
                out += [n + "u", n + "d"] if n[0] in "EDdQq" else [n]
        return out

    def matrix(self, rows, cols, x, y, top=99):
        return np.array([[self.value((a, b), x, (y, -y), top) for b in cols] for a in rows])


def fives(m, x, part, top=99):
    rows, cols = m.components("PD"), m.components("pd")
    return m.matrix(rows, cols, x, Y5[part], top), rows, cols


def tens(m, x, part, top=99):
    rows, cols = m.components("tq"), m.components("TQ")
    return m.matrix(rows, cols, x, Y10[part], top), rows, cols

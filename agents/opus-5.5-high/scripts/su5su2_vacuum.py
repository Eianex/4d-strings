"""Superpotential of string 219 with free coefficients, evaluated on constant fields.

Every monomial allowed by the exact rules (sectors, charges, right momentum) gets one random number
of order one for each SU(2) singlet (non-crossing contractions) and each power of the 24 that acts
on the chain of 5 or 10.  A term of W has one number, shared by all its derivatives.  Fields are in
units of the inverse square root of alpha'.
"""

import itertools

import numpy as np
import su5su2_orders as so
import su5su2_string as ss

UP, DOWN = np.array([1.0, 0.0]), np.array([0.0, 1.0])
EPS = np.array([[0.0, 1.0], [-1.0, 0.0]])
# eigenvalues of the 24 with unit norm: (weak, colour) for the 5; Q, u^c, e^c for the 10
Y5 = {"weak": -3 / 30**0.5, "colour": 2 / 30**0.5}
Y10 = {"Q": -1 / 30**0.5, "u": 4 / 30**0.5, "e": -6 / 30**0.5}


def matchings(n):
    """Non-crossing pairings of n slots."""
    if n == 0:
        return [()]
    out = []
    for k in range(1, n, 2):
        for a in matchings(k - 1):
            for b in matchings(n - k - 1):
                out.append(
                    (
                        (0, k),
                        *((i + 1, j + 1) for i, j in a),
                        *((i + k + 1, j + k + 1) for i, j in b),
                    )
                )
    return out


class Potential:
    def __init__(self, on, top, seed=0):
        """on: fields that take a value; terms with up to `top` of them besides the outer ones."""
        _, fields, *_ = ss.string(219, (24, 12))
        self.v = {f.name: so.vector(f, 0) for f in fields if f.name[0] != "Z"}
        self.on, self.top = list(on), top
        self.rng = np.random.default_rng(seed)
        self.number = {}
        self.odd = False  # True: the last two outer fields enter antisymmetrically (10 5b 5b)
        arr = np.array([self.v[n] for n in self.on])
        self.table = {}
        for n in range(top + 1):
            for c in itertools.combinations_with_replacement(range(len(on)), n):
                w = arr[list(c)].sum(0) if n else np.zeros(15, int)
                key = (w[0] % 3, w[1] % 3, *w[12:])
                self.table.setdefault(key, []).append((w, c))
        self.cache = {}

    def monomials(self, outer):
        outer = tuple(sorted(outer))
        if outer not in self.cache:
            base = sum((self.v[x] for x in outer), np.zeros(15, int))
            key = (-base[0] % 3, -base[1] % 3, *(-base[12:]))
            self.cache[outer] = [
                tuple(self.on[i] for i in c)
                for w, c in self.table.get(key, [])
                if so.allowed(w + base)
            ]
        return self.cache[outer]

    def coefficient(self, key):
        if key not in self.number:
            self.number[key] = float(self.rng.uniform(0.5, 1.5) * self.rng.choice([-1, 1]))
        return self.number[key]

    def spin(self, slots, key):
        """Sum over contractions; slots: list of 2-vectors (a W1 is given as two slots)."""
        if len(slots) % 2:
            return 0.0
        g = np.array([[a @ EPS @ b for b in slots] for a in slots]) if slots else None
        total = 0.0
        for p in matchings(len(slots)):
            z = 1.0
            for i, j in p:
                z *= g[i, j]
                if z == 0:
                    break
            if z:
                total += z * self.coefficient((*key, p))
        return total

    def term(self, full, outer, probe, values, y):
        """One monomial (sorted names).  outer: names replaced by the components in probe, one slot
        each and in every possible way, so derivatives keep their multiplicity."""
        names = [x for x in full if x != "A1"]
        k = len(full) - len(names)
        a = values.get("A1", 0.0)
        total = 0.0
        for spots in itertools.product(
            *([i for i, x in enumerate(names) if x == o] for o in outer)
        ):
            if len(set(spots)) < len(spots):
                continue
            put = dict(zip(spots, probe, strict=True))
            scalar, many, used = 1.0, [(1.0, [])], {}
            if self.odd and outer[-2] == outer[-1] and spots[-2] > spots[-1]:
                scalar = -1.0
            for i, x in enumerate(names):
                if i in put:
                    val = put[i]
                elif isinstance(values, SlotValues):
                    val = values.slots[x][used.get(x, 0)]
                    used[x] = used.get(x, 0) + 1
                else:
                    val = values.get(x, 0.0)
                if isinstance(val, str):  # slope along the charged parts of the triplet W1
                    pair = (UP, UP) if val == "uu" else (DOWN, DOWN)
                    many = [(c, [*q, *pair]) for c, q in many]
                elif x == "W1":  # along T3: symmetric product of up and down
                    many = [
                        (c * val / 2**0.5, [*q, *pair])
                        for c, q in many
                        for pair in ((UP, DOWN), (DOWN, UP))
                    ]
                elif self.doublet(x):
                    many = [(c, [*q, np.asarray(val, float)]) for c, q in many]
                else:
                    scalar *= val
            if scalar == 0:
                continue
            for j in range(k + 1) if y is not None else (0,):
                if k - j == 1:
                    continue
                size = scalar * a**k * (y**j if y is not None else 1)
                for c, q in many:
                    if c:
                        total += c * size * self.spin(q, (tuple(full), j))
        return total

    def doublet(self, x):
        return x[0] in "EDdQq"

    def value(self, outer, probe, values, y=None):
        """Derivative of W along the components in probe of the outer fields."""
        return sum(
            self.term(tuple(sorted((*outer, *m))), outer, probe, values, y)
            for m in self.monomials(outer)
        )

    def slopes(self, values, fields=None):
        """dW / d(component) for the neutral fields."""
        out = {}
        for x in fields or [n for n in self.v if n[0] in "NEW"]:
            if self.doublet(x):
                out[x + "u"] = self.value((x,), (UP,), values)
                out[x + "d"] = self.value((x,), (DOWN,), values)
            else:
                out[x] = self.value((x,), (1.0,), values)
            if x == "W1":
                out |= {x + c: self.value((x,), (c,), values) for c in ("uu", "dd")}
        return out

    def split(self, c):
        """(field, component) of a component name."""
        return (c[:-1], UP if c[-1] == "u" else DOWN) if self.doublet(c) else (c, 1.0)

    def matrix(self, rows, cols, values, y):
        """Mass matrix; rows and cols are component names."""
        m = np.zeros((len(rows), len(cols)))
        for i, r in enumerate(rows):
            for j, c in enumerate(cols):
                (a, p), (b, q) = self.split(r), self.split(c)
                m[i, j] = self.value((a, b), (p, q), values, y)
        return m

    def components(self, kinds):
        out = []
        for n in self.v:
            if n[0] in kinds:
                out += [n + "u", n + "d"] if self.doublet(n) else [n]
        return out


class Compiled:
    """The same potential as polynomials of the components that are on.

    names: components (E4+u, N6, W1, ...); A1 is always the last variable."""

    def __init__(self, w, names):
        self.w, self.names = w, [*names, "A1"]
        self.options = {}
        for i, n in enumerate(self.names):
            f, v = w.split(n) if n not in ("A1", "W1") else (n, 1.0)
            self.options.setdefault(f, []).append((i, v))

    def polynomial(self, outer, probe, y=None):
        """(coefficients, exponents) of the derivative along the components of the outer fields."""
        terms = {}
        for m in self.w.monomials(outer):
            full = tuple(sorted((*outer, *m)))
            rest = [x for x in m if x != "A1"]
            if any(x not in self.options for x in rest):
                continue
            seen = set()
            for pick in itertools.product(*(self.options[x] for x in rest)):
                key = tuple(sorted(i for i, _ in pick))
                if key in seen:
                    continue
                seen.add(key)
                exp = [0] * len(self.names)
                for i in key:
                    exp[i] += 1
                exp[-1] = len(m) - len(rest)
                c = self.unit(full, outer, probe, key, y)
                if c:
                    terms[tuple(exp)] = terms.get(tuple(exp), 0.0) + c
        exps = np.array(list(terms), int).reshape(len(terms), len(self.names))
        return np.array(list(terms.values())), exps

    def unit(self, full, outer, probe, key, y):
        """Coefficient of the product of the variables in key (with repetition) in one monomial."""
        need = {}
        for i in key:
            f, v = self.w.split(self.names[i]) if self.names[i] != "W1" else ("W1", 1.0)
            need.setdefault(f, []).append((i, v))
        total, fields, ways = 0.0, list(need), []
        for f in fields:
            idx = [i for i, _ in need[f]]
            vec = dict(need[f])
            ways.append([(p, vec) for p in set(itertools.permutations(idx))])
        for pick in itertools.product(*ways):
            slots = {f: [vec[i] for i in p] for f, (p, vec) in zip(fields, pick, strict=True)}
            total += self.w.term(full, outer, probe, SlotValues(slots), y)
        return total


class SlotValues:
    """Values that depend on the slot: the n-th copy of a field gets its own component."""

    def __init__(self, slots):
        self.slots = slots

    @staticmethod
    def get(name, default):
        return 1.0 if name == "A1" else default


def evaluate(poly, x):
    c, e = poly
    return float((c * np.prod(x**e, axis=1)).sum()) if len(c) else 0.0

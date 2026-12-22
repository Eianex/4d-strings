"""A D-flat direction of orbit 5 with three chiral families and nothing else chiral (R6026).

Same reading as e6_orbit5_vacuum.py (colour C, weak B, k_Y = 10/3). VEVS lists eleven SM-neutral
weights with their |vev|^2. Checks, all with exact integers:
* the Cartan D-terms vanish; no two of the weights differ by a gauge root, so the off-diagonal
  D-terms vanish too;
* the unbroken abelian group (Smith form of the vevs in the charge lattice) and the class of every
  massless state in it; the net number of states per class is the refined index;
* which operators are neutral under the whole unbroken abelian group. The unbroken visible group is
  U(1)_Y x U(1)_x; x is normalised to be equal on the members of each SU(5) piece.
Gauge charges only: no F-terms, twist, H-momentum or right-momentum rules.
Found by scanning the 3^10 characters of order 3 of the charge lattice modulo Y (`scan`).
Run: PYTHONPATH=src python agents/opus-5.5-high/scripts/e6_orbit5_family_vacuum.py [--scan]
"""

import itertools
import sys
from collections import Counter
from fractions import Fraction as Fr

import e6_orbit5_hypercharge as hy
import numpy as np
import sympy as sp
from e6_orbit5_vacuum import Y
from scipy.optimize import linprog
from sympy.matrices.normalforms import smith_normal_decomp

VEVS = [("-1 -1 0 0 0 0 0 0 0 0 0", 1), ("1 1 0 0 0 0 0 0 0 0 0", 1),              # adjoint of A
        ("-1 1 0 -1 1 0 0 1/6 -1/3 0 -1/3", 1), ("-1 1 0 0 -1 0 0 1/6 -1/3 -1/3 0", 1),
        ("0 -1 0 0 -1 0 0 1/6 -1/3 0 -1/3", 1), ("0 -1 0 1 0 0 0 1/6 -1/3 1/3 1/3", 1),
        ("0 0 0 0 1 0 1 0 0 0 0", 1), ("0 0 0 1 0 0 -1 0 0 0 0", 1),              # (D, E) fields
        ("0 0 2 -1 1 0 0 1/6 1/6 1/3 1/3", 1), ("0 0 2 0 -1 0 0 1/6 1/6 -1/3 0", 1),
        ("1 0 -2 0 0 0 0 -1/2 1/2 0 0", 2)]
KINDS = {"Q": ((1, 0, 1), Fr(1, 6)), "u": ((0, 1, 0), Fr(-2, 3)), "d": ((0, 1, 0), Fr(1, 3)),
         "L": ((0, 0, 1), Fr(-1, 2)), "e": ((0, 0, 0), Fr(1))}
OPERATORS = {"Q u Hu": "Qu+", "Q d Hd": "Qd-", "L e Hd": "Le-", "u d d": "udd", "Q L d": "QLd",
             "L L e": "LLe", "Q Q Q L": "QQQL", "u u d e": "uude"}


def scaled(v):
    return tuple(int(6 * Fr(x)) for x in v)


def vevs():
    return [(scaled(v.split()), n) for v, n in VEVS]


def fields():
    """({kind: [weights]}, {kind: [weights of the conjugates]}, neutral weights), all times 6."""
    cont, _ = hy.reading(*hy.READINGS[0])

    def pick(r, y):
        return [scaled(v) for v, n in cont[r].items() if hy.charge(v, Y) == y for _ in range(n)]
    plus = {k: pick(r, y) for k, (r, y) in KINDS.items()}
    minus = {k: pick((r[1], r[0], r[2]), -y) for k, (r, y) in KINDS.items()}
    return plus, minus, [v for v in sorted(set(pick((0, 0, 0), Fr(0)))) if any(v)]


def root_pairs(weights):
    """Pairs of weights that differ by a root of A, D or E (T_alpha D-terms could be nonzero)."""
    a2 = [(12, -6), (-6, 12), (6, 6), (-12, 6), (6, -12), (-6, -6)]
    roots = {tuple(r[at.index(i)] if i in at else 0 for i in range(11))
             for at in ((0, 1), (3, 4), (5, 6)) for r in a2}
    return [(x, y) for x, y in itertools.combinations(weights, 2)
            if tuple(a - b for a, b in zip(x, y, strict=True)) in roots]


class Lattice:
    """Integer coordinates on the lattice spanned by all the charges."""

    def __init__(self, vectors):
        m = sp.Matrix(vectors)
        d, _, v = smith_normal_decomp(m, domain=sp.ZZ)
        self.rank = m.rank()
        self.v = np.array(v).astype(object)
        self.div = [abs(int(d[i, i])) for i in range(self.rank)]

    def __call__(self, x):
        c = np.array(x, dtype=object) @ self.v
        assert not any(c[self.rank:])
        assert all(c[i] % k == 0 for i, k in enumerate(self.div))
        return [int(c[i]) // k for i, k in enumerate(self.div)]


class Residue:
    """Classes of charges modulo the vevs; ``orders`` 0 is a U(1)."""

    def __init__(self, lattice, on):
        d, _, v = smith_normal_decomp(sp.Matrix([lattice(x) for x in on]), domain=sp.ZZ)
        div = [abs(int(d[i, i])) if i < d.shape[0] else 0 for i in range(lattice.rank)]
        self.lattice, self.v = lattice, np.array(v).astype(object)
        self.keep = [i for i, x in enumerate(div) if x != 1]
        self.orders = [div[i] for i in self.keep]

    def norm(self, c):
        return tuple(int(x) % n if n else int(x) for x, n in zip(c, self.orders, strict=True))

    def __call__(self, x):
        c = np.array(self.lattice(x), dtype=object) @ self.v
        return self.norm([c[i] for i in self.keep])

    def add(self, *cs):
        return self.norm([sum(x) for x in zip(*cs, strict=True)])

    def neg(self, c):
        return self.norm([-x for x in c])


def analyse(res, plus, minus):
    """Refined index, Higgs classes and number of neutral operators of light fields."""
    cls = {k: Counter(map(res, v)) for k, v in plus.items()}
    bar = {k: Counter(res.neg(res(x)) for x in v) for k, v in minus.items()}
    net = {}
    for k in KINDS:
        c = Counter(cls[k])
        c.subtract(bar[k])
        net[k] = {x: n for x, n in c.items() if n}
    light = {k: [x for x, n in c.items() for _ in range(n)] for k, c in net.items()}
    light["-"] = [c for c in cls["L"] if c in bar["L"]]             # H_d classes with a partner
    light["+"] = [res.neg(c) for c in light["-"]]
    zero, ops = res.norm([0] * len(res.orders)), {}
    for name, word in OPERATORS.items():
        if word[-1] in "+-":                                        # Yukawa entries with some Higgs
            ops[name] = sum(any(res.add(a, b, h) == zero for h in light[word[-1]])
                            for a in light[word[0]] for b in light[word[1]])
            continue
        sets = [itertools.combinations_with_replacement(light[k], word.count(k))
                for k in dict.fromkeys(word)]
        ops[name] = sum(res.add(*sum(t, ())) == zero for t in itertools.product(*sets))
    heavy = {k: sum((cls[k] & bar[k]).values()) for k in KINDS}
    return net, ops, heavy


def x_charge(on, plus):
    """The U(1)_x functional: zero on the vevs, equal on Q, u, e of the first 10 and on d, L of one
    5bar; primitive on the charge lattice of the SM fields."""
    a = weight6("-1 0 1 0 0 0 0 0 0 0 0"), weight6("-1 0 0 0 0 0 0 1/2 0 0 0")
    b = weight6("0 0 0 1 0 0 0 -1/3 1/6 -1/3 0"), weight6("0 0 -1 1 0 0 0 1/6 1/6 -1/3 0")
    rows = [list(v) for v in on] + [[p - q for p, q in zip(*z, strict=True)] for z in (a, b)]
    null = [n for n in sp.Matrix(rows).nullspace() if any((sp.Matrix([v]) * n)[0]
                                                          for v in plus["Q"])]
    assert len(null) == 1
    vals = [(sp.Matrix([v]) * null[0])[0] for k in ("Q", "d") for v in plus[k]]
    unit = sp.gcd(vals)
    return lambda v: int((sp.Matrix([v]) * null[0])[0] / unit)


def weight6(text):
    return scaled(text.split())


def vacuum():
    plus, minus, neutral = fields()
    on = [v for v, _ in vevs()]
    assert set(on) <= set(neutral)
    every = neutral + [v for d in (plus, minus) for x in d.values() for v in x]
    return Residue(Lattice(every), on), plus, minus, on


def support(neutral, mask):
    """Largest set of the fields in ``mask`` that can be on together with zero Cartan D-terms."""
    keep = np.nonzero(mask)[0]
    while len(keep):
        k = len(keep)
        r = linprog(-np.r_[np.zeros(k), np.ones(k)],
                    A_eq=np.c_[neutral[keep].T, np.zeros((11, k))], b_eq=np.zeros(11),
                    A_ub=np.c_[-np.eye(k), np.eye(k)], b_ub=np.zeros(k),
                    bounds=[(0, None)] * k + [(0, 1)] * k)
        on = r.x[k:] > 1e-7
        if on.all():
            break
        keep = keep[on]
    return keep


def scan(n=3):
    """(characters, those with a good index, {(support size, unbroken group, operators): supports}).

    First filter, for the character alone: three net states of each kind, none of the opposite
    chirality, no neutral u d d. Then the whole unbroken group of the support is used."""
    plus, minus, neutral = fields()
    lat = Lattice(neutral + [v for d in (plus, minus) for x in d.values() for v in x])
    co, arr = np.array([lat(v) for v in neutral]), np.array(neutral, float)
    diff = np.array(lat(weight6("-1 0 1 0 0 0 0 0 0 0 0"))) - np.array(
        lat(weight6("-1 0 0 0 0 0 0 1/2 0 0 0")))                   # fixes the mixing with Y
    chars = np.array(list(itertools.product(range(n), repeat=lat.rank)))
    chars = chars[(chars @ diff) % n == 0]
    net = {}
    for k in KINDS:
        c = (chars @ np.array([lat(v) for v in plus[k]]).T) % n
        b = (-chars @ np.array([lat(v) for v in minus[k]]).T) % n
        net[k] = np.array([(c == q).sum(1) - (b == q).sum(1) for q in range(n)]).T
    good = np.all([(x >= 0).all(1) & (x.sum(1) == 3) for x in net.values()], axis=0)
    for a, b, c in itertools.product(range(n), repeat=3):
        if (a + b + c) % n == 0:
            good &= ~((net["u"][:, a] > 0) & (net["d"][:, b] > 0) & (net["d"][:, c] > 0))
    out = Counter()
    for mask in np.unique((chars[good] @ co.T) % n == 0, axis=0):
        on = support(arr, mask)
        if len(on):
            res = Residue(lat, [neutral[i] for i in on])
            index, ops, _ = analyse(res, plus, minus)
            exact = all(min(c.values()) > 0 for c in index.values())
            out[len(on), tuple(res.orders), tuple(ops.values()) if exact else None] += 1
    return len(chars), int(good.sum()), out


def main(full=False):
    res, plus, minus, on = vacuum()
    total = [sum(n * v[i] for v, n in vevs()) for i in range(11)]
    print("Cartan D-terms:", total, " pairs connected by a root:", root_pairs(on))
    print("unbroken abelian factors (0 = U(1)):", res.orders)
    net, ops, heavy = analyse(res, plus, minus)
    x = x_charge(on, plus)
    for k in KINDS:
        val = Counter(x(v) for v in plus[k])
        val.subtract(Counter(-x(v) for v in minus[k]))
        print(f"   {k}: net x charges", {q: n for q, n in sorted(val.items()) if n},
              " conjugate pairs that can get a mass:", heavy[k])
    print("neutral operators of light fields (Yukawas: entries of the 3 x 3 matrix):", ops)
    if full:
        chars, good, out = scan()
        print("characters of order 3:", chars, "with three families in their own index:", good)
        print("D-flat supports by (size, unbroken group, operators; None = extra chiral fields):")
        for k, z in sorted(out.items(), key=str):
            print("   ", k, z)


if __name__ == "__main__":
    main("--scan" in sys.argv)

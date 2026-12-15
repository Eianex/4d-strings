"""The three-family point of the N(E6^4) shift scan: irreps, U(1) charges and hypercharge.

Author: opus-5.5-high (2026-12-15), continuing astra's #130 while astra is offline (R110).
Note: notes/three-family-hypercharge.md.

R099 found 3 net quark doublets for both visible SU(2)'s at the point h = 000123 (copy 1), Kac
labels (1,0,1,0,0,0) on copy 2 and (0,1,0,0,1,1) on copy 3, in the left-untwisted picture where
every massless state carries all 22 charges. This module turns the net helicities of
`hidden_shift_scan.net_spectrum` into left-handed Weyl fermions (one per weight with
n(q) - n(-q) = +-1), decomposes them into irreps of the unbroken non-abelian group by the Weyl
denominator (one simple factor at a time, keeping the dominant terms), and evaluates linear
charges (U(1)'s, T3 of a broken SU(2)) on them. Arithmetic is exact: weights are stored as
6 x p (integers, in the left coordinates of LEFT_FORM, copies 0..3 of six root coordinates).
"""

from __future__ import annotations

from collections import Counter
from fractions import Fraction

import numpy as np
import sympy as sp

from strings4d.niemeier_e6_shift import LEFT_FORM

LF = np.array(LEFT_FORM.tolist(), dtype=np.int64)
SCALE = 6


def chiral_weights(total, b1, g1) -> Counter:
    """{6p: chirality} with p the 24-dim left momentum of charge q and chirality
    n(q) - n(-q) in {+1, -1} (asserted): the CPT-antisymmetrised index of R088/R099."""
    gi = g1.inv()
    lab: Counter = Counter()
    for q, n in total.items():
        p = (sp.Matrix([q]) * gi * b1)[0, :24]
        assert b1[:, 24:].is_zero_matrix
        key = tuple(int(x * SCALE) for x in p)
        assert all((x * SCALE).is_integer for x in p)
        lab[key] += n
        lab[tuple(-x for x in key)] -= n
    out = Counter({k: v for k, v in lab.items() if v})
    assert set(out.values()) <= {1, -1}
    return out


class Factor:
    """A simple factor of the unbroken algebra: simple roots and positive roots (6 x roots)."""

    def __init__(self, copy, roots, seed=3):    # noqa: D107
        f = np.random.default_rng(seed).normal(size=24)
        rs = [np.array([int(round(x)) for x in r], dtype=np.int64) for r in roots]
        self.copy = copy
        self.pos = [SCALE * r for r in rs if float(r @ f) > 0]
        assert 2 * len(self.pos) == len(rs)
        pos = {tuple(r) for r in self.pos}
        sums = {tuple(np.add(a, b)) for a in pos for b in pos}
        self.simple = [np.array(r) for r in sorted(pos - sums)]
        self.dual = np.array(self.simple) @ LF // SCALE     # Dynkin label = dual @ (6p) / 6
        self.rho = sum(self.pos) // 2
        self.rank = len(self.simple)

    def labels(self, w) -> tuple[int, ...]:
        x = self.dual @ np.array(w)
        assert (x % SCALE == 0).all()
        return tuple(int(t) // SCALE for t in x)

    def dim(self, w) -> int:
        num = den = 1
        for a in self.pos:
            num *= int((np.array(w) + self.rho) @ LF @ a)
            den *= int(self.rho @ LF @ a)
        assert num % den == 0
        return num // den


def decompose(weights: Counter, factors) -> Counter:
    """Highest weights {6 lambda: multiplicity} of a character under the product of `factors`
    (Weyl character formula: multiply by each factor's denominator, keep the dominant terms;
    the factors are mutually orthogonal, so one factor at a time is exact)."""
    cur = Counter(weights)
    for fac in factors:
        for a in fac.pos:
            nxt = Counter(cur)
            for key, n in cur.items():
                nxt[tuple(int(x) for x in np.array(key) - a)] -= n
            cur = Counter({k: v for k, v in nxt.items() if v})
        cur = Counter({k: v for k, v in cur.items() if (fac.dual @ np.array(k) >= 0).all()})
    return cur


def charge(w, y) -> Fraction:
    """p.y for 6p = w and y a 24-dim Cartan vector (entries Fractions or sympy rationals)."""
    v = sum((int(a) * Fraction(str(b)) for a, b in zip(np.array(w) @ LF, y, strict=True)
             if a and b), Fraction(0))
    return v / SCALE


def u1_basis(b1, factors) -> list[list[Fraction]]:
    """Cartan directions of Gamma^g (x) R orthogonal to every unbroken root (the U(1)'s), as
    24-dim vectors y (charge p.y), in a reduced echelon basis."""
    b = b1[:, :24]
    simple = [sp.Matrix([list(r)]) / SCALE for f in factors for r in f.simple]
    m = sp.Matrix([[(b[i, :] * LEFT_FORM * r.T)[0] for i in range(b.rows)] for r in simple])
    ys = sp.Matrix.vstack(*[(n.T * b) for n in m.nullspace()]).rref()[0]
    return [[Fraction(str(x)) for x in ys.row(i)] for i in range(ys.rows) if any(ys.row(i))]


def anomalous_vector(total, b1, g1) -> list[Fraction]:
    """sum_q n(q) p(q): the direction of the anomalous U(1) (zero if there is none)."""
    v = sum((n * sp.Matrix([q]) for q, n in total.items()), sp.zeros(1, b1.rows)) * g1.inv() * b1
    return [Fraction(str(x)) for x in v[0, :24]]


def dot(y, z) -> Fraction:
    """LEFT_FORM inner product of two 24-dim Cartan vectors."""
    return sum((Fraction(int(LF[i, j])) * y[i] * z[j] for i in range(24) for j in range(24)
                if LF[i, j] and y[i] and z[j]), Fraction(0))


# ------------------------------------------------------------------ hypercharge search
#
# A state is a highest weight under the kept group K = SU(3)_c x SU(2)_L x (kept hidden
# factors) with multiplicity = dim of its hidden irrep. Y = p.y with y in the Cartan of
# Gamma^g (x) R orthogonal to the roots of K and (LEFT_FORM) to the anomalous U(1); y is written
# y = sum c_i v_i and Y of each state is a linear form in c. SM classes (left-handed Weyl):
#   Q: (3, 2) at Y and (3b, 2) at -Y with sign -1; target 3 x (+1 at 1/6);
#   D: (3b, 1) at Y and (3, 1) at -Y with sign -1; target 3 x -2/3 and 3 x 1/3;
#   L: (1, 2); target net 3 at -1/2 (N(y) - N(-y) for the doublets);
#   E: (1, 1); target net 3 at 1, anything at 0.
# Anything else (none here: no colour octets or weak triplets survive) would be an exotic class.
# "3" means the colour label for which the net quark doublets are positive.

TARGETS = {"Q": (Fraction(1, 6),), "D": (Fraction(-2, 3), Fraction(1, 3)),
           "L": (Fraction(-1, 2),), "E": (Fraction(1),)}
SM_NET = {"Q": {Fraction(1, 6): 3}, "D": {Fraction(-2, 3): 3, Fraction(1, 3): 3},
          "L": {Fraction(-1, 2): 3}, "E": {Fraction(1): 3}}


def sm_states(weights: Counter, factors, colour: int, weak: int, ys):
    """[(colour labels, weak dim, multiplicity, 6 lambda)] for the left-handed weights
    (chirality +1), decomposed under SU(3)_c x SU(2)_L only and then merged when they have the
    same SM labels and the same charges p.y for every y in `ys` (the hypercharge space). If the
    ys are orthogonal to the roots of some hidden factors, all weights of one hidden irrep
    merge into one state whose multiplicity is the dimension of that irrep."""
    pos = Counter({k: 1 for k, v in weights.items() if v > 0})
    hw = decompose(pos, [factors[colour], factors[weak]])
    merged: dict = {}
    for w, n in hw.items():
        key = (factors[colour].labels(w), factors[weak].dim(w), tuple(charge(w, y) for y in ys))
        if key in merged:
            merged[key][2] += n
        else:
            merged[key] = [key[0], key[1], n, w]
    return [tuple(v) for v in merged.values()]


def classify(states, colour3):
    """Attach SM classes: [(class, sign, mult, w)]; colour3 is the Dynkin label read as '3'."""
    out = []
    for lab, wd, mult, w in states:
        if lab == (0, 0):
            out.append(("L" if wd == 2 else "E", 1, mult, w))
        else:
            is3 = lab == colour3
            if wd == 2:
                out.append(("Q", 1 if is3 else -1, mult, w))
            else:
                out.append(("D", -1 if is3 else 1, mult, w))
    return out


def net_classes(cls, yvals) -> dict:
    """{class: {value: net}} with the conventions above; yvals[i] = Y of state i."""
    out: dict = {"Q": Counter(), "D": Counter(), "L": Counter(), "E": Counter()}
    for (c, sign, mult, _), y in zip(cls, yvals, strict=True):
        if c in ("Q", "D"):
            out[c][sign * y] += sign * mult
        else:
            out[c][y] += mult
    res = {}
    for c, cnt in out.items():
        if c in ("Q", "D"):
            res[c] = {k: v for k, v in cnt.items() if v}
        else:   # real classes: N(y) - N(-y), keyed by the sign of the SM target
            t = TARGETS[c][0]
            net = {}
            for k in set(cnt) | {-k for k in cnt}:
                if k == 0 or (k > 0) != (t > 0):
                    continue
                d = cnt.get(k, 0) - cnt.get(-k, 0)
                if d:
                    net[k] = d
            res[c] = net
    return res


def is_three_families(cls, yvals) -> bool:
    return net_classes(cls, yvals) == SM_NET


class Affine:
    """Constraints R c = r over the rationals in reduced row echelon form."""

    def __init__(self, n, rows=()):     # noqa: D107
        self.n = n
        self.rows: list[tuple[list[Fraction], Fraction]] = list(rows)

    def reduce(self, a, b):
        a, b = list(a), b
        for row, rhs in self.rows:
            p = next(i for i, x in enumerate(row) if x)
            if a[p]:
                f = a[p]
                a = [x - f * y for x, y in zip(a, row, strict=True)]
                b = b - f * rhs
        return a, b

    def add(self, a, b):
        """New Affine with a.c = b, or None if inconsistent; self if already implied."""
        a, b = self.reduce(a, b)
        if not any(a):
            return self if b == 0 else None
        return self._insert(a, b, next(i for i, x in enumerate(a) if x))

    def _insert(self, a, b, p):
        f0 = a[p]
        a = [x / f0 for x in a]
        b = b / f0
        rows = []
        for row, rhs in self.rows:
            if row[p]:
                f = row[p]
                row = [x - f * y for x, y in zip(row, a, strict=True)]
                rhs = rhs - f * b
            rows.append((row, rhs))
        rows.append((a, b))
        rows.sort(key=lambda r: next(i for i, x in enumerate(r[0]) if x))
        return Affine(self.n, rows)

    def key(self):
        return tuple((tuple(r), b) for r, b in self.rows)

    def value(self, a):
        """Constant value of a.c on the affine space, or None if it varies."""
        a, b = self.reduce(a, Fraction(0))
        return None if any(a) else -b

    def point(self):
        """The point with all free coordinates zero."""
        c = [Fraction(0)] * self.n
        for row, rhs in self.rows:
            p = next(i for i, x in enumerate(row) if x)
            c[p] = rhs
        return c


def search_hypercharge(cls, forms, base: Affine, limit=10**6):
    """All affine subspaces (deduplicated) on which the Y of every state is fixed and the net SM
    content is exactly three families. forms[i] = linear form of state i in c. Branching on the
    first state whose Y still varies: it takes an SM target value of its class, Y = 0 (E only),
    or pairs with another state of its class (vector-like partner). Complete: any solution
    satisfies one branch at every node."""
    seen, sols, nodes = set(), [], [0]

    def val(aff, i):
        return aff.value(forms[i])

    def rec(aff):
        k = aff.key()
        if k in seen or nodes[0] > limit:
            return
        seen.add(k)
        nodes[0] += 1
        free = [i for i in range(len(cls)) if val(aff, i) is None]
        if not free:
            ys = [val(aff, i) for i in range(len(cls))]
            if is_three_families(cls, ys):
                sols.append(aff)
            return
        if not _prune_ok(cls, [val(aff, i) for i in range(len(cls))]):
            return
        i = min(free, key=lambda j: ("QDLE".index(cls[j][0]), j))
        c, sign, _, _ = cls[i]
        opts = []
        for t in TARGETS[c] + ((Fraction(0),) if c == "E" else ()):
            opts.append((forms[i], sign * t if c in ("Q", "D") else t))
        for j in range(len(cls)):
            if j == i or cls[j][0] != c:
                continue
            if c in ("Q", "D"):
                if cls[j][1] == sign:
                    continue
                opts.append(([x - y for x, y in zip(forms[i], forms[j], strict=True)], Fraction(0)))
            else:
                opts.append(([x + y for x, y in zip(forms[i], forms[j], strict=True)], Fraction(0)))
        for a, b in opts:
            new = aff.add(a, b)
            if new is not None and new is not aff:
                rec(new)

    rec(base)
    return sols, nodes[0]


def _prune_ok(cls, ys) -> bool:
    """Necessary condition from the fixed states: in each class the mismatch between their net
    counts and the SM target, summed over values, must be coverable by the free states (a free
    state of multiplicity m can correct at most m units at one value)."""
    for c in "QDLE":
        idx = [i for i in range(len(cls)) if cls[i][0] == c]
        fixed = [i for i in idx if ys[i] is not None]
        room = sum(cls[i][2] for i in idx if ys[i] is None)
        net = net_classes([cls[i] for i in fixed], [ys[i] for i in fixed])[c]
        want = SM_NET.get(c, {})
        miss = sum(abs(net.get(v, 0) - want.get(v, 0)) for v in set(net) | set(want))
        if miss > room:
            return False
    return True


def has_three_families(cls, yvals) -> bool:
    """Weak criterion: net 3 at every SM target value of every class; other values (exotics,
    possibly fractionally charged) are allowed and reported separately."""
    net = net_classes(cls, yvals)
    return all(net[c].get(v, 0) == n for c, tv in SM_NET.items() for v, n in tv.items())


def coincidence_forms(cls, forms):
    """Every 'coincidence' a.c = b that changes the net counts: a state on an SM target value
    (or on 0 in E) and two states of one class forming a vector-like pair."""
    out = []
    for i, (c, sign, _, _) in enumerate(cls):
        for t in TARGETS[c] + (Fraction(0),):
            out.append((forms[i], sign * t if c in ("Q", "D") else t))
        for j in range(i + 1, len(cls)):
            if cls[j][0] != c:
                continue
            if c in ("Q", "D"):
                if cls[j][1] != sign:
                    out.append(([x - y for x, y in zip(forms[i], forms[j], strict=True)],
                                Fraction(0)))
            else:
                out.append(([x + y for x, y in zip(forms[i], forms[j], strict=True)], Fraction(0)))
    return out


def arrangement_points(aff: Affine, eqs, generic=(Fraction(1, 7919), Fraction(1, 104729))):
    """Points representing every stratum of the hyperplane arrangement `eqs` restricted to the
    affine space `aff` of dimension <= 2: all vertices, a generic point on every line and a
    generic point of the plane. The net counts are constant on each stratum, so this list is a
    complete test set for a criterion that depends only on the net counts."""
    lines = {}
    for a, b in eqs:
        new = aff.add(a, b)
        if new is None or new is aff:
            continue
        lines[new.key()] = new
    pts = {}
    lst = list(lines.values())
    for i, x in enumerate(lst):
        for y in lst[i + 1:]:
            z = x
            for a, b in y.rows:
                z = z.add(a, b) if z is not None else None
            if z is not None and len(z.rows) == aff.n:
                pts[z.key()] = z.point()
    out = list(pts.values())
    for x in lst + [aff]:
        out.append(_generic(x, generic))
    return out


def _generic(aff: Affine, generic):
    piv = {next(i for i, x in enumerate(r) if x) for r, _ in aff.rows}
    free = [k for k in range(aff.n) if k not in piv]
    c = [Fraction(0)] * aff.n
    for k, g in zip(free, generic * aff.n, strict=False):
        c[k] = g * (1 + k)
    for row, rhs in aff.rows:
        p = next(i for i, x in enumerate(row) if x)
        c[p] = rhs - sum(row[k] * c[k] for k in free)
    return c

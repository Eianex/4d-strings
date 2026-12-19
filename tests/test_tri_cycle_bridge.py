"""Compare the R5012 character with A29 and test a rational Cartan lift."""
import json
from collections import Counter, defaultdict
from itertools import combinations, product
from pathlib import Path

import sympy as sp

from strings4d.opus_b_trinification import k_y, spectrum_27
from strings4d.tri_cycle_vacua import FUNDAMENTAL, Spectrum

DATA = Path(__file__).parent / "data"
COLOUR = ((1, 0), (-1, 1), (0, -1))


def load(name):
    return json.loads((DATA / f"tri_cycle_{name}.json").read_text())


def metric():
    d = {k: sp.Matrix(v)/n for k, (n, v) in load("lattice").items()}
    return d["fixed"] * d["gram"] * d["fixed"].T


def negative(w):
    return tuple(-int(x) for x in w)


def sectors():
    s = Spectrum(load("boost"), load("mixed"))
    blocks = defaultdict(list)
    for i in s.active:
        if s.k[i] == 5:
            blocks[tuple(s.q[i, :4])].append(i)
    assert len(blocks) == 4
    return s, [i for i in s.active if s.k[i] == 2], [blocks[k] for k in sorted(blocks)]


def visible(s, indices):
    out = Counter()
    for i in indices:
        out[negative(s.labels[i])] += int(s.n[i])
    return out


def test_six_visible_choices():
    s, fifteen, blocks = sectors()
    family = Counter()
    # The source already repeats colour three times. Distribute those
    # copies over the three weights, keeping the weak and Y labels fixed.
    states = Counter()
    for block, y, t in spectrum_27():
        assert int(6*y) == 6*y and int(2*t) == 2*t
        states[block, int(2*t), int(6*y)] += 1
    assert k_y(3, 3) == 5
    for (block, t, y), count in states.items():
        colours = {"(3,3b,1)": COLOUR, "(3b,1,3)": tuple(map(negative, COLOUR)),
                   "(1,3,3b)": ((0, 0),)}[block]
        assert count % len(colours) == 0
        for c in colours:
            family[(*c, t, y)] += count // len(colours)
    assert family.total() == 27
    target = Counter({k: 3*n for k, n in family.items()})
    for left, right in combinations(blocks, 2):
        assert visible(s, fifteen+left+right) == target
    remainder = Counter({(0, 0, 0, 0): 38})
    # Two adjoints, including the three zero weights.
    remainder[0, 0, 0, 0] += 3
    for a, b in product(COLOUR, repeat=2):
        if a != b:
            remainder[a[0]-b[0], a[1]-b[1], 0, 0] += 1
    for v in (-2, 2):
        remainder[0, 0, v, 0] += 1
    for w in [(*c, 0, -2) for c in COLOUR] + [(0, 0, t, 3) for t in (-1, 1)]:
        # R5020 counts before splitting off three full 27s. Each contains
        # one paired five in addition to its net family.
        assert min(family[w], family[negative(w)]) == 1
        remainder[w] += 6
        remainder[negative(w)] += 6
        assert min(target[u] + remainder[u] for u in (w, negative(w))) == 9
    assert visible(s, s.active) == target + remainder


def test_current_levels():
    g = metric()[4:, 4:]
    y = sp.Matrix([0, -5, 1, -1, 1, 1])/6
    assert 2*(y.T*g*y)[0] == 5
    for i, j in ((0, 1), (1, 2), (3, 4)):
        root = sp.Matrix((FUNDAMENTAL[i]-FUNDAMENTAL[j]).tolist())/6
        assert 2/(root.T*g.inv()*root)[0] == 3
        assert (root.T*y)[0] == 0


def test_rational_lift():
    s, fifteen, blocks = sectors()
    g = metric()
    assert g[:4, 4:] == sp.zeros(4, 6)
    hidden = sp.Matrix([s.q[b[0], :4].tolist() for b in blocks])/6
    assert hidden*g[:4, :4].inv()*hidden.T == sp.eye(4)/2 - sp.ones(4)/9
    f = sp.Matrix(FUNDAMENTAL)/6
    common = sp.ones(1, 4)*hidden
    assert {tuple(row) for row in sp.Matrix(s.q[fifteen]).tolist()} == {
        tuple(6*common.row_join(-f.row(i)-f.row(j))) for i, j in combinations(range(6), 2)}
    for block in blocks:
        assert set(map(tuple, s.q[block, 4:])) == set(map(tuple, FUNDAMENTAL))
        assert all(s.n[i] == 3 for i in fifteen + block)
    axis = sp.Matrix([0]*4+[-2, -2, -1, -1, 1, 1])/2

    def direction(i, j):
        return (g[:4, :4].inv()*(hidden.row(i)-hidden.row(j)).T).col_join(sp.zeros(6, 1))

    for i, j in combinations(range(4), 2):
        k, ell = sorted({0, 1, 2, 3}-{i, j})
        basis = sp.Matrix.hstack(direction(i, j), direction(k, ell), axis)
        assert basis.T*g*basis == sp.diag(1, 1, sp.Rational(3, 2))
        charges = sp.Matrix(s.q[fifteen + blocks[i] + blocks[j]])/6
        assert charges.rank() == 8
        target = sp.Matrix([0]*15 + [1]*6 + [-1]*6)/2
        assert charges*basis == target.row_join(sp.zeros(27, 2))
    # Clear denominators in 2a² + 3b² = 1. Modulo three forces both
    # numerator A and common denominator C to vanish, then divide by three.
    assert {(a, c) for a, c in product(range(3), repeat=2)
            if (2*a*a-c*c) % 3 == 0} == {(0, 0)}
    assert [b for b in range(3) if b*b % 3 == 0] == [0]

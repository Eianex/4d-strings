"""Direct matter and Higgs terms with the supports and conventions of R2322–23."""
import json
from itertools import product
from pathlib import Path

import numpy as np
import sympy as sp

from strings4d.tri_cycle_right import RightScreen
from strings4d.tri_cycle_vacua import Spectrum, Support

DATA = Path(__file__).parent / "data"
IDS = (49, 65, 72, 76, 90, 105)


def load(name):
    return json.loads((DATA / f"tri_cycle_{name}.json").read_text())


def setup_point():
    base = load("boost")
    s = Spectrum(base, load("mixed"))
    return s, Support(s, IDS), RightScreen(base, load("right"))


def test_separated_channels():
    s, v, right = setup_point()
    assert v.balance() == (24, 12, 12, 12, 36, 36)
    assert s.n[list(IDS)].tolist() == [1, 1, 1, 1, 3, 3]
    for q, _ in load("mixed_vectors"):
        if any(q):
            for i in IDS:
                assert not any(s.k[j] == s.k[i] and np.array_equal(s.h[i], s.h[j]) and
                               np.array_equal(s.q[i]+q, s.q[j]) for j in s.active)

    for name in ("L", "D"):
        candidates = product(*s.pairs(name))
        assert not any(v.completion(pair) is not None for pair in candidates
                       if pair[0] in (107, 108, 113, 114))

    def orders(legs):
        assert not s.labels[list(legs)].sum(axis=0).any()
        powers = v.selected(legs)
        assert powers is not None
        fields = [*legs, *np.repeat(IDS, powers)]
        return len(fields), len(right.assignments(fields))

    assert orders((51, 60, 94)) == (10, 6)
    for i in (1, 2):
        assert orders((51, 104+6*i, 124)) == orders((54, 101+6*i, 124)) == (16, 48)
        assert orders((51, 63, 53, 106+6*i)) == orders((58, 59, 104+6*i, 54)) == (11, 0)
        assert v.completion((101+6*i, 94)) is None
        for j in (1, 2):
            for legs in [(58, 103+6*i, 104+6*j), (51, 104+6*i, 106+6*j),
                         (54, 101+6*i, 106+6*j)]:
                assert not s.labels[list(legs)].sum(axis=0).any()
                assert v.completion(legs) is None


def test_two_plane_source_intersection():
    s, v, right = setup_point()
    sources = {i: n for i in s.active if (n := v.completion((i,))) is not None}
    assert set(sources) == {0, 2, 3, 4, 25, 43, 44, 45, 47, 48, 69, 73, 77, 123}
    assert sources[25] == (0,)*6
    terms = v.allowed((i,) for i in s.active)
    assert set(sources) - {i for i, in terms} == {25, 47, 48}
    hits = right.surviving(IDS, terms)
    assert {k: len(vv) for k, vv in hits.items()} == {(2,): 48, (3,): 48, (4,): 6}
    assert all(s.n[i] == 1 and sources[i][-2:] == (3, 3) for i, in hits)
    masses = v.masses("L")
    assert set(right.surviving(IDS, masses)) == {(101, 61), (119, 61), (119, 100)}
    assert s.n[[101, 119, 61, 94, 100]].tolist() == [3]*5
    assert masses[119, 100][-2:] == (1, 1)
    x, y = sp.symbols("x y")
    classes = [a*x+b*y for a, b in (sources[i][-2:] for i, in hits)]
    a, b = masses[119, 100][-2:]
    polynomial = sp.Poly(sp.prod(classes)*3*(a*x+b*y), x, y)
    assert polynomial.coeff_monomial(x*x*y*y) == 486

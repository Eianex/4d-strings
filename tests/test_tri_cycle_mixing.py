"""Component and Goldstone checks for the two cubic tensors (R2304)."""

from collections import Counter
from itertools import combinations

import sympy as sp

from strings4d.tri_cycle_mixing import (
    EPS,
    component_mass,
    component_weights,
    exterior_action,
    light_up,
    up_vertex,
)


def test_exterior_adjoint():
    c, w = sp.symbols("c w")
    s = -3 * c - 2 * w
    weights = component_weights(c, w)
    assert sp.expand(weights["Q"] + weights["U"] - (s - w)) == 0
    triples = list(combinations(range(6), 3))
    diagonal = exterior_action(sp.diag(c, c, c, w, w, s))
    pairing = sp.zeros(20)
    for i, t in enumerate(triples):
        complement = tuple(x for x in range(6) if x not in t)
        sign = (-1) ** sum(a > b for a in complement for b in t)
        pairing[triples.index(complement), i] = sign
        if 5 in t:
            kind = ("U", "Q", "E")[sum(a in (3, 4) for a in t)]
            assert diagonal[i, i] == weights[kind]
    assert pairing.T == -pairing and pairing.rank() == 20
    # Explicitly map both complementary triples under the broken generator.
    step = sp.zeros(6)
    step[5, 4] = 1
    action = exterior_action(step)
    assert action.rank() == 6
    for generator in (diagonal, action):
        assert generator.T * pairing + pairing * generator == sp.zeros(20)
    q, u = (triples.index(t) for t in ((1, 2, 4), (0, 3, 4)))
    assert (pairing * action)[q, u] == (pairing * action)[u, q] == 1
    # Include the two extra orientations; compare with the deformed spectrum.
    sample = diagonal.subs({c: -2, w: 1})
    assert Counter(abs(x) for x in sample.diagonal() for _ in range(2)) == {0: 12, 3: 24, 6: 4}


def test_mass_and_light_projection():
    g = sp.Matrix([[1, 1, 0], [0, sp.I, 0], [0, 1, 1]])
    v = sp.Matrix([[1, 0], [0, 0], [0, 0]])
    h = sp.Matrix([[0, 0], [1, 0], [0, 1]])
    cases = {0: sp.zeros(3, 2), 1: v, 2: h}
    for r, singlets in cases.items():
        masses = [component_mass(g, singlets, m) for m in (3, 0, 6)]
        assert [x.rank() for x in masses] == [4, r, 4]
        assert [len(x.T.nullspace()) for x in masses] == [3, 7-r, 3]
        assert [len(x.nullspace()) for x in masses] == [0, 4-r, 0]
        for rank, higgs in cases.items():
            y = light_up(g, singlets, higgs, 0, 3, 0)
            assert y.shape == (3, 7-r) and y.rank() == rank
            assert light_up(g, singlets, higgs, 2, 3, 1) == sp.zeros(3, 3)
        # An infinitesimal broken transformation changes BOTH doublets.
        assert light_up(g, singlets, -singlets, -3, 3, 0) == sp.zeros(3, 7-r)
        assert light_up(g, singlets, h, 0, 3, 0) == light_up(g, singlets, h-singlets, -3, 3, 0)


def test_symbolic_quotient():
    coupling = sp.Matrix(3, 3, sp.symbols("g:9"))
    v = sp.Matrix(3, 2, sp.symbols("v:6"))
    h = sp.Matrix(3, 2, sp.symbols("h:6"))
    q, sigma = sp.symbols("q sigma", nonzero=True)
    left = sp.eye(3).row_join(-coupling * v / q).row_join(sp.zeros(3, 2))
    assert (left * component_mass(coupling, v, q)).applyfunc(sp.expand).is_zero_matrix
    projected = left * up_vertex(coupling, h, sigma)
    assert projected[:, :5] == sp.zeros(3, 5)
    want = coupling * (h - sigma * v / q) * EPS
    assert (projected[:, 5:] - want).applyfunc(sp.expand).is_zero_matrix

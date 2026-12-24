"""Level-2 roots and massless adjoints: lemma, and exact untwisted states of published models."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parents[1] / "agents/opus-5.5-high/scripts"))

import adjoint_theorem as at
import numpy as np


def test_two_states_for_each_charge_of_norm_one():
    assert at.lemma() == 47


def test_prediction_equals_count():
    rows = at.own()  # S5c, 32 rows of e6_next_class.json, exchange at rest and its control
    assert len(rows) == 35 and all(r["agrees"] for r in rows)
    assert rows[0]["predicted per plane"] == [0, 0, 1]
    assert rows[-2]["predicted per plane"] == [0, 0, 0] and rows[-2]["of level 2"] == 20
    assert rows[-1]["predicted per plane"] == [0, 0, 1]


def test_four_roots_when_a_root_is_orthogonal():
    """R6420 is false without its hypothesis: SU(4) with a clock and shift pair."""
    one, x, z = np.eye(2), np.array([[0, 1], [1, 0]]), np.diag([1, -1])
    clock, shift, cartan = np.kron(z, one), np.kron(x, one), np.kron(one, z) / 2
    raising = np.array([[0, 1], [0, 0]])
    found = {}
    for a in (one, z, x, x @ z):
        e = np.kron(a, raising)
        assert np.allclose(cartan @ e - e @ cartan, e)
        signs = tuple(int(np.sign(np.sum(t @ e @ t * e))) for t in (clock, shift))
        found[signs] = found.get(signs, 0) + 1
    assert found == {(1, 1): 1, (1, -1): 1, (-1, 1): 1, (-1, -1): 1}  # one gauge boson, 3 adjoints
    basis = [np.outer(np.eye(4)[i], np.eye(4)[j]) for i in range(4) for j in range(4) if i != j]
    charge = [np.sum((cartan @ e - e @ cartan) * e) for e in basis]
    assert charge.count(1) == 4 and charge.count(0) == 4  # four roots per charge, four orthogonal
    assert 2 * np.trace(cartan @ cartan) == 2  # embedding index, that is the level

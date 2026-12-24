"""Level-2 roots and massless adjoints: lemma, and exact untwisted states of published models."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parents[1] / "agents/opus-5.5-high/scripts"))

import adjoint_theorem as at


def test_two_states_for_each_charge_of_norm_one():
    assert at.lemma() == 47


def test_prediction_equals_count():
    rows = at.own()  # S5c, 32 rows of e6_next_class.json, exchange at rest and its control
    assert len(rows) == 35 and all(r["agrees"] for r in rows)
    assert rows[0]["predicted per plane"] == [0, 0, 1]
    assert rows[-2]["predicted per plane"] == [0, 0, 0] and rows[-2]["of level 2"] == 20
    assert rows[-1]["predicted per plane"] == [0, 0, 1]

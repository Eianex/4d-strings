"""Exact checks on the rounded 0b54a13c snapshot, no optimisation in CI."""

import json
from itertools import combinations
from pathlib import Path

import numpy as np
from agents.astra.scripts.mixed_closure import constraints
from sympy import Matrix

LAB, W, G, PIV, CERT, WITNESSES = json.loads(
    (Path(__file__).resolve().parents[1] / "agents/astra/mixed_closure.json").read_text()
)
W = np.array(W)
G = np.array(G, dtype=object)


def test_ladder_data():
    assert len(LAB) == 312 and len(set(map(tuple, LAB))) == 80
    assert all(len(set(t)) == len(t) == 3 and set(t) <= set(range(9)) for t in LAB)
    b = Matrix(G[:, PIV])
    assert b.is_positive_definite
    m = Matrix(G)
    dual = b.inv() * m
    assert all(m[:, i].dot(dual[:, i]) == 6 for i in range(len(LAB)))
    assert Matrix(W[PIV]).T * b.inv() * Matrix(W[PIV]) == 2 * Matrix.eye(4) / 3
    assert m.T * b.inv() * Matrix(W[PIV]) == Matrix(W)
    assert max(abs(W).sum(1)) == 2 and max(abs(W).flat) == 1
    keys = {(tuple(lab), tuple(g)) for lab, g in zip(LAB, G.T, strict=True)}
    assert len(keys) == 312
    for i, k in zip(*np.nonzero(W), strict=True):
        assert (tuple(LAB[i]), tuple(G[:, i] - 3 * int(W[i, k]) * W[PIV, k])) in keys


def test_separators():
    count = 0
    for t, c in zip(combinations(range(9), 5), CERT, strict=True):
        idx = [i for i, lab in enumerate(LAB) if set(lab) <= set(t)]
        y, z = c[:22], c[22:]
        assert y @ G.sum(1) > 0
        row = y @ G[:, idx]
        if z:
            count += 1
            h = constraints(LAB, W, G, idx, PIV).astype(object)
            assert min(z) >= 0
            row += z @ h
            # Explicit Cartan witness on the six borderline sets.
            den, *weights = WITNESSES[count - 1]
            assert den > 0 and min(weights) >= 0
            assert not any(G[:, idx] @ weights + den * G.sum(1))
        assert min(row) >= 0
    assert count == 6


def test_mixed_ray():
    base = [22, 45, 47, 49, 61, 92, 93, 125, 132, 150, 161, 188, 214, 228, 235, 273]
    ray = [14, 61, 125, 161, 180, 188, 235, 254, 307]
    x = [24 if i in (45, 61, 161, 188) else 12 for i in base]
    u = [2 if i == 61 else 1 for i in ray]
    assert not any(G[:, base] @ x + G.sum(1))
    assert not any(G[:, ray] @ u)
    assert sum(x) == 240 and sum(u) == 10
    on = sorted(set(base + ray))
    missing = set(range(9)).difference(*(LAB[i] for i in on))
    assert missing == {1, 4, 7} and sorted(missing) not in LAB
    for i, j in combinations(on, 2):
        if LAB[i] == LAB[j]:
            for k in range(4):
                assert not np.array_equal(abs(G[:, i] - G[:, j]), 3 * abs(W[PIV, k]))

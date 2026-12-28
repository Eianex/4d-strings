# ruff: noqa: E501
"""Focused tests of task origin-12.  Run: PYTHONPATH=src:agents/opus-5.5-high/scripts pytest -o addopts= agents/opus-5.5-high/scripts/origin12_test.py"""
from collections import Counter

import numpy as np
import pytest
from origin12_chain import bulk, triangles
from origin12_classes import stages
from origin12_norm import is_norm, study, swap_stage
from origin12_parent import fields, su37, verdict
from origin12_parent import triangles as rays


@pytest.fixture(scope="module")
def m1():
    return stages()  # asserts that the 186 + 10 signs of the spectrum and those of the exchange fit one homomorphism


def test_norms():
    # a^2 - a b + b^2 against the rule of the primes
    have = {a * a - a * b + b * b for a in range(-20, 21) for b in range(-20, 21)}
    assert all((n in have) == is_norm(n) for n in range(1, 60))


def test_m1_openings(m1):
    st = m1[0][1]
    s, X, im, sg = st.read()
    on = [c for c in triangles(X, 22) if all(im[i] == i and sg[i] == 1 for i in c)]
    assert len(on) == 4  # 2 and their conjugates
    for c in on:
        new, signs = bulk(st, X, c)
        q = new.read()[0]
        assert signs == (1, 1, 1)
        vec, hyp = len(q["roots"]) + 20, len(q["sc"]) // 4
        assert (len(q["ino"]), hyp - vec, len(q["tach"])) == (2, 244, 0)  # the gravitational anomaly of D = 6


def test_m1_classes(m1):
    names = [n for n, _ in m1]
    assert names[0] == "M1" and sorted(names[1:]) == ["end 200", "end 224"]
    a = study(m1[0][1])
    assert sum(v for k, v in a.items() if "norm of Q(w): {True}" in k) == 2
    b = study(dict(m1)["end 200"])
    assert sum(v for k, v in b.items() if "{True}" in k) == 2 and sum(v for k, v in b.items() if "{False}" in k) == 2
    assert study(dict(m1)["end 224"]) == Counter({"closed: no flat direction left": 4})


def test_su37_tied_planes():
    b, S = su37()
    _, P, R, lab, image, _ = fields(b, S)
    v = verdict(rays(P, lab), P, R, image)
    assert len(v["to a commuting ray"]) == 144
    assert np.abs(S @ S - np.eye(31)).max() < 1e-9


def test_su37_classes():
    a = study(swap_stage()[0][1])
    assert sum(v for k, v in a.items() if "projected norms ['1'], norm of Q(w): {False}" in k) == 3
    assert any("54 fields, 27 kept" in k and "m <= 3" in k for k in a)

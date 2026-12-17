"""core-45 (R800-R805): fast checks of the frame enumeration tools and of the stored results.

Only stored data (tests/data/core45.json, tests/data/core45_balanced.json) and small exact
computations; the class spectra themselves take minutes (scripts/core45_frames.py).
"""

from __future__ import annotations

import itertools
import json
import random
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

from strings4d import core_fortyfive as m45

F = Fraction
DATA = Path(__file__).parent / "data"


def _load(name):
    p = DATA / name
    if not p.exists():
        pytest.skip(f"{name} not stored")
    return json.loads(p.read_text())


def test_solve_mod_matches_brute_force():
    rng = random.Random(45)
    for _ in range(12):
        r, m = rng.randint(1, 3), rng.randint(1, 4)
        a = [[rng.randint(-5, 5) for _ in range(r)] for _ in range(m)]
        c = [rng.randint(0, 11) for _ in range(m)]
        brute = sorted(x for x in itertools.product(range(12), repeat=r)
                       if all(sum(p * q for p, q in zip(row, x, strict=True)) % 12 == ci % 12
                              for row, ci in zip(a, c, strict=True)))
        assert m45._solve_mod(a, c, 12) == brute
        assert len(m45._solve_mod(a, c, 6)) == m45._count_mod(a, [x % 6 for x in c], 6)
        c6 = [ci % 6 for ci in c]
        brute6 = [x for x in itertools.product(range(6), repeat=r)
                  if all(sum(p * q for p, q in zip(row, x, strict=True)) % 6 == ci
                         for row, ci in zip(a, c6, strict=True))]
        assert m45._count_mod(a, c6, 6) == len(brute6)


def test_snap_simplest_rational():
    assert m45.snap(4.222222318989954 + 1.8e-7j) == F(38, 9)
    assert m45.snap(1.000000049151365, 1000) == 1
    assert m45.snap(0.4444449047058103) == F(4, 9)
    assert m45.snap(-0.8888889572217484) == F(-8, 9)
    # the old rounding: a charge 1 + 5e-8 fails its 1e-8 test (the core-32 assertion)
    x = 1.000000049151365
    assert abs(float(F(x).limit_denominator(1000)) - x) > 1e-8


def _cartan(kind: str, n: int) -> np.ndarray:
    a = 2 * np.eye(n, dtype=int)
    if kind == "A":
        for i in range(n - 1):
            a[i, i + 1] = a[i + 1, i] = -1
    elif kind == "D":
        for i in range(n - 2):
            a[i, i + 1] = a[i + 1, i] = -1
        a[n - 3, n - 1] = a[n - 1, n - 3] = -1
    return a


def test_diagram_automorphisms():
    """D4 has the S3 of triality (6), A_n (n >= 2) and D_n (n >= 5) a Z2; two D4 factors give
    6 * 6 * 2 = 72 (with the swap). The -1 flip of core-17 is a Weyl element for D_2n."""
    assert len(m45._diagram_automorphisms(_cartan("D", 4))) == 6
    assert len(m45._diagram_automorphisms(_cartan("A", 5))) == 2
    assert len(m45._diagram_automorphisms(_cartan("D", 7))) == 2
    two = np.block([[_cartan("D", 4), np.zeros((4, 4), dtype=int)],
                    [np.zeros((4, 4), dtype=int), _cartan("D", 4)]])
    assert len(m45._diagram_automorphisms(two)) == 72


def test_r803_balanced_exact_certificate():
    """R803: the snapped A1 + D4 + E6 + E8 data are exact (integer Cartan matrices, integer
    Dynkin labels for all 377 chiral weights) and anomaly free."""
    raw = _load("core45_balanced.json")
    assert raw["factors"] == [["A5", 5], ["A2", 2], ["A1", 1], ["A2", 2], ["A1", 1]]
    assert len(raw["q"]) == 377
    cert = m45.exact_certificate(raw)
    assert cert == {"posdef": True, "cartan_integral": True, "labels_integral": True,
                    "bad_labels": 0, "states": 377}
    assert all(a in (None, 0) for a in raw["anomaly"])

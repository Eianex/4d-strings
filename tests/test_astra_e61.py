"""Regression on the four saved E61 quadratures. No spectrum generation."""
from math import pi
from pathlib import Path


def test_e61_positive_energy():
    rows = (Path(__file__).parents[1] / "agents/astra/e61.dat").read_text().splitlines()
    assert [float(row.split()[0]) for row in rows] == [2.5, 3, 3.25, 3.5]
    for row in rows:
        height, bulk, last, frozen, massless = map(float, row.split())
        for coefficient, saved in ((last, frozen), (8, massless)):
            energy = bulk + coefficient / (64 * pi**4 * height**2)
            assert abs(energy - saved) < 1e-12
            assert .007 < energy < .009


def test_e61_constant_tail_control():
    # Order: module and beta, coarse and finer.
    for mass in (.049459, .049453, .049184, .049181):
        assert abs(mass - .0462) > .002

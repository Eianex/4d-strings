"""Two-loop running of a2cubed content 28 (agents/opus-5.5-high/reports/local-a2cubed-two-loops.md)."""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parents[1] / "agents/opus-5.5-high/scripts"))

from a2cubed_two_loops import MSSM, OLD, Model  # noqa: E402
from a2cubed_two_loops_heavy import FLOORS, Heavy  # noqa: E402


def test_mssm_coefficients():
    """Martin and Vaughn, hep-ph/9311340, eq. (4.5), in the order (3, 2, Y)."""
    known = [[14, 9, 11 / 3], [24, 25, 3], [88 / 3, 9, 199 / 9]]
    assert np.allclose(MSSM[0], [-3, 1, 11])
    assert np.allclose(MSSM[1] - MSSM[2], known)


def test_window_at_one_and_two_loops():
    one = Model(loops=1, start=OLD, yukawa=False).window(masses=False)["x"]
    two = Model().window(masses=False)["x"]
    assert np.allclose(one, [10.012, 10.447], atol=0.01)
    assert np.allclose(two, [9.565, 10.354], atol=0.01)


def test_heavy_superpartners_need_a_light_sextet():
    assert abs(Heavy(1e9).solve()[0] - 1.80) < 0.02
    assert Heavy(1e9, floors=FLOORS["D"]).solve()[0] < 1e-3
    assert abs(Heavy(1e11, content={"6": 1, "T": 1}, floors=FLOORS["D"]).solve()[0] - 0.57) < 0.02

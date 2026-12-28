"""Directed 4D checks against zero-source traces and angular averages."""

import numpy as np
from agents.astra.scripts.four_energy import decompose, model, trace


def test_projected_trace():
    # nosusy_z3_masses.lam times eta factors and Im(tau), snapshot 258a0b7f.
    for index, reference in [
        (1005, [2968.444029520428, -149.35412250712227, -1181.6412995777273]),
        (1114, [4971.739392894315, -388.3474983768626, -3070.7325045413977]),
    ]:
        t = 0.19 + 1.07j
        z = trace(model(index), [1.01j, 0.25 + 1.01j, 0.5 + 1.01j, t, t + 1, -1 / t])
        np.testing.assert_allclose(z[:3], reference, rtol=0, atol=1e-7)
        np.testing.assert_allclose([z[4], z[5] * abs(t) ** 2], z[3], rtol=1e-9)


def test_four_energy():
    for index, total, off in [(1005, 9.775434, -49.012945), (1114, 37.650575, -104.577443)]:
        low = decompose(index, 12, 2.4, 4)
        high = decompose(index)
        assert abs(high["total"] - low["total"]) < 1e-5
        assert abs(high["total"] - total) < 1e-5 and abs(high["off"] - off) < 1e-5
        assert high["energy"] < 0 and high["massive"] > 0
        assert (high["massless"] < 0) == (index == 1005)

"""Two-point functions of e6_z6i_twopoint for all sectors: `function(S, a, k, fields)`."""

import e6_z6i_twopoint as tp
import numpy as np


def function(S, a, k, fields):
    """func(z, tau) -> (points, fields): (1/12) sum over the pairs."""
    if a == 1:
        r = fields[0][1]
        assert all(np.abs(f[1] - r).max() < 1e-9 for f in fields)
        odd = tp.Odd(S, k, [f[0] for f in fields], r, [f[2] for f in fields])
        # theta alone is supersymmetric: the pairs without h vanish for k = 0
        pairs = ((0, 1), (1, 0), (1, 1)) if k == 0 else ((0, 0), (0, 1), (1, 0), (1, 1))
        return lambda z, tau: odd.full(z, tau, pairs)
    raise NotImplementedError

"""R2424. Condition the inverse cubic theta ratio and split the image sum."""

from unittest.mock import patch

import numpy as np
from agents.astra.scripts.twisted_curvature import cell_nodes, curvature


def cusp_period(s):
    """Invert C/T near zero in the nome u=exp(2πi period/3)."""
    s = np.asarray(s, complex)
    if np.any((abs(s) == 0) | (abs(s) >= 0.02)):
        raise ValueError("outside the punctured cusp chart")
    u = s / 3
    for _ in range(4):
        u = s * (1 + 6 * u**3 + 6 * u**9 + 6 * u**12) / (3 + 3 * u**3 + 6 * u**6 + 6 * u**12)
    return 3 * np.log(u) / (2j * np.pi)


def inverse(kernel, original, s):
    small = abs(s) < 0.02
    period = np.empty_like(s, dtype=complex)
    if not small.all():
        period[~small], _ = original(s[~small])
    if small.any():
        period[small] = cusp_period(s[small])
    err = abs(kernel.ratio(period) - s)
    if not np.all(err < 1e-7 * abs(s)):
        raise ArithmeticError("relative period residual")
    return period, err


def images(kernel, tau, n, cuts, central):
    """Contributions to y v for vertical translations -1, 0, +1."""
    z, w = cell_nodes(tau, n, centered=True)
    rows = []
    for a in (-1, 0, 1):
        block = []
        for b in (-1, 0, 1):
            q = kernel.reduced(z + a * tau + b, tau)
            block.append(
                [
                    np.dot(curvature(q, k).real, w) * kernel.FAC / 3
                    for k in (cuts if a else [central] * len(cuts))
                ]
            )
        rows.append(np.sum(block, axis=0))
    return np.array(rows)


def run():
    import astra_ref19 as kernel

    original = kernel.modulus
    z, _ = cell_nodes(0.25 + 6j, 10, centered=True)
    p = kernel.plane(
        kernel.AL, kernel.WL, (z + 1)[:, None] * kernel.RHO, 0.25 + 6j, kernel.Z3, kernel.Z3
    )
    s = p[1] / p[0]
    for f in (original, lambda s: inverse(kernel, original, s)):
        _, err = f(s)
        print("period", max(err), max(err / abs(s)))
    with patch.object(kernel, "modulus", lambda s: inverse(kernel, original, s)):
        for n, count, cuts, central, heights in [
            (6, 3, [8, 12], 7, [5, 6, 7]),
            (8, 3, [8, 12], 7, [5, 6, 7]),
            (8, 6, [12, 14], 8, [4, 5, 6, 7]),
            (8, 3, [12, 14], 8, [7.25]),
        ]:
            for y in heights:
                v = np.mean(
                    [
                        images(kernel, x + 1j * y, n, cuts, central)
                        for x in (np.arange(count) + 0.5) / (2 * count)
                    ],
                    axis=0,
                )
                print(y, n, count, v, v.sum(axis=0), flush=True)


if __name__ == "__main__":
    run()

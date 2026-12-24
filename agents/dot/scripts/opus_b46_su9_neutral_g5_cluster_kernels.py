"""Numerical controls for the scaled Cauchy bank at a three-branch collision."""

from collections import Counter
from fractions import Fraction as F
from itertools import product

import numpy as np
from flint import arb, ctx
from opus_b46_su9_neutral_g5_cauchy_table import recurrence, table


def reference(lam, degree):
    """Exact beta integral for the local equilateral cubic z³−1."""
    a = arb(degree + 1) / 3
    b = 1 - arb(lam.numerator) / lam.denominator
    assert a > 0 and b > 0 and a + b < 1
    return (
        arb.pi()
        * a.gamma()
        * b.gamma()
        * (1 - a - b).gamma()
        / (3 * (1 - a).gamma() * (1 - b).gamma() * (a + b).gamma())
    )


def logarithms():
    """Exact angular selection and signed homogeneous residues."""
    census = Counter()
    log = {}
    for m, n, p, ell in product(range(6), range(10), range(5), range(9)):
        aa, cc = m + p, n + ell
        growth = {"remote": 0, "A": 1 - aa, "C": 3 - cc, "AC": 5 - aa - cc}
        k = max(growth.values())
        ties = tuple(a for a in growth if growth[a] == k)
        census[ties] += 1
        if len(ties) != 3 or m + n - p - ell - 1 != 0:
            continue
        assert k == 0 and (aa, cc) in ((1, 4), (2, 3))
        d = m - p
        if d >= 1:
            h = cc - 3 + d - 1
            sign = 1
        else:
            h = aa - 1 - d
            sign = -1
        assert h > 0
        log[m, n, p, ell] = F(sign, h)
    assert census == {
        ("remote",): 2160,
        ("A",): 75,
        ("C",): 144,
        ("AC",): 30,
        ("remote", "A"): 150,
        ("remote", "C"): 96,
        ("C", "AC"): 18,
        ("A", "AC"): 5,
        ("remote", "C", "AC"): 12,
        ("remote", "A", "AC"): 10,
    }
    assert log == {
        (0, 3, 1, 1): F(-1),
        (1, 2, 0, 2): F(1),
        (0, 3, 2, 0): F(-1, 3),
        (1, 2, 1, 1): F(-1),
        (2, 1, 0, 2): F(1),
    }
    print("Census", dict(census), "exact logs", log, flush=True)
    return log


def main():
    log = logarithms()
    ctx.dps = 45
    expected = [reference(F(1, 2), 0), reference(F(5, 6), 0), reference(F(5, 6), 1)]
    print("Local exact Grams, in balls:", [str(t) for t in expected], flush=True)
    reference_values = np.array([float(t) for t in expected])
    remote = np.array([-2, -1.7, -1.4, -1.1, -0.7, 0.65, 0.95, 1.3, 1.8])
    xi = np.exp(2j * np.pi * np.arange(3) / 3)
    const = np.prod(abs(remote))
    assert const > 0
    previous = None
    for radius in (1 / 8, 1 / 16, 1 / 32, 1 / 64, 1 / 128, 1 / 256):
        q = radius * np.exp(1j * np.pi / 11)
        K, A, C, endpoint = table(np.r_[q * xi, remote], order=24, panels=12, cheb=80)
        scaled_log = np.array([K[ind] for ind in log]) * const ** (8 / 3) / (2 * np.pi) ** 2
        if previous is not None:
            numeric_slope = (scaled_log - previous) / np.log(2)
        previous = scaled_log
        test = recurrence(K, A, C)
        for h, gram in ((1, A), (3, C)):
            d = np.array([radius ** (h / 2) / q**i if 2 * i < h else 1 for i in range(len(gram))])
            scaled = d[:, None] * gram * d[None, :].conj()
            asymptotic = scaled[: (h + 1) // 2, (h + 1) // 2 :]
            # The separate matrices are still numerical at finite q.
            eig = np.linalg.eigvalsh((scaled + scaled.conj().T) / 2)
            cond = np.linalg.cond(gram)
            scaled_cond = eig[-1] / eig[0]
            print(
                f"  G{h}: raw cond {cond:.4g}, scaled {scaled_cond:.4g}, "
                f"mixed norm {np.linalg.norm(asymptotic):.4g}"
            )
            assert eig[0] > 0

        grams = np.array(
            [
                radius * const * A[0, 0],
                radius**3 * const ** (5 / 3) * C[0, 0],
                radius * const ** (5 / 3) * C[1, 1],
            ]
        )
        zero = q * radius**4 * const ** (8 / 3) * K[0, 0, 0, 0]
        km, kc = radius**4 * const ** (8 / 3) * np.array([K[1, 0, 0, 0], K[0, 1, 0, 0]])
        err = max(abs(grams / reference_values - 1))
        print(
            f"{radius:g}: Gram rel {err:.6g}, zero {abs(zero):.6g}, "
            f"crosses {km:.8g} {kc:.8g}, recurrence {test:.3g}, "
            f"endpoint {endpoint:.3g}",
            flush=True,
        )
    targets = np.array([float(v) for v in log.values()])
    print("Last doubling of log radius, slope:", numeric_slope, "exact:", targets)
    assert max(abs(numeric_slope - targets)) < 0.13
    # This is a finite floating-point control, not a radial or tail bound.
    assert err < 0.08
    assert test < 3e-8
    assert abs(zero) < 0.1 * abs(reference_values[0] * reference_values[1])
    assert abs((km - kc) / (reference_values[0] * reference_values[1]) - 1) < 0.08


if __name__ == "__main__":
    main()

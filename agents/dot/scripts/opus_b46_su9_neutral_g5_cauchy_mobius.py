"""Covariance of the fixed-branch unregulated Cauchy and Gram moments."""

import argparse
from pathlib import Path

import numpy as np
from numpy.polynomial import Polynomial
from opus_b46_su9_neutral_g5_cauchy_table import recurrence, table
from opus_b46_su9_neutral_g5_fibre_fixture import branches


def representation(degree, abc):
    a, b, c, d = abc
    x = Polynomial([b, a])
    y = Polynomial([d, c])
    out = np.zeros((degree + 1, degree + 1), dtype=complex)
    for k in range(degree + 1):
        p = x**k * y ** (degree - k)
        out[k, : len(p.coef)] = p.coef
    return out


def transport(branch, K, A, C, abc):
    a, b, c, d = abc
    determinant = a * d - b * c
    den = c * branch + d
    assert determinant and np.all(den != 0)
    product = np.prod(abs(den))
    M4, M5, M8, M9 = (representation(n, abc) for n in (4, 5, 8, 9))
    newK = (
        np.einsum("am,bn,ip,jq,mnpq->abij", M5, M9, M4.conj(), M8.conj(), K, optimize=True)
        * abs(determinant) ** (-28)
        * product ** (8 / 3)
        / determinant
    )
    newA = (M4 @ A @ M4.conj().T) * abs(determinant) ** (-10) * product
    newC = (M8 @ C @ M8.conj().T) * abs(determinant) ** (-18) * product ** (5 / 3)
    return (a * branch + b) / den, newK, newA, newC


def error(x, y):
    return float(np.linalg.norm(x - y) / np.linalg.norm(y))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--save", type=Path)
    args = parser.parse_args()
    Z = np.array([complex(float(b.real.mid()), float(b.imag.mid())) for b in branches()])
    K, A, C, _ = table(Z, 26, 9, 112, angle=0)
    transforms = (
        (1 + 0.07j, 0.03 - 0.04j, 0.21 + 0.08j, 1),
        (1 - 0.04j, -0.05 + 0.06j, -0.16 + 0.14j, 1),
    )
    stats = []
    for abc in transforms:
        B, T, U, V = transport(Z, K, A, C, abc)
        T1, U1, V1, _ = table(B, 32, 10, 124, angle=0.13)
        errors = [error(x, y) for x, y in ((T, T1), (U, U1), (V, V1))]
        stats.append(errors + [recurrence(T, U, V)])
        assert max(stats[-1]) < 1e-8, stats[-1]
        print("Relative K, A, C errors and transported recurrence:", stats[-1], flush=True)
    if args.save:
        import json

        args.save.write_text(json.dumps({"relative_errors": stats}) + "\n")


if __name__ == "__main__":
    main()

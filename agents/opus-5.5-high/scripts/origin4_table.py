# ruff: noqa: E501
"""Counting by dimension for origin-4: what depends on D in the mechanisms A, B and C, and what each extra principle leaves.  Exact, seconds.

n = D/2 - 1 space planes, k = 4 - n right internal planes.  `meet`: dimension in which two world-sheets meet, 2 + 2 - D (negative: they miss).
`dual`: world-volume dimension of the magnetic source of B, D - 4 (0 = instanton, B dual to a scalar).  `anomalous`: power of F in the one-loop
partner X_(D-2) of B, equal to n; only n = 1 is a mass term B F and a D term.  `parity`: sign of the internal index under charge conjugation, (-1)^k.
linear(): size of the charge sum X_2 (D = 4) in our spectra.   Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE
"""

import numpy as np

C_FORM = {4}  # net quark doublets, colour without excess, quark and antiquark differ at equal handedness (origin-2, origin-review)
P_FORM = {4, 6, 10}  # the two hands of the quark differ, colour without excess (origin-review R8382, R8383; D = 2 not decided there)


def row(D):
    n, k = D // 2 - 1, 5 - D // 2
    return {"D": D, "n": n, "k": k, "meet": 4 - D, "dual": D - 4, "anomalous": n, "parity": (-1) ** k, "C violation possible": k % 2 == 1,
            "C violation with spacetime supersymmetry": k % 2 == 1 and k > 1, "quarks, C form": D in C_FORM, "quarks, P form": D in P_FORM, "D <= 4": D <= 4}


def cpt():
    """Handedness in space and in the internal planes of a right spinor (product of four signs + ): both change by (-1)^n = (-1)^k."""
    return all((-1) ** (D // 2 - 1) == (-1) ** (5 - D // 2) for D in range(2, 11, 2))


def linear():
    from origin3_law import m1_model, su3_seven, t3_model

    z = np.random.default_rng(2).normal(size=(6, 21)) / 2
    for i in range(0, 21, 3):
        z[:, i : i + 3] -= z[:, i : i + 3].mean(1, keepdims=True)
    return {"T3": float(np.abs(t3_model()[0][1]).max()), "SU(3)^7": float(np.abs(su3_seven(z)[0][1]).max()), "M1": float(np.abs(m1_model()[0][1]).max())}


def growing_sets(c):
    """(untwisted large directions, large planes) with at most three large space directions, c = c_j of the planes."""
    planes = sum(x > 0 for x in c)
    return [(a, b) for a in range(4) for b in range(planes + 1) if a + 2 * b <= 3]


def cyclic_rule():
    """Literal exchange with equal numbers of cycles of each length d | N on the 24 left directions: D - 2 = 24 / (sum of the divisors of N)."""
    return {N: 2 + 24 // sum(d for d in range(1, N + 1) if N % d == 0) for N in (1, 2, 3, 6)}


if __name__ == "__main__":
    for D in range(2, 11, 2):
        print(row(D))
    print("CPT = internal parity:", cpt())
    print("linear charge sum:", linear())
    print("large sets with three planes that can grow:", growing_sets([3, 3, 6]), " frozen:", growing_sets([0, 0, 0]))
    print("literal exchange, primes 2 and 3, N: D =", cyclic_rule())

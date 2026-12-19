"""Contract the non-real reflection-fixed W18 branch fibre in interval arithmetic."""

import argparse
import json
from itertools import product
from pathlib import Path

import numpy as np
from flint import acb, arb, ctx
from opus_b46_su9_neutral_g5_branch_reflection import branch_g
from opus_b46_su9_neutral_g5_fibre_fixture import branches, coordinates
from opus_b46_su9_neutral_g5_joint_ball import mul_error, tensor
from opus_b46_su9_neutral_g5_right_pair_ball import deserialize, serialize

IPOW = (acb(1), acb(0, 1), acb(-1), acb(0, -1))


def real_tensor(T, exponent, factor=1):
    """The anti-linear symmetry proves each corrected axis coefficient real."""
    T = T.copy()
    for ind in np.ndindex(*T.shape):
        w = T[ind] * factor * IPOW[exponent(ind) % 4]
        assert w.imag.contains(0), (ind, w)
        T[ind] = acb(w.real)
    return T


def certify(L, R, K, C, g):
    # Both crossed kernels are equal, and R is symmetric within each species.
    # Only the exchange-even part of L survives.
    phase = acb(arb(3).sqrt() / 2, arb(1) / 2)
    L = (L + L.transpose(2, 3, 0, 1, 4, 5)) / 2
    assert (L.shape, R.shape, K.shape, C.shape) == (
        (6, 10, 6, 10, 9, 9),
        (5, 9, 5, 9, 9, 9),
        (6, 10, 5, 9),
        (9, 9),
    )
    L = real_tensor(L, sum, 1 / g).reshape(60, 60, 9, 9)
    R = real_tensor(R, sum, phase).reshape(45, 45, 9, 9)
    # a = i u, c = i v converts reflected conjugation to conjugation.
    # Each crossed denominator contributes 1/i, hence the minus sign.
    K = real_tensor(K, lambda q: 1 - q[0] - q[1] + q[2] + q[3]).reshape(60, 45)
    C = real_tensor(C, lambda q: q[1] - q[0])
    return -mul_error(L, R, K, C).real


def check_rotation():
    # Synthetic sparse algebra check of all 4^4 kernel phase residue combinations.
    for a, c, u, v in product(range(4), repeat=4):
        assert IPOW[(a + c) % 4] * IPOW[(-u - v) % 4] * IPOW[(1 - a - c + u + v) % 4] == IPOW[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--save", type=Path)
    parser.add_argument("--interleaved", action="store_true")
    parser.add_argument("--kernel-directory", type=Path)
    args = parser.parse_args()
    ctx.prec = 200
    check_rotation()
    d = args.directory
    data = json.loads(((args.kernel_directory or d) / "kernel-ball.json").read_text())
    K = np.array(deserialize(data["K"])[0], dtype=object).reshape(6, 10, 5, 9)
    C = np.array(deserialize(data["C"]), dtype=object)
    b = branches(args.interleaved)
    orient = (b[0] - b[11]).real * (b[1] - b[10]).real
    assert not orient.contains(0)
    sign = 1 if orient > 0 else -1
    j = certify(
        tensor(d / "left-ball.json.gz"),
        tensor(d / "right-ball.json.gz"),
        K,
        C,
        branch_g(b),
    )
    print("Normalized phase-removed fibre", j, "density sign proxy", sign * j, flush=True)
    if args.save:
        args.save.write_text(
            json.dumps(
                {
                    "source_physical": "8a7f6b8",
                    "branches": [[str(x), str(y)] for x, y in coordinates(args.interleaved)],
                    "I_over_g_phase_removed": serialize([[acb(j)]])[0][0],
                    "orientation": sign,
                    "scope": "Fixed-branch ordinary integral, not branch-integrated.",
                },
                indent=2,
            )
            + "\n"
        )


if __name__ == "__main__":
    main()

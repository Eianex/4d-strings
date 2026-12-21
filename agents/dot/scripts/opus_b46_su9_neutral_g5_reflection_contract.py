"""Contract the phase-fixed W18 fibre using the exact reflection identities."""

import argparse
import json
from pathlib import Path

import numpy as np
from flint import acb, arb, ctx
from opus_b46_su9_neutral_g5_joint_ball import mul_error, tensor
from opus_b46_su9_neutral_g5_right_pair_ball import deserialize, serialize


def real_fibre(left, right, K, C):
    # The reflected left numerator equals the exchanged-pairs numerator.
    # After pair symmetrization only its globally even part contributes.
    parity = np.indices(left.shape).sum(axis=0) % 2
    exchange = left.transpose(2, 3, 0, 1, 4, 5)
    assert all(x.overlaps(y) for x, y in zip(left[parity == 0], exchange[parity == 0], strict=True))
    assert all(
        x.overlaps(-y) for x, y in zip(left[parity == 1], exchange[parity == 1], strict=True)
    )
    L = (left + exchange) / 2
    L[parity == 1] = acb(0)

    # In the right block the even part is a real polynomial times exp(-i*pi/6).
    zeta = acb(arb(3).sqrt() / 2, arb(1) / 2)
    R = np.vectorize(lambda a: zeta * a)(right)
    parity = np.indices(R.shape).sum(axis=0) % 2
    assert all(x.imag.contains(0) for x in R[parity == 0])
    assert all(x.real.contains(0) for x in R[parity == 1])
    R[parity == 1] = acb(0)
    R = np.vectorize(lambda a: acb(a.real))(R)
    value = mul_error(L.reshape(60, 60, 9, 9), R.reshape(45, 45, 9, 9), K, C)
    assert not value.real.contains(0) and value.imag.contains(0)
    return value.real


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--left", type=Path, required=True)
    parser.add_argument("--right", type=Path, required=True)
    parser.add_argument("--kernel", type=Path, required=True)
    parser.add_argument("--save", type=Path)
    args = parser.parse_args()
    ctx.prec = 220
    left, right = map(tensor, (args.left, args.right))
    d = json.loads(args.kernel.read_text())
    K = np.array(deserialize(d["K"])[0], dtype=object).reshape(60, 45)
    C = np.array(deserialize(d["C"]), dtype=object)
    z = real_fibre(left, right, K, C)
    print("Real factor of the phase-fixed normalized fibre:", z, flush=True)
    if args.save:
        args.save.write_text(json.dumps(serialize([[acb(z)]])) + "\n")


if __name__ == "__main__":
    main()

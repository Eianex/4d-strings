"""Verify the stored signed intervals and a separated path between opposite signs."""

import argparse
import json
from fractions import Fraction as F
from pathlib import Path

from opus_b46_su9_neutral_g5_fibre_fixture import coordinates


def decode(pair):
    return tuple(F(n) * F(2) ** e for n, e in pair)


def reflected(B):
    return tuple((-x, y) for x, y in B[::-1])


def sign_proxy(path, interleaved=False):
    data = json.loads(path.read_text())
    B = coordinates(interleaved)
    assert tuple(tuple(map(F, z)) for z in data["branches"]) == B
    assert data["source_physical"] == "8a7f6b8"
    assert B == reflected(B)
    x = (B[0][0] - B[11][0]) * (B[1][0] - B[10][0])
    assert x != 0
    orient = 1 if x > 0 else -1
    assert orient == data["orientation"]
    real, imag = data["I_over_g_phase_removed"]
    a, b = decode(real)
    assert decode(imag) == (F(0), F(0))
    return (a, b) if orient == 1 else (-b, -a)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("negative", type=Path)
    parser.add_argument("--interleaved", type=Path)
    args = parser.parse_args()
    base = Path(__file__).resolve().parents[1] / "data"
    original = json.loads((base / "opus_b46_su9_g5_ordinary_joint_fibre_ball.json").read_text())
    assert original["six_exact_phase"] == "exp(i*pi/6)"
    j0, j1 = decode(original["six_real_factor"][0])
    assert 0 < j0 <= j1
    n0, n1 = sign_proxy(args.negative)
    assert n0 <= n1 < 0

    # Along the straight path, all neighbour real differences are positive
    # convex combinations. Both first real coordinates stay negative.
    A = tuple((F(2 * j - 11, 20), F(0)) for j in range(12))
    B = coordinates()
    for Z in (A, B):
        assert Z == reflected(Z) and Z[0][0] < Z[1][0] < 0
        assert all(x < w for (x, y), (w, z) in zip(Z[:-1], Z[1:], strict=True))
    print("Opposite signs; a separated reflection-fixed segment joins the two fibres.")
    if args.interleaved:
        assert sorted(B) == sorted(coordinates(True)) and B != coordinates(True)
        p0, p1 = sign_proxy(args.interleaved, interleaved=True)
        assert 0 < p0 <= p1
        print("The interleaved labeling of the same complex points is strictly positive.")


if __name__ == "__main__":
    main()

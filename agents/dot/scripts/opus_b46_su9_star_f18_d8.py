"""Repair d7 and d8 successively at the two quadratic roots."""

import argparse
import json
from pathlib import Path

from opus_b46_su9_star_f10_d2 import K, coeff, extend, matrix_map, solver
from opus_b46_su9_star_f12_channels import Series, point, w6_rows
from opus_b46_su9_star_f15_d5 import d2_response, from_fixture
from opus_b46_su9_star_f15_higher import long_maps, short_struct, structural_long
from opus_b46_su9_star_f17_d7 import PIVOTS
from opus_b46_su9_star_w17 import threshold_leaf_jets


def rows6(data, R, ds, m, n):
    S = Series(*data[:3], ds[: n - 1], n, parameters=R, modulus=m)
    w = w6_rows(S)
    return [[x.rem(m) for x in coeff(S, w, k)] for k in range(n + 1)]


def encode(v):
    return {str(k[0]): [str(x) for x in K.convert(c).to_list()] for k, c in v.items()}


def promote(seed, output=None):
    cal = point()
    data, args, W9, _ = cal
    _, R, ds, m = from_fixture(seed, order=16, calibration=cal)
    N, D = d2_response(cal, PIVOTS)
    ds_map = matrix_map(N, R)
    fix = solver(D, R)
    payload = json.loads(seed.read_text())
    for k in (7, 8):
        n = k + 4
        b = rows6(data, R, ds, m, n)
        assert not any(v for r in b[:-1] for v in r)
        assert [i for i, x in enumerate(b[-1]) if x] == list(range(18))
        y = fix([-x for x in b[-1]])
        assert all(y)
        payload[f"free_d{k}"] = {str(j): encode(u) for j, u in zip(PIVOTS, y, strict=True)}
        print(f"W6 d{k} repair in fixed rank-four image", flush=True)
        ds = ds[:k]
        ds[-1] = [a + x for a, x in zip(ds[-1], ds_map(y), strict=True)]
        extend(data, args, R, ds, k + 5, W9, modulus=m)
        assert not any(v for r in rows6(data, R, ds, m, n) for v in r)
        print(f"Neutral t^{k + 5} and all W6 through t^{n} verified", flush=True)
    threshold_leaf_jets(data, R, ds, m)
    if output is not None:
        output.write_text(json.dumps(payload, separators=(",", ":")) + chr(10))
    return data, R, ds, m


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--check", choices=("raw", "all", "short", "maps", "long", "map-enumerate"), default="all"
    )
    parser.add_argument("--fixture", type=Path)
    parser.add_argument("--write-fixture", type=Path)
    args = parser.parse_args()
    file = Path(__file__).resolve().parents[1] / "data" / "opus_b46_su9_f14_seed.json"
    vals = (
        from_fixture(args.fixture, order=18) if args.fixture else promote(file, args.write_fixture)
    )
    if args.check in ("all", "short"):
        short_struct(*vals, 18)
    if args.check in ("all", "maps", "long"):
        # In a physical internal map X/C antisymmetrizes the three
        # input legs. A mixed exterior product of three U-preserving
        # words preserves N=Lambda²U wedge H, as does A3^-1; both C
        # annihilate N. The flag checks are inside structural_long.
        structural_long(*vals, 18)
        print(
            "Long antisymmetrized internal and terminal maps preserve the required flag", flush=True
        )
    if args.check == "map-enumerate":
        long_maps(*vals, 18)


if __name__ == "__main__":
    main()

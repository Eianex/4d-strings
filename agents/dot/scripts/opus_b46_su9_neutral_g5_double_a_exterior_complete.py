"""Contract the complete AA leaders against the certified C period Gram."""

import argparse
import gzip
import json
from fractions import Fraction as F
from itertools import product
from pathlib import Path

from flint import acb, acb_mat, arb, fmpq, fmpq_mat
from opus_b46_su9_neutral_g5_axial_node_moment import precise_c_gram
from opus_b46_su9_neutral_g5_crossed_exterior_grid import inverse
from opus_b46_su9_neutral_g5_cubic_gram import rat
from opus_b46_su9_neutral_g5_double_a_exterior_left import (
    AX_PAIRS,
    DATA,
    GRID_C,
    GRID_D,
    OFF,
    axial_transform,
    evaluate,
    load,
    tensor,
)

RIGHT_OFF = ((83, 80, 89, 97), (93, 101, 109, 113), (63, 82, 107, 127), (101, 76, 13, 73))


def read(path):
    ans = {}
    for f in sorted(path.glob("right-*.jsonl.gz")):
        with gzip.open(f, "rt") as rows:
            for key, v in map(json.loads, rows):
                key = tuple(key)
                assert key not in ans
                ans[key] = tuple(map(F, v))
    expected = {
        (a, b, *xy) for a, b, xy in product(GRID_C[:7], GRID_D[:7], AX_PAIRS)
    } | set(RIGHT_OFF)
    assert ans.keys() == expected
    return ans


def right_tensor(d):
    ex, IZ = axial_transform()
    c0, d0 = GRID_C[:7], GRID_D[:7]
    P, Q = inverse(c0), inverse(d0)
    tab = {
        (a, b): IZ * fmpq_mat([[fmpq(str(v)) for v in d[a, b, x, y]] for x, y in AX_PAIRS])
        for a, b in product(c0, d0)
    }
    out = []
    for h in range(4):
        T = {}
        for k, (i, j) in enumerate(ex):
            M = P * fmpq_mat([[tab[a, b][k, h] for b in d0] for a in c0]) * Q.transpose()
            for m, n in product(range(7), repeat=2):
                v = M[m, n]
                if v:
                    T[m, n, i, j] = F(str(v))
        out.append(T)
    return out


def contract(directory):
    d = read(directory)
    R = right_tensor(d)
    for k in RIGHT_OFF:
        assert tuple(evaluate(T, k) for T in R) == d[k], k
    rows = load(directory)
    L = tensor(rows)
    assert all(not (m == n == -1) for (m, n, _, _) in L)
    assert all(evaluate(L, k) == rows[k] for k in OFF)
    C = precise_c_gram()
    G = acb_mat([[C[i, j] for j in range(7)] for i in range(7)])
    D = arb(3).sqrt()
    ans = []
    for h in (0, 2):
        out = acb(0)
        for p, q in product(range(7), repeat=2):
            T = acb_mat(
                [
                    [
                        acb(
                            rat(R[h].get((p, q, min(i, j), max(i, j)), F(0))),
                            -D * rat(R[h + 1].get((p, q, min(i, j), max(i, j)), F(0))),
                        )
                        for j in range(7)
                    ]
                    for i in range(7)
                ]
            )
            M = G * T * G.transpose()
            out += sum(
                rat(v) * (1 if i == j else 2) * C[m, p] * C[n, q] * M[i, j]
                for (m, n, i, j), v in L.items()
            )
        ans.append(out)
    det = (ans[0].conjugate() * ans[1]).imag
    print(
        "AA exact right support",
        tuple(map(len, R)),
        "left",
        len(L),
        "four off-grid controls",
        flush=True,
    )
    print(
        "AA right vectors contracted through all four external ordinarios",
        *ans,
        "det",
        det,
        flush=True,
    )
    assert not det.contains(0)

    assert det > arb("1.4107e52") and det < arb("1.4108e52")
    return ans


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", nargs="?", default=DATA, type=Path)
    args = parser.parse_args()
    contract(args.directory)


if __name__ == "__main__":
    main()

"""Exact SM-index decision for the 44-vector monodromy-4 representative."""

import argparse
import pickle
from collections import Counter
from concurrent.futures import ProcessPoolExecutor

import sympy as sp
from opus_e6_mixed_hypercharge import affine_forms, possible
from opus_e6_repetition_embeddings import one
from opus_e6_repetition_hypercharge import multiplets, signed_index


def audit(j):
    a, spec, gram, F = j
    gross = sum(n for S in spec.values() for (q, r, p), n in S.items() if r[0] == -sp.S.Half)
    assert gross == 420 and tuple(sum(S.values()) for S in spec.values()) == (
        640,
        162,
        0,
        716,
        0,
        162,
    )
    a, groups, tested, _, best, good = one(j, expected_roots=30)
    assert sorted((r, k) for r, k, _ in groups) == [(2, 1)] + [(2, 2)] * 4
    assert tested == 2640 and best == 0 and len(good) == 45
    count = Counter()
    sols = []
    nodes = 0
    for C, W, ix in good:
        width, out = multiplets(j, groups, C, W, expected_gross=gross)
        cs = affine_forms(signed_index(out), width)
        if cs is None:
            count["first moment fail"] += 1
            continue
        ok, n = possible(cs)
        nodes += n
        count["SM Y" if ok else "full index fail"] += 1
        if ok:
            sols.append((C, W))
    assert count == {"SM Y": 39, "first moment fail": 6}
    print(a, "result", tested, len(good), count, nodes, flush=True)
    return (a, groups, tested, good, count, nodes, sols)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("input", help="trusted local output of opus_e6_monodromy4_toral.py")
    parser.add_argument("--output", help="optional trusted local diagnostic pickle")
    args = parser.parse_args()
    with open(args.input, "rb") as f:
        data = pickle.load(f)
    assert len(data) == 8
    with ProcessPoolExecutor(max_workers=8) as p:
        result = list(p.map(audit, data))
    if args.output:
        with open(args.output, "wb") as f:
            pickle.dump(result, f)
    assert sum((r[4] for r in result), Counter()) == {"SM Y": 312, "first moment fail": 48}
    print(
        "total",
        sum(r[2] for r in result),
        sum(len(r[3]) for r in result),
        sum((r[4] for r in result), Counter()),
        sum(r[5] for r in result),
        flush=True,
    )

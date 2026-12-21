"""Leading left Szegő coefficients for all colourful triple/ordinary masks."""

import argparse
import json
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
from random import Random

import numpy as np
import opus_b46_su9_neutral_g5_crossed_exterior as ref
from opus_b46_su9_neutral_g5_confluent_exterior import PAIRS, clusters, recipes

M = (3, 7, 11, 15, 16, 17)
X, Y = frozenset((3, 17)), frozenset((7, 16))
WEIGHTS = (F(3, 2), 1, F(3, 2), 2, F(7, 2), 5, F(15, 2))


def masks():
    seq, _ = clusters()
    fs = seq[:12]
    for T in product(fs[:4], fs[4:8], fs[8:12]):
        for n in range(7):
            for m in combinations(M, n):
                S = frozenset((*T, *m))
                q = frozenset(i for i, j in enumerate(seq) if j in S)
                yield T, m, S, q


def coordinate(seed, p):
    rng = Random(seed)
    xx = rng.sample(range(1, p), 35)
    return (0, *xx[:17]), tuple(xx[17:])


def coefficient(q, terms, p, seed):
    U, V = coordinate(seed, p)
    values = []
    for i, j in PAIRS:
        if i in q and j in q:
            v = U[i] - U[j]
        elif i in q:
            v = -V[j]
        elif j in q:
            v = V[i]
        else:
            v = V[i] - V[j]
        assert v % p
        values.append(v)
    # Pair-exponent ranges are small; no per-term inversions.
    powers = [{e: pow(v, e, p) for e in POWERS} for v in values]
    result = 0
    for s, terms0 in terms:
        a = s
        for pos, k in terms0:
            a = a * powers[pos][k] % p
        result += a
    return result % p


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path)
    opt = parser.parse_args()
    ref.init(True)
    _, _, L, _ = ref.STATE
    rec = recipes()
    perms = list(masks())
    D = np.array(
        [[int(i in q and j in q) for i, j in PAIRS] for _, _, _, q in perms], dtype=np.int16
    )
    assert max(sum(abs(e) for e in row) for row in rec) < 2**15
    V = np.array(list(rec), dtype=np.int16)
    orders = D @ V.T
    compiled = [(v, tuple((i, k) for i, k in enumerate(e) if k)) for e, v in rec.items()]
    counts = Counter()
    out = []
    for run, (T, m, S, q) in enumerate(perms):
        v = int(orders[run].min())
        h = v + len(S) + sum(L[i][j] for i, j in combinations(sorted(S), 2))
        expected = WEIGHTS[len(m)] - int(X <= S) - int(Y <= S)
        assert h == expected, (T, m, h, expected)
        active = [compiled[k] for k, n in enumerate(orders[run]) if n == v]
        witnesses = [coefficient(q, active, p, seed) for p, seed in ((1009, 5019), (1021, 6519))]
        counts[len(m), any(witnesses)] += 1
        if not any(witnesses):
            witnesses.extend(
                coefficient(q, active, p, seed) for p, seed in ((1009, 7529), (1021, 8529))
            )
        out.append([T, m, str(h), v, len(active), witnesses])
    print("Charge floors/numerator minima compared", len(perms), flush=True)
    print("First two controls", sorted(counts.items()), flush=True)
    print("Nonzero leading valuations", sum(any(z[-1]) for z in out), "/", len(out), flush=True)
    print("Unresolved", [z[:4] for z in out if not any(z[-1])], flush=True)
    assert len(out) == 4096 and all(any(z[-1]) for z in out)
    if opt.out:
        opt.out.write_text("".join(json.dumps(z, separators=(",", ":")) + "\n" for z in out))


POWERS = tuple(sorted({e for k in recipes() for e in k if e}))


if __name__ == "__main__":
    main()

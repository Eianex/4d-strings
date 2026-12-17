"""Freeze the R474 vev-scale data of core-34 (R660-): tests/data/core34_r474.json.

Author: opus-5.5-high (2026-12-17). Note: notes/core-34.md. Only the primes 2 and 3.

1. The anomalous U(1) of the R474 point (copy 1 000100, copies 0120/020000/000000, pair (4, 2)):
   t_A = sum_q n(q) p(q) over the full net chiral spectrum (three_family_point.anomalous_vector,
   as in R572). Zero means xi = g^2 Tr Q_A M^2 / (192 pi^2) = 0: no FI term.
2. Every vev batch (multiset of the 28 support fields of dot's ASTRA-R474-SOPORTE-F5, n <= NMAX
   insertions) that makes the mass term (i, j) of the 41 + 41 half-charge pairs pass charges,
   Z6 twist and the implemented R rules (same test as scripts/core33_r474.py, but all batches,
   not only the first one): needed for individual vev magnitudes.

Runtime ~1-2 min (NMAX = 8: 23.5 M batches of degree 8).

    python scripts/core34_r474.py
"""
from __future__ import annotations

import json
import sys
import time
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations_with_replacement
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "src"))

from strings4d import core_thirtyfour as m  # noqa: E402

OUT = ROOT / "tests" / "data" / "core34_r474.json"
NMAX = 8
P = [[0, 1, 2, 0], [0, 2, 0, 0, 0, 0], [0] * 6]
S1 = [0, 0, 0, 1, 0, 0]


def anomalous_vector() -> list:
    from astra_line20_audit import A

    import strings4d.three_family_point as T
    from strings4d.hidden_neutral_scan import UntwistedData, net_spectrum_fast
    from strings4d.hidden_shift_scan import shift_coordinates

    mo = A._model()
    _, b1, g1, _ = mo
    ts, _ = A.setup_point(tuple(S1), tuple(map(tuple, P)))
    total = net_spectrum_fast(mo, shift_coordinates(mo, ts), UntwistedData(mo))
    return [str(x) for x in T.anomalous_vector(total, b1, g1)]


def all_batches(d33: dict, nmax: int = NMAX) -> dict:
    pos, neg, vevs = (m.fields(d33, k) for k in ("pos", "neg", "vevs"))
    digits = max(abs(v) for w, _, _ in pos + neg + vevs for v in w)
    base = (nmax + 2) * digits + 1

    def enc(w):
        return sum(q * base ** i for i, q in enumerate(w))

    src = [(enc(w), t) for w, t, _ in vevs]
    want = defaultdict(list)
    for i, a in enumerate(pos):
        for j, b in enumerate(neg):
            w = tuple(x + z for x, z in zip(a[0], b[0], strict=True))
            want[-enc(w), -(a[1] + b[1]) % 6].append((i, j))
    hits = defaultdict(list)
    t0 = time.time()
    for n in range(nmax + 1):
        for batch in combinations_with_replacement(range(len(vevs)), n):
            key = sum(src[k][0] for k in batch), sum(src[k][1] for k in batch) % 6
            for i, j in want.get(key, ()):
                parts = [(1, pos[i][1], pos[i][2]), (1, neg[j][1], neg[j][2])]
                parts += [(1, vevs[k][1], vevs[k][2]) for k in batch]
                if m.r_rule(parts):
                    hits[i, j].append(list(batch))
        print(n, len(hits), sum(map(len, hits.values())), f"{time.time() - t0:.0f}s", flush=True)
    return hits


def main():
    d33 = m.load33()
    ta = anomalous_vector()
    print("anomalous vector zero:", all(F(x) == 0 for x in ta))
    hits = all_batches(d33)
    OUT.write_text(json.dumps({"nmax": NMAX, "anomalous_vector": ta,
                               "batches": [[i, j, b] for (i, j), b in sorted(hits.items())]},
                              separators=(",", ":")))
    print("wrote", OUT)


if __name__ == "__main__":
    main()

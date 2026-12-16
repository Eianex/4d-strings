"""Build the R474 exotic mass-cost data of core-33 (R650-): tests/data/core33_r474.json.

Author: opus-5.5-high (2026-12-17). Note: notes/core-33.md. Only the primes 2 and 3.

Reproduces dot's R474 objects (origin/dot agents/dot/scripts/astra20_mass_screen.py and
astra20_flat_five.py, by Astra on the dot branch): the 41 + 41 colour/weak singlets with
Y = +-1/2 and the 73 neutral labels at the k_Y = 2 point (copy 1 000100, copies 0120/020000/000000,
pair (4, 2)), and the 28-vev canonical D-flat support with no F sources through quintic order.
For every pair (i, j) it records the smallest number of vev insertions n (operator degree
d = n + 2) allowed by charges, Z6 twist and the implemented R rules (strings4d.z6ii_flat), for
n <= NMAX, with one witness batch. Runtime ~2-4 min.

    python scripts/core33_r474.py            # writes tests/data/core33_r474.json
"""
from __future__ import annotations

import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations_with_replacement
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "src"))

from astra_line20_audit import A, cases  # noqa: E402

from strings4d import three_family_point as T  # noqa: E402
from strings4d.hidden_neutral_scan import weight_matrix  # noqa: E402
from strings4d.hidden_shift_scan import shift_coordinates  # noqa: E402
from strings4d.niemeier_e6_shift import all_sectors  # noqa: E402
from strings4d.z6ii_flat import left_handed_with_r, r_rule_allows  # noqa: E402

OUT = ROOT / "tests" / "data" / "core33_r474.json"
P = [[0, 1, 2, 0], [0, 2, 0, 0, 0, 0], [0] * 6]
S1 = [0, 0, 0, 1, 0, 0]
# dot's 28-vev support (astra20_flat_five.py): indices into the sorted 73 neutrals, |phi|^2 weights
SUPPORT = (0, 3, 4, 5, 6, 8, 10, 15, 17, 18, 21, 23, 26, 27,
           31, 34, 35, 42, 44, 46, 51, 53, 54, 59, 61, 63, 68, 72)
NORMS = (1, 1, 1, 1, 1, 6, 5, 5, 1, 1, 1, 1, 1, 1,
         2, 1, 2, 6, 1, 1, 13, 1, 1, 1, 7, 7, 1, 1)
NMAX = 6


def singlets():
    case, = [r for r in cases() if r["p"] == P and r["pair"] == [4, 2] and r["s1"] == S1]
    mo = A._model()
    model, b, g, _ = mo
    ts, facs = A.setup_point(tuple(S1), tuple(map(tuple, P)))
    a = shift_coordinates(mo, ts)
    y = list(map(F, case["y"]))
    rows = left_handed_with_r(all_sectors(model, a))
    wm = weight_matrix(g, b)
    grouped: dict = defaultdict(Counter)
    for (q, t, rb), n in rows.items():
        w = [sum(F(x) * row[j] for x, row in zip(q, wm, strict=True)) * T.SCALE
             for j in range(24)]
        grouped[t, rb][tuple(map(int, w))] += n
    out = Counter()
    for (t, rb), wt in grouped.items():
        for w, n in T.decompose(wt, [facs[4], facs[2]]).items():
            if not any(facs[4].labels(w) + facs[2].labels(w)):
                out[w, t, rb] += n
    sets = [sorted(k for k, n in out.items() for _ in range(n) if T.charge(k[0], y) == c)
            for c in (F(1, 2), -F(1, 2), 0)]
    assert tuple(map(len, sets)) == (41, 41, 73)
    return y, facs, sets


def costs(pos, neg, vevs, nmax=NMAX):
    """Minimal insertions per pair: raw (charge + twist) and with the R rules; witnesses."""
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
    raw, rr = {}, {}
    for n in range(nmax + 1):
        for batch in combinations_with_replacement(range(len(vevs)), n):
            key = sum(src[k][0] for k in batch), sum(src[k][1] for k in batch) % 6
            for i, j in want.get(key, ()):
                raw.setdefault((i, j), (n, batch))
                if (i, j) not in rr and r_rule_allows(
                        [(1, r[1], r[2]) for r in (pos[i], neg[j], *(vevs[k] for k in batch))]):
                    rr[i, j] = (n, batch)
        print("insertions", n, "entries raw / R:", len(raw), len(rr), flush=True)
    return raw, rr


def main():
    y, facs, (pos, neg, neutrals) = singlets()
    vevs = [neutrals[i] for i in SUPPORT]
    for row in zip(*(v[0] for v in vevs), strict=True):
        assert sum(n * q for n, q in zip(NORMS, row, strict=True)) == 0
    hidden = [k for k in range(len(facs)) if k not in (2, 4)]

    def lab(r):
        return [list(map(int, facs[k].labels(r[0]))) for k in hidden]
    raw, rr = costs(pos, neg, vevs)
    data = {"point": {"s1": S1, "p": P, "pair": [4, 2], "y": [str(t) for t in y]},
            "nmax": NMAX, "support": list(SUPPORT), "norms": list(NORMS),
            "hidden_factors": [facs[k].__class__.__name__ + str(k) for k in hidden],
            "pos": [[list(w), t, list(map(str, rb)), lab((w, t, rb))] for w, t, rb in pos],
            "neg": [[list(w), t, list(map(str, rb)), lab((w, t, rb))] for w, t, rb in neg],
            "vevs": [[list(w), t, list(map(str, rb)), lab((w, t, rb))] for w, t, rb in vevs],
            "raw": [[i, j, n, list(b)] for (i, j), (n, b) in sorted(raw.items())],
            "r": [[i, j, n, list(b)] for (i, j), (n, b) in sorted(rr.items())]}
    OUT.write_text(json.dumps(data, separators=(",", ":")))
    print("wrote", OUT)


if __name__ == "__main__":
    main()

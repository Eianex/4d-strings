# ruff: noqa: E501, E741
r"""Which sectors give the first-order up masses, and how the rank follows from them  (task sixth-lattices, step 3)

T2 fields come in two kinds: 2a (one state for each left momentum) and 2b (two states, with opposite roles of the right momentum k).  For every string: sectors of the Q, sectors (Q, u, H_u) of the cubic terms, exact rank.
Run: python FILE a2|d4|a5 SCAN.sol NUMBER [k_Y maximum]
"""
import sys
from collections import Counter

import numpy as np
from sixth_lattices_tests import model, read
from sixth_susy_look import cubic_ranks
from sixth_susy_signs import Cocycle


def kind(M):
    """'0', '1', '2a', '2b', '3' for every field; 2b = another field with the same left momentum and h in T2."""
    k = Counter((int(a), tuple(np.round(72 * p).astype(int))) for a, p in zip(M.K, M.P, strict=True))
    out = []
    for a, p, h in zip(M.K, M.P, M.h, strict=True):
        n = k[int(a), tuple(np.round(72 * p).astype(int))]
        out.append(f"U{int(np.argmax(h)) + 1}" if a == 0 else f"{a}" + ("" if a != 2 else "ab"[n - 1]))
    return np.array(["U12" if x in ("U1", "U2") else x for x in out])


def main():
    rows = [r for r in read(sys.argv[2]) if not r["loose"] and r["kY"] < (float(sys.argv[4]) if len(sys.argv) > 4 else 3.7)]
    n = int(sys.argv[3])
    rows = rows[:: max(1, len(rows) // n)][:n]
    Qk, by, hist = Counter(), {}, Counter()
    for r in rows:
        M = model(sys.argv[1], r)
        s, a = kind(M), M.at
        T = M.cubic(a["Q+"], a["u"], a["Hu-"])
        rk = cubic_ranks(M, np.isin(np.arange(len(M.P)), np.concatenate([a["Q+"], a["u"]])), Cocycle(M))["up"][:2]
        t = tuple(sorted({"-".join((s[a["Q+"][i]], s[a["u"][j]], s[a["Hu-"][l]])) for i, j, l in T}))
        Qk[tuple(sorted(s[a["Q+"]]))] += 1
        by.setdefault(t, Counter())[tuple(int(x) for x in rk)] += 1
        hist[tuple(int(x) for x in rk)] += 1
    print(len(rows), "solutions; ranks (every H_u, one H_u)", dict(hist))
    print("sectors of the Q", Qk.most_common(12))
    for t, c in sorted(by.items(), key=lambda x: -sum(x[1].values()))[:25]:
        print(sum(c.values()), t, dict(c))


if __name__ == "__main__":
    main()

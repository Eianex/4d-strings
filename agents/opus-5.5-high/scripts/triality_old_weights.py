# ruff: noqa: E501
"""Is there a rational weight y with y.t = 1 for EVERY term t of W up to DEG, all invariant neutral fields on? (triality-old; exact fractions)

If yes, dW = 0 gives W = 0 for every set of vevs (Euler: W = sum y_i phi_i dW/dphi_i), so the IMPOSSIBLE of triality_old_tree.py with W0 (no set without a term of W on)
excludes F = 0 itself for generic coefficients, not only F = 0 with W = 0. The largest degree for which it exists is printed; the weight is checked term by term.
Run: python FILE TERMS.npz ...
"""

import sys
from fractions import Fraction as Fr

import a2cubed_check_models as cm
import numpy as np
import triality_old_classes as tc


def solve(rows, n):
    """Solution of rows.(y, -1) = 0, or None. Exact elimination."""
    base = {}
    for r in dict.fromkeys(map(tuple, rows)):
        v = [Fr(x) for x in r]
        for p, b in base.items():
            if v[p]:
                k = v[p]
                v = [x - k * w for x, w in zip(v, b, strict=True)]
        p = next((k for k in range(n) if v[k]), None)
        if p is None:
            if v[n]:
                return None, len(base)
            continue
        k = v[p]
        v = [x / k for x in v]
        for q, b in base.items():
            if b[p]:
                k = b[p]
                base[q] = [x - k * w for x, w in zip(b, v, strict=True)]
        base[p] = v
    y = [Fr(0)] * n
    for p, b in base.items():
        y[p] = b[n]
    return y, len(base)


def main(*paths):
    tc.watch()
    for path in paths:
        z = np.load(path)
        n, d, wm = len(z["vev"]), z["wd"], z["wm"]
        for deg in range(3, int(z["deg"]) + 1):
            t = [[*np.bincount(w[:k], minlength=n).tolist(), 1] for k, w in zip(d.tolist(), wm, strict=True) if k <= deg]
            y, r = solve(t, n)
            ok = y is not None and all(sum(a * b for a, b in zip(v[:n], y, strict=True)) == 1 for v in t)
            print("content", z["row"], "class", z["cls"], "fields", n, "W degree <=", deg, "terms", len(t), "rank", r, "| weight exists:", ok, round(cm.memory()), "MB", flush=True)
            if y is None:
                break


if __name__ == "__main__":
    main(*sys.argv[1:])

# ruff: noqa: E501, E731, E741
r"""D = 8 with the other lattice supercurrent: a half turn of one right plane A1 + A1 (task origin-9).

T_F has the vectors (h; x1, x2) = (+-1; +-sqrt2, 0), (+-1; 0, +-sqrt2).  Locality gives x_i = a_i / (2 sqrt2), h = b/2, a_i = b mod 2.  All scalars R (R^2 = 1) are
(+-1; 0, 0) and (0; +-1, +-1)/sqrt2, and (0; 2R) is a difference of two supercurrent vectors, so it is in Gamma: p in the class of R => -p too.  Every scalar is a pair: open.
Closed would need no massless scalar at all.  This program looks for that: shifts of order 4 on E8 + E8 + A1 + A1 and random neighbours.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE [seconds]
"""
import itertools
import sys
import time
from collections import Counter

import numpy as np
from origin9_frozen import fac, shifts
from origin9_gamma import check, generate, lll, neighbour, spectrum, twist


def right_parts():
    """All (b; a1, a2) with R^2 = 1 and whether 2R is in the lattice of the supercurrent."""
    t = np.array([(s, u, 0) for s in (1, -1) for u in (4, -4)] + [(s, 0, u) for s in (1, -1) for u in (4, -4)])  # (h, a1, a2) with x = a/(2 sqrt2)
    lat = {tuple(x) for c in itertools.product(range(-2, 3), repeat=len(t) // 2) for x in [np.array(c) @ t[[0, 1, 4, 5]]]}
    out = {}
    for b, a1, a2 in itertools.product(range(-4, 5), repeat=3):
        if (a1 - b) % 2 or (a2 - b) % 2 or (a1**2 + a2**2) + 2 * b**2 != 8:
            continue
        out[b, a1, a2] = b % 2 == 0 and (b, 2 * a1, 2 * a2) in lat
    return out


def start(v8a, v8b, v1, v2):
    e8, r2 = fac("E8"), np.sqrt(2)
    n = 18 + 3
    rows = []
    for o in (0, 8):
        rows += [np.r_[np.zeros(o), b, np.zeros(n - o - 8)] for b in e8.b]
    z = lambda **k: np.array([k.get(f"c{i}", 0.0) for i in range(n)])
    rows += [z(c16=r2), z(c17=r2), z(c18=r2), z(c19=r2), z(c16=1 / r2, c18=1 / r2), z(c17=1 / r2, c19=1 / r2), z(c20=1.0)]
    sig = np.r_[np.ones(18), -np.ones(3)]
    b = lll(generate(np.array(rows)))
    check(b, sig)
    V = np.r_[v8a, v8b, v1, v2, 1 / (2 * r2), 1 / (2 * r2), 0.5]
    return twist(b, sig, V, 4), sig


def main(T):
    print("scalar right parts (2h; 2 sqrt2 x): 2R in Gamma", right_parts())
    rng, E, seen, n = np.random.default_rng(1), shifts("E8", 4), Counter(), 0
    t0, b, free = time.time(), None, 0
    while time.time() - t0 < T:
        if n % 40 == 0:
            try:
                b, sig = start(E[rng.integers(len(E))], E[rng.integers(len(E))], *(rng.integers(0, 4, 2) / 4 * np.sqrt(2)))
            except ValueError:
                continue
        else:
            b = neighbour(b, sig, 18, rng)
        n += 1
        s = spectrum(b, sig, 18)
        free += len(s["tach"]) == 0
        if len(s["sc"]) == 0 or len(s["tach"]) == 0:
            seen[len(s["tach"]), len(s["roots"]), len(s["sc"]), len(s["fe"]), len(s["ino"]), len(s["bad"])] += 1
    print("sampled", n, "without tachyon", free, "\n(tachyons, roots, scalars, fermions, gravitino vectors, p = 0 scalars): times")
    for k in sorted(seen):
        print("  ", k, seen[k])


if __name__ == "__main__":
    main(float(sys.argv[1]) if len(sys.argv) > 1 else 60)

"""core-anti: two small checks of the lemma that replaces row 6.

1. Four strings drawn as strips by rho(z) = sum_r a_r log(z - z_r), a_r = +p+ incoming,
   -p+ outgoing.  When A (incoming) and B' (outgoing) approach at distance x, the joining
   next to them sits at Re rho = k+ log|x| + const, k+ = p+_A - p+_B'.  So it is the first
   one if k+ > 0 and the last one if k+ < 0; the other joining does not move.
2. The conjugate has every turn reversed: is it in the same half-spinor of SO(D - 2)?
"""
from itertools import product

import numpy as np


def times(a, x):
    """Re rho at the two joinings, the one nearest to A and B' first."""
    z = np.array([0.0, x * np.exp(0.7j), 1.3 - 0.4j])  # A, B', B ; A' at infinity
    num = sum(a[r] * np.poly(np.delete(z, r)) for r in range(3))
    roots = sorted(np.roots(num), key=abs)
    return [float(sum(a[r] * np.log(abs(w - z[r])) for r in range(3))) for w in roots]


def main():
    for pa, pbp, pb in [(1.0, 0.3, 0.8), (0.3, 1.0, 1.5)]:
        a = np.array([pa, -pbp, pb])
        x1, x2 = 1e-5, 1e-8
        t1, t2 = times(a, x1), times(a, x2)
        slope = [(v - u) / np.log(x2 / x1) for u, v in zip(t1, t2, strict=True)]
        order = "first" if t2[0] < t2[1] else "last"
        assert abs(slope[0] - (pa - pbp)) < 1e-3 and abs(slope[1]) < 1e-3
        print(f"k+ = {pa - pbp:+.1f}: slopes {slope[0]:+.4f}, {slope[1]:+.4f}; "
              f"the A-B' joining is the {order}")
    for d in (4, 6, 8, 10):
        n = (d - 2) // 2
        half = {s for s in product((1, -1), repeat=n) if np.prod(s) == 1}
        conj = {tuple(-t for t in s) for s in half}
        print(f"D = {d}: antiparticle hand {'same' if conj == half else 'opposite'}")


if __name__ == "__main__":
    main()

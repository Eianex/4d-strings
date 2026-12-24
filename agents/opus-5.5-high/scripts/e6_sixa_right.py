"""Right-moving twists for the 6A classes with exchanged E6 blocks and K = A2 (task sixa-exchange).

With K = A2 the right lattice is E6 and the twist is an element of W(E6) (it must act trivially on
E6*/E6).
For the 25 classes: angles a_i in [0, 1/2], order, right NS vacuum energy -1/2 + sum a_i / 2,
largest N over the spin lifts (sign of one angle, extra (-1)^F), planes at rest, and 6 (E_R + 1/2):
integer means the same shift condition as Z6-I, 3 H^2 integer. Only a twist that rotates the three
planes can give net chirality in four dimensions.
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE
"""

import itertools
from fractions import Fraction as Fr

import e6_sixa_classes as sc
import numpy as np


def angles(m):
    """Rotation angles / 2 pi in [0, 1/2], one per plane (real eigenvalues paired)."""
    a = np.sort(np.abs(np.angle(np.linalg.eigvals(np.array(m, float)))) / (2 * np.pi))
    return tuple(Fr(float(x)).limit_denominator(36) for x in a[::2])


def gravitini(a, extra=Fr(0)):
    """N = pairs of spinor weights (+-1/2)^3 with even number of signs invariant under the twist."""
    n = 0
    for s in itertools.product((1, -1), repeat=3):
        if np.prod(s) > 0:
            n += (sum(x * y for x, y in zip(s, a, strict=True)) / 2 + extra).denominator == 1
    return n


def rows():
    out = []
    for m, size in sc.weyl_classes(sc.weyl_elements()):
        ev = np.linalg.eigvals(m.astype(float))
        odd = [int((np.abs(ev - t) < 1e-6).sum()) % 2 for t in (1, -1)]
        if any(odd):                                      # determinant -1: not a rotation of planes
            out.append((None, size, m, None))
            continue
        a = angles(m)
        order = int(np.lcm.reduce([x.denominator for x in a]))
        best = max(gravitini(tuple(s * x for s, x in zip(t, a, strict=True)), e)
                   for t in ((1, 1, 1), (1, 1, -1)) for e in (Fr(0), Fr(1, 2)))
        out.append((a, size, m, (order, best, sum(x == 0 for x in a), -Fr(1, 2) + sum(a) / 2)))
    return out


def main():
    print("angles | order | N at most (choice of spin lift) | planes at rest | E_R | 6 (E_R + 1/2)")
    odd = 0
    for a, _, _, d in sorted(rows(), key=lambda r: (r[3] is None, r[3] and r[3][2], r[0] or ())):
        if a is None:
            odd += 1
            continue
        order, best, rest, e = d
        print(" ".join(map(str, a)), "|", order, "|", best, "|", rest, "|", e, "|", 6 * e + 3)
    print("classes with determinant -1 (reverse one direction, no rotation):", odd)


if __name__ == "__main__":
    main()

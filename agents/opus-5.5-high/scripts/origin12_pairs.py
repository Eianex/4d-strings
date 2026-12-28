# ruff: noqa: E501, E731, E741
r"""Exact test of the disjointness statement on a string with an exchange of right planes (SU(3)^7 model) (task origin-12, step 2).

For every pair (a, b): rank of the right momenta left fixed by g^a and g^b (what the sizes can enter through) and the graded count of massless fermions
sum (-1)^hand with their charges (what feeds the chiral index).  Statement: never both.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE
"""
from collections import defaultdict
from fractions import Fraction as Fr

import a2_11_second as sec
import numpy as np

from strings4d import front_a3 as fa
from strings4d import front_a29 as f29


def model():
    orb = sec.base("Z6I-swap")
    h = [s for s in sec.shifts(orb) if s[2]][0][3]
    x = list(h * orb.ambient.inv())
    m = fa.Orbifold(6, orb.gram_l, orb.gram_r, orb.A, [Fr(int(y.p), int(y.q)) for y in x], orb.phiL, orb.phiR, orb.v)
    m.lift_z = {d: [Fr(v, 2) for v in vals] for d, vals in f29.lift_characters(m).items() if any(vals)}
    return m


def main():
    m = model()
    tot = defaultdict(complex)
    print("(a, b): fixed rank (left, right); fermions seen; largest net number at one charge; sum over charges of |net|")
    for a in range(6):
        for b in range(6):
            d = int(np.gcd.reduce([a, b, 6]))
            nl, nr = m.lats[d].signature
            net, seen = defaultdict(complex), 0.0
            for (ch, _, r), c in m.expand(a, b).items():
                if abs(r[0]) == Fr(1, 2):
                    net[ch] += c * (1 if r[0] > 0 else -1)
                    seen += abs(c)
            for k, c in net.items():
                tot[k] += c / 6
            w = max((abs(c) for c in net.values()), default=0)
            print((a, b), (nl, nr), round(seen, 3), round(w, 6), round(sum(abs(c) for c in net.values()), 4), flush=True)
            assert nr == 0 or w < 1e-9, "a pair gives both"
    left = {k: c for k, c in tot.items() if abs(c) > 1e-6}
    print("net matter:", len(left), "charges, values", sorted({round(c.real, 6) for c in left.values()}))


if __name__ == "__main__":
    main()

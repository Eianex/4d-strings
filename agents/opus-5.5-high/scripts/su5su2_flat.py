"""Slopes of W in string 219 for the fields of the vacuum, by selection rules, to high order.

The copies of the fields matter here, not their SU(2) components, so the count is by field.
Fields on: E2 E3 E4+ E5+ E5- E6+ E6- E8 N1 N2 N3 N8 A1.  Prints each neutral field whose slope has
any allowed monomial (a single 24 with singlets is left out: it has no invariant).
Run: python su5su2_flat.py ORDER ["fields on"]
"""

import itertools
import sys

import numpy as np
import su5su2_orders as so
import su5su2_string as ss

ON = "E2 E3 E4+ E5+ E5- E6+ E6- E8 N1 N2 N3".split()


def main(top, on=ON):
    _, fields, *_ = ss.string(219, (24, 12))
    v = {f.name: so.vector(f, 0) for f in fields}
    neutral = [n for n in v if n[0] in "NEAW"]
    # N8 and A1 have the same labels: one symbol for both
    on = [*on, "A1"]
    arr = np.array([v[n] for n in on])
    print("order: slopes with allowed monomials (A1 stands for A1 or N8)")
    found = {}
    for n in range(1, top + 1):
        c = np.array(list(itertools.combinations_with_replacement(range(len(on)), n)))
        w = arr[c].sum(1)
        for x in [None, *neutral]:
            t = w + (0 if x is None else v[x])
            good = (t[:, :2] % 3 == 0).all(1) & (t[:, 11:] == 0).all(1)
            good &= (t[:, 2:5] % 3 == 0).all(1) & (t[:, 2:5] >= 3).all(1)
            for i in np.nonzero(good)[0]:
                if so.allowed(t[i]):
                    found.setdefault(x or "W", []).append((n, "*".join(on[j] for j in c[i])))
    for x, m in found.items():
        print(" ", x, len(m), [f"{a}: {b}" for a, b in m[:6]])


if __name__ == "__main__":
    main(int(sys.argv[1]), sys.argv[2].split() if len(sys.argv) > 2 else ON)

"""All orders in the vevs: smallest number of vevs in each up-quark coupling 10 10 5 of string 219.

The right-moving rule is the same as this count: in each plane, a field +a_c adds one to N_c, a
field -a_c adds one to the other two, an untwisted field of that plane adds one to the three; a term
is allowed if every N_c is at least 1 and 1 modulo 3.  With the charges and the sectors this is an
integer program, so "no solution" holds with any number of vevs.
Run: python su5su2_allorders.py "E1d E4+u ..."
"""

import sys

import numpy as np
import su5su2_orders as so
import su5su2_string as ss
from scipy.optimize import Bounds, LinearConstraint, milp


class Rule:
    def __init__(self):
        _, fields, *_ = ss.string(219, (24, 12))
        self.row, self.kind = {}, {}
        for f in fields:
            if f.name[0] == "Z":
                continue
            n = np.zeros(9, int)
            for p, x in enumerate(f.right):
                if x is None:
                    n[3 * p : 3 * p + 3] = f.h[p] // 3
                else:
                    k = np.arange(3) == x[1]
                    n[3 * p : 3 * p + 3] = k if x[0] > 0 else ~k
            for s, t in so.SPIN[f.visible[1]]:
                v = so.vector(f, t)
                self.row[f.name + s] = np.array([*n, *v[:2], *v[11:]])
                self.kind[f.name + s] = f.name[0]

    def least(self, outer, on):
        """Smallest number of vevs of the components `on` that completes the term, or None."""
        base = sum((self.row[x] for x in outer), np.zeros(15, int))
        a = np.array([self.row[x] for x in on]).T
        # base + a n = 3 m + (1 for the nine counts), sectors 3 m, charges 0
        three = np.zeros((15, 11))
        three[:11, :11] = -3 * np.eye(11)
        m = np.c_[a, three]
        rhs = np.r_[np.ones(9), np.zeros(6)] - base
        low = np.r_[np.zeros(len(on)), np.zeros(9), -np.inf, -np.inf]
        r = milp(
            np.r_[np.ones(len(on)), np.zeros(11)],
            constraints=LinearConstraint(m, rhs, rhs),
            integrality=np.ones(m.shape[1]),
            bounds=Bounds(low, np.full(m.shape[1], np.inf)),
        )
        if r.status == 2:
            return None
        assert r.success, r.message
        n = np.round(r.x[: len(on)]).astype(int)
        return int(n.sum()), "*".join(
            f"{x}^{k}" if k > 1 else x for x, k in zip(on, n, strict=True) if k
        )


def main(on):
    r = Rule()
    tens = [n for n, k in r.kind.items() if k in "TQ"]
    for h in (n for n, k in r.kind.items() if k in "PD"):
        out = []
        for i, a in enumerate(tens):
            for b in tens[i:]:
                s = r.least((h, a, b), on)
                if s:
                    out.append((s[0], f"{a} {b} [{s[1]}]"))
        out.sort()
        print(f"{h:5s}", len(out), "; ".join(f"{n}: {t}" for n, t in out[:5]))


if __name__ == "__main__":
    main(sys.argv[1].split())

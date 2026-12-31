"""The exchange turning the three planes, (1, 1, 1)/3, with a second third-turn (task build-swap3).

phi: cycle of the three E6 and (1, 1, -2)/3; omega: line s and (1, -1, 0)/3 or (0, 1, -1)/3.
In four_planes_cycle.py it is the other way round: there the exchange leaves one plane at rest.
Uses that engine with other angles.  E6 whole (five shifts, two choices) and the SO(10) shifts with
the line in the second plane.  Counts are left-handed fields; net = 27 minus 27bar or 16 - 16bar.
Run: python build_swap3_second.py (about 45 s)
"""

import itertools
from collections import Counter

import four_planes_cycle as cy
import four_planes_cycle_scan as scan
import four_planes_spectrum as sp
import numpy as np

PHI = (1, 1, -2)


def angles(om):
    cy.turn = lambda g, p: (g[0] * PHI[p] + g[1] * om[p]) / 3
    cy.right3 = lambda g, p: (g[0] * PHI[p] + g[1] * om[p]) % 3
    zero = scan.ZERO2
    first = (np.array([1, 0, 0, 0, 0, 0]) / 3, zero, zero), (np.zeros(6), zero, zero)
    return cy.table(first)


def read(model, tab, tor):
    """(names, counts of the visible group) or None if this torsion is not a string."""
    try:
        alg, sec = sp.spectrum(model, tab, tor)
    except AssertionError:
        return None
    vis = next(i for i, x in enumerate(alg.names) if x in ("E6_3", "SO(10)_3"))
    out, net = Counter(), 0
    lead = {"E6_3": 27, "SO(10)_3": 16}[alg.names[vis]]
    kinds = Counter()
    for m in sec.values():
        for labels, dims, _, n in m:
            k = n * int(np.prod(dims)) // int(dims[vis])
            out[int(dims[vis])] += k
            if dims[vis] == lead:
                kinds[labels[vis]] += k
    assert len(kinds) <= 2
    v = list(kinds.values()) + [0, 0]
    net = abs(v[0] - v[1])
    return alg.names, dict(sorted(out.items(), reverse=True)), net, sorted(v[:2], reverse=True)


def main():
    for om in ((1, -1, 0), (0, 1, -1)):
        tab = angles(om)
        turn = ((6, 66), (30, 42), (54, 18)) if om[0] else ((12, 60), (36, 36), (60, 12))
        some = []
        for m in scan.shifts():
            whole6 = np.abs(m[0][0]).max() < 1e-9
            line = (
                np.abs(m[1][0] - scan.REPS6[1] / 3).max() < 1e-9
                and np.abs(m[1][1] - scan.THIRD).max() < 1e-9
            )
            hidden = np.abs(np.concatenate(m[1][1:])).max() > 1e-9
            if whole6 and hidden and np.abs(m[1][0] - scan.REPS6[1] / 3).max() < 1e-9:
                some.append(m)  # the other sign of u0 is the conjugate string
            elif om[0] and line and not whole6:
                ph = 3 * m[0][0] @ scan.E6
                if (np.round(ph).astype(int) % 3 != 0).sum() and is_so10(m):
                    some.append(m)
        for m, tor in itertools.product(some, turn):
            r = read(m, tab, tor)
            s = [np.round(3 * np.concatenate(v[1:])).astype(int).tolist() for v in m]
            print(om, s, tor, *(r or ["not a string"]), flush=True)


def is_so10(m):
    """40 roots of E6 are left by the line."""
    r = scan.sc.fp.short(scan.E6, np.zeros(6), 2)
    r = r[np.abs(r).max(axis=1) > 0]
    x = r @ scan.E6 @ m[0][0]
    return (np.abs(x - np.round(x)) < 1e-6).sum() == 40


if __name__ == "__main__":
    main()

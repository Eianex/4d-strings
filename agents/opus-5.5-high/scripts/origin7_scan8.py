# ruff: noqa: E501, E731, E741
r"""Isolation against net matter in D = 8 (task origin-7, question 3): every order 3 shift of the left lattice E6^3 with one right plane turned by 120 degrees.

A shift is one element lambda_i / 3 of each E6 with lambda in the lattice and lambda^2 in 6 Z.  For every one: unbroken roots, largest number c of commuting currents with the
same right part over ALL sectors (c >= 2: the plane opens, Hermitian form of rank >= 3; c = 1: decided by test B; c = 0: no direction), net charged matter, tachyons.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE
"""

import itertools

import numpy as np
import origin4_frozen8 as f8
import origin7_eight as e8
from origin4_planes import E6


def elements():
    """One representative per type (class, numbers of roots with phase 0, 1, 2, norm mod 6)."""
    out = {}
    for a in itertools.product(range(3), repeat=6):
        if sum(a) > 4:
            continue
        x = np.array(a) @ f8.INV
        g = np.round(f8.E6_ROOTS @ E6 @ x).astype(int) % 3
        n = round(float(x @ E6 @ x) % 6, 4) % 6
        k = f8.CLS(x), tuple(int((g == i).sum()) for i in range(3)), n
        if k not in out or x @ E6 @ x < out[k] @ E6 @ out[k]:
            out[k] = x
    return out


def scan():
    el = elements()
    rows = []
    for t in itertools.combinations_with_replacement(sorted(el), 3):
        if len({k[0] for k in t}) > 1 or t[0][0] == 2:
            continue
        q = sum(k[2] for k in t) / 6
        if abs(q - round(q)) > 1e-3 or all(k[1][0] == 72 for k in t):
            continue
        lams = tuple(el[k] for k in t)
        f8.choose = e8.choose = lambda lams=lams: lams
        m, s = f8.model(), e8.study()
        assert m["gauge roots"] == s["roots"] and abs(m["t5 - x t3"]) < 1e-6 and m["t1"] < 1e-6
        rows.append(([k[1][0] for k in t], s["roots"], max((r[2] for r in s["classes (right part, fields, c)"]), default=0), m["net states"], s["tachyonic vectors"], s["right norm 1 only"]))
    return rows


if __name__ == "__main__":
    print("E6 elements", sorted(elements()))
    print("(invariant roots in each E6, gauge roots, c, net states, tachyonic vectors, free fermions)")
    for r in scan():
        print("  ", r, flush=True)

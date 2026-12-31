"""core-exists4: does a massless coloured octet spoil F3?  M50-26 against a supersymmetric control.

F3 says that ALL coloured matter except gluons has its own mass.  With unbroken supersymmetry in
space the gluon has a massless partner of spin 1/2, an octet, so F3 as worded fails.  This counts
the massless states by colour weight, in M50-26 (values off) and in the standard supersymmetric
Z3 string (any SU(3) made of its unbroken roots).  Uses the string of core_review23.py; no scan.
Usage: python core_exists4.py        (a few seconds, one process)
"""
from collections import Counter

import core_review23 as C
import numpy as np


def weights(st, colour):
    """{(kind, colour weight class): number of states}, kinds: vector, scalar, fermion."""
    out = Counter()
    for boson, p, h, _, c, _ in st.states:
        d = (colour @ np.array(p)) // C.U
        if not d.any():
            continue
        size = int(d @ d + d[0] * d[1])          # 1: a triplet weight; 3: a root of colour
        kind = ("vector" if abs(h) == C.U else "scalar") if boson else "fermion"
        out[kind, {1: "3 or 3bar", 3: "octet"}.get(size, f"other {size}")] += c
    return dict(sorted(out.items()))


def colour_of(st):
    """Two roots with product -1 among the forces of the first E8 factor."""
    roots = [np.array(p) for x, p, h, *_ in st.states if x and h == C.U and any(p)]
    for a in roots:
        for b in roots:
            if a @ b == -C.U ** 2:
                return np.array([a, b]) // C.U


def main():
    st = C.m50().build()
    print("M50-26, values off:       ", weights(st, C.COLOUR))
    std = np.array([4, 4, -8] + [0] * 13)
    susy = C.String(std, np.array([0, 4, 4, -8]), 0 * std, 3).build(line=False)
    print("standard Z3, supersymmetric:", weights(susy, colour_of(susy)))
    n = {k: sum(c for x, p, h, _, c, _ in s.states if not x and abs(h) == 6
                and p in {q for y, q, g, *_ in s.states if y and g == C.U and any(q)})
         for k, s in (("M50-26", st), ("standard Z3", susy))}
    print("massless spin-1/2 states with the charge of a force (partners of the forces):", n)


if __name__ == "__main__":
    main()

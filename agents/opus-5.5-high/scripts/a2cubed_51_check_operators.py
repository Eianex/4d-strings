# ruff: noqa: E501
"""Operators of the light fields that violate baryon number, and which of them X = B + L - 2Y mod 3 allows.

Superpotential (F) and Kaehler (D) monomials of Q u d L e Hu Hd and conjugates up to `n` superfields, invariant under
SU(3) x SU(2) x U(1). Counts are for generic flavour (colour and weak invariants exist; no check of vanishing for equal
fields beyond that). Dimension: F with n fields n + 1, D with n fields n + 2 (derivatives add more).
Run: python FILE [n]
"""

import itertools
import sys
from collections import Counter

# (triality vector as SU(3) irrep, SU(2) dim, 6Y, 3B, L, X)
F = {"Q": ("3", 2, 1, 1, 0, 0), "u": ("3b", 1, -4, -1, 0, 1), "d": ("3b", 1, 2, -1, 0, 2), "L": ("1", 2, -3, 0, 1, 2),
     "e": ("1", 1, 6, 0, -1, 0), "Hu": ("1", 2, 3, 0, 0, 2), "Hd": ("1", 2, -3, 0, 0, 1)}


def bar(x):
    c, t, y, b, n, z = x
    return ({"3": "3b", "3b": "3", "1": "1"}[c], t, -y, -b, -n, -z % 3)


ALL = F | {k + "*": bar(v) for k, v in F.items()}
for v in F.values():
    assert (v[3] // 1 + 3 * v[4] - v[2]) % 9 % 3 == 0 and (v[3] + 3 * v[4] - v[2] - 3 * v[5]) % 9 == 0   # X = B + L - 2Y mod 3


def colour(n3, n3b):
    """Is there an SU(3) singlet in 3^n3 x 3b^n3b."""
    return (n3 - n3b) % 3 == 0


def monomials(names, n):
    for t in itertools.combinations_with_replacement(names, n):
        f = [ALL[x] for x in t]
        if sum(x[2] for x in f) or not colour(sum(x[0] == "3" for x in f), sum(x[0] == "3b" for x in f)):
            continue
        if sum(x[1] == 2 for x in f) % 2:
            continue
        yield t, sum(x[3] for x in f), sum(x[4] for x in f), sum(x[5] for x in f) % 3


def main(n=6):
    for k in range(3, n + 1):
        for kind, names in (("F", list(F)), ("D", list(ALL))):
            if kind == "D" and k > 5:
                continue
            dim = k + (1 if kind == "F" else 2)
            ok, no, c = [], [], Counter()
            for t, b, lep, x in monomials(names, k):
                if kind == "D" and (all(s.endswith("*") for s in t) or not any(s.endswith("*") for s in t)):
                    continue
                if not b and not lep:
                    assert x == 0
                    continue
                assert x == (b // 3 + lep) % 3 and b % 3 == 0
                if kind == "D" and b > 0 or (kind == "D" and b == 0 and lep < 0):
                    continue                                          # the conjugate is listed
                (no if x else ok).append(" ".join(t))
                c[(b // 3, lep), "allowed" if x == 0 else "forbidden"] += 1
            print(f"{kind}, {k} superfields, dimension {dim}: forbidden {len(no)}, allowed {len(ok)}", {str(a): v for a, v in sorted(c.items(), key=str)})
            if k <= 4 or (k == 5 and kind == "F"):
                print("    forbidden:", "; ".join(no))
            if len(ok) < 40:
                print("    allowed:", "; ".join(ok))
            else:
                print("    allowed without Hu Hd or a field times its conjugate:", "; ".join(o for o in ok if not reducible(o)))


def reducible(o):
    t = o.split()
    return ("Hu" in t and "Hd" in t) or ("Hu*" in t and "Hd*" in t) or any(x + "*" in t for x in t)


if __name__ == "__main__":
    main(*map(int, sys.argv[1:]))

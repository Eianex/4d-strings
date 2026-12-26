# ruff: noqa: E501
"""Exact selection rules of the SU(3)^7 model at block level, and the list of contents allowed in W (task su3-7-vacuum).

Rules for a monomial of n fields (n = number of the letter; U fields A, B1, B2, B3; g^3: C, P; g^2: D, E; g: F):
 R0  triality of the six SU(3), and n1 + 2 n2 + 3 n3 = 0 mod 6
 R1  H-momentum: k_i = (H of the fields)_i - 1 is an integer >= 0 and k1 + k2 + k3 = n - 3 (pictures; all of type e^-iH_i dX^i)
       H: B1 (1,0,0), B2 (0,1,0), A and B3 (0,0,1), g^3 (1/2,1/2,0), g^2 (1/3,1/3,1/3), g (1/6,1/6,2/3)
 R2  Cartan momentum of the first right plane in the frame where g^2 is a shift: B1 + E + P = 1 + 3 m0, 0 <= m0 <= k1
 R3  the same for the exchanged pair of right planes: B2 + A + B3 + (C + P + F)/2 = 2 + 3 m, m >= 0
 R4  k_i = 0 when no field of the term feels a rotation of plane i (dX^i has nothing to contract with)
Run: python FILE [MAXDEGREE]     (writes data/su3_7_contents.json)
"""

import itertools
import json
import sys
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

NAMES = ["A", "B1", "B2", "B3", "C", "D1", "D2", "D3", "E1", "E2", "E3", "F1", "F2", "F3", "P1", "P2", "P3"]
LEGS = {"A": {0: 1, 1: 1, 2: 1}, "B1": {3: 1, 4: 1, 5: 1}, "B2": {3: 1, 4: 1, 5: 1}, "B3": {3: 1, 4: 1, 5: 1}, "C": {3: -1, 4: -1, 5: -1}}
for _i in range(3):
    LEGS[f"D{_i + 1}"] = {_i: -1, **{3 + j: -1 for j in range(3) if j != _i}}
    LEGS[f"E{_i + 1}"] = {_i: -1, 3 + _i: 1}
    LEGS[f"F{_i + 1}"] = {_i: 1, 3 + _i: -1}
    LEGS[f"P{_i + 1}"] = {}
H = {"A": (0, 0, 1), "B1": (1, 0, 0), "B2": (0, 1, 0), "B3": (0, 0, 1), "C": (Fr(1, 2), Fr(1, 2), 0), "P": (Fr(1, 2), Fr(1, 2), 0), "D": (Fr(1, 3),) * 3, "E": (Fr(1, 3),) * 3, "F": (Fr(1, 6), Fr(1, 6), Fr(2, 3))}
SECTOR = {"A": 0, "B": 0, "C": 3, "P": 3, "D": 2, "E": 2, "F": 1}


def kind(x):
    return x if x[0] == "B" else x[0]


def kinds(c):
    out = Counter()
    for x, n in c.items():
        out[kind(x)] += n
    return out


def right(c):
    """None if a rule R1 to R4 forbids the content, otherwise (k1, k2, k3)."""
    t = kinds(c)
    k = [sum((H[x][i] * n for x, n in t.items()), Fr(-1)) for i in range(3)]
    if any(x.denominator != 1 or x < 0 for x in k):
        return None
    k = tuple(int(x) for x in k)
    n3, n2, n1 = t["C"] + t["P"], t["D"] + t["E"], t["F"]
    if n1 + n2 == 0 and (k[2] or (n3 == 0 and any(k))):
        return None
    q1 = t["B1"] + t["E"] + t["P"] - 1
    q2 = t["B2"] + t["A"] + t["B3"] + Fr(n3 + n1, 2) - 2
    if q1 < 0 or q1 % 3 or q1 // 3 > k[0] or q2 < 0 or q2 % 3:
        return None
    return k


def sector(c):
    return sum(SECTOR[x[0]] * n for x, n in c.items()) % 6 == 0


def triality(c):
    s = [0] * 6
    for x, n in c.items():
        for i, t in LEGS[x].items():
            s[i] += t * n
    return not any(v % 3 for v in s)


def contents(n):
    """All contents of degree n that pass every rule."""
    ks = ["A", "B1", "B2", "B3", "C", "P", "D", "E", "F"]
    good = []
    for m in itertools.combinations_with_replacement(ks, n):
        c = Counter(m)
        if sector(c) and right(c) is not None:
            good.append(c)
    out = []
    for c in good:
        parts = []
        for x, k in c.items():
            parts.append([(x,) * k] if x in LEGS else list(itertools.combinations_with_replacement([f"{x}{i}" for i in (1, 2, 3)], k)))
        for z in itertools.product(*parts):
            d = Counter(sum(z, ()))
            if triality(d):
                out.append(d)
    return out


def text(c):
    return " ".join(x if c[x] == 1 else f"{x}^{c[x]}" for x in NAMES if c.get(x))


def main(top):
    res = {}
    for n in range(3, top + 1):
        cs = contents(n)
        res[n] = sorted(text(c) for c in cs)
        print(n, len(cs), res[n] if len(cs) < 60 else res[n][:20], flush=True)
    Path(__file__).parent.parent.joinpath("data/su3_7_contents.json").write_text(json.dumps({"what": "contents allowed in W by the exact rules of su3_7_rules.py (triality only for the gauge group)", "contents": {k: v for k, v in res.items() if k <= 6}, "numbers": {k: len(v) for k, v in res.items()}}, indent=0))


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 6)

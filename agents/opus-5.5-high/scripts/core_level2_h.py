# ruff: noqa: E501
r"""CORE-15, point 4: which class of E8 the element h has in each block, and the filters of Astra (equal cost 1/3, three full vacua, one unbroken E6) on the 441 strings of core_families_h  (R10980-R10999).
python core_level2_h.py"""
import json
from collections import Counter

import numpy as np
from core_families import ROOT8, TOL, YY, _near, group, whole
from core_families_h import KINDS, e6_elements, element

key = lambda y: tuple((np.round(36 * y) + 0.).tolist())   # noqa: E731


def cls(y):
    n = min((_near(8, key(y), 2.)**2).sum(1))
    return round(float(n), 3), group(ROOT8[whole(ROOT8 @ y)]).split(" x U(1)")[0]


print("g^2 in one E8:", cls(2 * YY), "g^4:", cls(4 * YY), "g:", cls(YY), "g^3:", cls(3 * YY))
E = {k: cls(element(k)) for k in KINDS}
for k, v in E.items():
    print("h =", k, "norm, group kept in E8:", v, "| same class as g^2:", abs(v[0] - 2 / 3) < 1e-3, "| g h and g^2 h:", [cls(j * YY + element(k)) for j in (1, 2)])
rows = json.load(open("../data/core_families_h.json"))
print("elements of E6:", list(e6_elements()))
c, keep = Counter(), []
full = {"1": -.1667, "2": -.3333, "3": -.5}
for i, d in enumerate(rows):
    k1, k2, x = tuple(d["h"][0]), tuple(d["h"][1]), d["h"][2]
    a = all(abs(v - 2 / 3) < 1e-3 for v in (E[k1][0], E[k2][0], x[0]))
    b = d["left vacuum"] == full
    e = "E6" in d["group"].split(" x ")
    three = [3, 3, 3, 3, 3, 0] in d["common reading"]
    mine = {292: "M48", 393: "M49"}.get(i)
    c["cost"] += a
    c["vacua"] += b
    c["cost, vacua"] += a and b
    c["cost, vacua, E6"] += a and b and e
    c["cost, vacua, E6, three common families"] += a and b and e and three
    c["cost, three common families"] += a and three
    c["blocks both g^2 class"] += abs(E[k1][0] - 2 / 3) + abs(E[k2][0] - 2 / 3) < 2e-3
    if a and b and e or mine:
        print(mine or "", i, k1, k2, x, "t", d["t"], "|", d["group"], "| cost 1/3 thrice:", a, "| full vacua:", b, "| E6 left:", e, "| common reading:", d["common reading"], "| net", d["net"])
        keep.append(i)
print(dict(c))
assert TOL

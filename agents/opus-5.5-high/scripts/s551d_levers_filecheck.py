# ruff: noqa: E501
"""Checks F = 0 and D = 0 at the points of data/s551d_levers_points_quoted.json from that file alone (mpmath, 60 digits). Run in scripts/."""

import json

import mpmath as mp

q = json.load(open("../data/s551d_levers_points_quoted.json"))
mp.mp.dps = 60
Q = q["D: Q (field, direction)"]
xi = [mp.mpf(t) for t in q["D: xi, 58 digits (sum of Q |v|^2 at the stored point of the source)"]]
w = q[
    "D: direction of the unbroken hidden U(1) (no field of the support is charged; Q along it is rounding noise of 1e-17)"
]
for k, p in q["points"].items():
    v = [mp.mpc(mp.mpf(a), mp.mpf(b)) for a, b in p["v (re, im)"]]
    F = [mp.mpc(0)] * 62
    for e, (a, b) in zip(q["W"]["exponents"], q["W"]["coefficients"], strict=True):
        for i, pi in e:
            t = mp.mpc(mp.mpf(a), mp.mpf(b)) * pi * v[i] ** (pi - 1)
            for j, pj in e:
                if j != i:
                    t *= v[j] ** pj
            F[i] += t
    d = [sum(abs(v[i]) ** 2 * mp.mpf(Q[i][a]) for i in range(62)) - xi[a] for a in range(len(xi))]
    al = sum(mp.mpf(a) * b for a, b in zip(w, d, strict=False)) / sum(mp.mpf(a) ** 2 for a in w)
    d2 = [b - al * mp.mpf(a) for a, b in zip(w, d, strict=False)]
    print(
        k,
        "on",
        sum(t != 0 for t in v),
        "sum|F|^2",
        mp.nstr(sum(abs(t) ** 2 for t in F), 3),
        "|D|",
        mp.nstr(max(abs(t) for t in d2), 3),
        "along U(1)",
        mp.nstr(al, 3),
    )

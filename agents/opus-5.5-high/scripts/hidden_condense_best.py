# ruff: noqa: E501
"""Supergravity minimum of the dilaton for one condensate with W0 (task hidden-condense, point 3), with the functions of hidden_condense_min.py.

For a pure factor (level k, Casimir C) whose matter weighs P = eps^K: W0 that puts the minimum at x, V there, masses of the two parts of S, effect of the charged vevs of the
anomalous U(1) (rho = K / (a r), exact in rho), uplift by hand 1/r^n to V = 0 (n = 1, 2, 3), and how much x moves for a W0 or a P changed by a factor 10.
Run: python FILE OUT.json NAME k C K [EPS X] ...
"""

import json
import sys
from math import pi

import hidden_condense_min as hm
from scipy.optimize import brentq


def case(name, k, c, K, eps, x):
    p = eps**K
    a, e = hm.term(p, k, c)
    w0 = hm.single(x, k, c)[0] * p
    r = x / 2 / pi
    res = {"name": name, "k": k, "C": c, "K": K, "eps": eps, "x": x, "P": p, "W0": w0}
    for lab, rho in (("neutral", 0.0), ("with the anomalous U(1)", K / (e * r))):
        d = hm.Dilaton([(a, e)], w0, rho, x)
        s = complex(r / 2)
        res[lab] = {"rho": rho, "V (M_P^4)": d.v(s), "V / (3 m_3/2^2 M_P^2)": d.v(s) / (3 * (d.m32(s) / hm.MP) ** 2), "m_3/2 (GeV)": d.m32(s), "masses of S (GeV)": d.masses(s)}
        for n in (1, 2, 3):
            d = hm.Dilaton([(a, e)], w0, rho, x, 0.0, n)
            res[lab][f"uplift r^-{n} to V = 0"] = hm.lifted(d, r / 2)
    move = {}
    for f in (0.1, 10.0):
        g = lambda y, f=f: hm.single(y, k, c)[0] / hm.single(x, k, c)[0] - f  # noqa: E731
        move[f"W0 / P times {f}"] = 1.0 * brentq(g, 0.3, 60) if g(0.3) * g(60) < 0 else None
    res["x of the minimum"] = move
    return res


if __name__ == "__main__":
    out, rest, all_ = sys.argv[1], sys.argv[2:], []
    while rest:
        n, k, c, K, eps, x = rest[:6]
        rest = rest[6:]
        all_.append(case(n, int(k), int(c), float(K), float(eps), float(x)))
        print(json.dumps(all_[-1], indent=1))
    with open(out, "w", encoding="utf8", newline="\n") as fo:
        json.dump(all_, fo, indent=1)
        fo.write("\n")

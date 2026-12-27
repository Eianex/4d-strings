# ruff: noqa: E501
"""Unit of the vevs against the unification scale of the heterotic string (units-rerun).

L = -F^2 / (4 g^2), generators with trace 1/2 in the fundamental, level k: g^2 k = g_st^2 = 4 kappa^2 / alpha',
kappa = 1 / M_P. So U = 1 / sqrt(alpha') = g_st M_P / 2. The unification scale (hep-th/9205070, DR scheme) is
M_s = 2 e^((1 - gamma)/2) 3^(-3/4) / sqrt(2 pi alpha').
Fayet-Iliopoulos: S -> S + i c theta cancels the anomaly if c k / 4 = sum Q T(R) / (16 pi^2), and sum Q T(R) / k
= Tr Q / 24, so c = Tr Q / (96 pi^2) and D = sum Q |phi|^2 + c M_P^2 g_st^2 / 2 = sum Q |phi|^2
+ Tr Q / (48 pi^2 alpha').
Run: python FILE FIELDS.json    (output of a2cubed_flat_fields.py for content 28)
"""

import json
import sys
from fractions import Fraction
from math import exp, log, pi, sqrt

M_P = 2.435323e18  # GeV, reduced
GAMMA = 0.5772156649015329
MS_1 = 5.27e17  # GeV, unification scale over g_st as the scripts use it


def g_st(x):
    """x = 1 / alpha_st."""
    return sqrt(4 * pi / x)


def vev_unit(x):
    """1 / sqrt(alpha') in GeV."""
    return g_st(x) * M_P / 2


def unification(x):
    return vev_unit(x) * 2 * exp((1 - GAMMA) / 2) * 3 ** (-0.75) / sqrt(2 * pi)


# The one change of the reruns: ln of (unit of the vevs / unification scale). It does not depend on x.
# SHIFT = 0 gives back the published numbers.
SHIFT = log(vev_unit(1) / (MS_1 * g_st(1)))


def anomaly(path):
    """sum Q T(R) / k against Tr Q / 24 for colour and weak force, in every Cartan direction, exact."""
    d = json.load(open(path, encoding="utf8"))
    f = d["fields"]
    n = len(f[0]["x"])
    simple = d["simple x"][:3]
    gram = d["I gram x 36"]

    def dot(a, b):  # fields hold q.b_i, so contract with the inverse Gram matrix
        return sum(a[i] * inv[i][j] * b[j] for i in range(n) for j in range(n))

    inv = inverse([[Fraction(v) for v in r] for r in gram])
    out = {}
    norm = dot(simple[0], simple[0])
    for name, s in (("colour", simple[0]), ("weak", simple[2])):
        # lambda = s.q * 2 / s.s is the Dynkin label; T(R) = sum lambda^2 / 4
        ss = dot(s, s)
        lab = [2 * dot(a["x"], s) / ss for a in f]
        assert all(v.denominator == 1 for v in lab)
        out[name] = [sum(v * v * a["x"][i] for v, a in zip(lab, f, strict=True)) / 4 for i in range(n)]
        assert ss == norm
    out["Tr"] = [sum(a["x"][i] for a in f) for i in range(n)]
    return out


def inverse(m):
    n = len(m)
    a = [r + [Fraction(int(i == j)) for j in range(n)] for i, r in enumerate(m)]
    for c in range(n):
        p = next(i for i in range(c, n) if a[i][c])
        a[c], a[p] = a[p], a[c]
        a[c] = [v / a[c][c] for v in a[c]]
        for i in range(n):
            if i != c and a[i][c]:
                a[i] = [u - a[i][c] * v for u, v in zip(a[i], a[c], strict=True)]
    return [r[n:] for r in a]


if __name__ == "__main__":
    print("1/sqrt(alpha') / g_st, GeV", f"{vev_unit(4 * pi):.4g}")
    print("unification scale / g_st from the formula", f"{unification(4 * pi):.4g}")
    print("ratio", round(exp(SHIFT), 4))
    for x in (5.585, 6.3, 8, 10, 12):
        print(f"x = {x}: g_st {g_st(x):.3f}, vev unit {vev_unit(x):.3g}, unification {MS_1 * g_st(x):.3g}")
    a = anomaly(sys.argv[1])
    print("Tr Q", a["Tr"])
    for k in ("colour", "weak"):
        ratio = {str(24 * v / t) if t else ("0" if v == 0 else "bad") for v, t in zip(a[k], a["Tr"], strict=True)}
        print(f"24 sum Q T / Tr Q, {k}: {ratio} (must be the level, 2)")

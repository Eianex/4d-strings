# ruff: noqa: E501, E741
r"""Forces at one loop for any hypercharge normalisation k_Y (task order6-hyper).

At the string scale M_s = 5.27e17 GeV sqrt(4 pi / x) the inverse couplings must be (x, x, k x) for (colour, weak, hypercharge with Q = 1/6).  A pair of mass m_p gives L_p = ln(M_s / m_p) between 0 and ln(M_s / m_S).
Two combinations do not see x:   sum k_p L_p = T1,  sum l_p L_p = T2   with   k_p = ((1 + k) b3 - b2 - bY) / 2,  l_p = b2 - b3;  k = 5/3 gives back triangle.py.
bounds(k)     the edges of the polygon of the vectors (k_p, l_p): (normal, its product with each kind, what must be added)
miss(k, n)    linear programme: least error of the three 1/alpha with at most n[p] pairs of each kind, over x; and the masses
alone(k)      which kinds (one or two) close the forces, with the logarithms needed
Run: python FILE  (writes data/order6hyper_forces.json)
"""

import itertools
import json
from collections import Counter
from fractions import Fraction as Fr
from math import exp, log, pi
from pathlib import Path

import numpy as np
from relations3_forces import INV, MZ, SM, SUSY
from scipy.optimize import linprog
from triangle import B, string_mass

KINDS = "QudLe8W"
SLOPE = {p: np.array([float(z) for z in B[p]]) for p in KINDS}
DATA = Path(__file__).resolve().parents[1] / "data"


def vector(k, p):
    b = B[p]
    return ((1 + Fr(k)) * b[0] - b[1] - b[2]) / 2, Fr(b[1] - b[0])


def light(x, ms):
    """1/alpha at the string scale without extra pairs, and that scale."""
    big = string_mass(x)
    return INV - SM * log(ms / MZ) / 2 / pi - (SM + SUSY) * log(big / ms) / 2 / pi, big


def target(k, x, ms):
    r, _ = light(x, ms)
    return np.array([-pi * (r[1] + r[2] - (1 + float(k)) * r[0]), 2 * pi * (r[1] - r[0])])


def bounds(k, x, ms, kinds=KINDS):
    out = []
    V = {p: vector(k, p) for p in kinds}
    T = target(k, x, ms)
    seen = set()
    for a, b in V.values():
        d = np.lcm(a.denominator, b.denominator)
        n = (int(b * d), int(-a * d))
        g = np.gcd(*n)
        n = (int(n[0] // g), int(n[1] // g))
        for s in (1, -1):
            v = (s * n[0], s * n[1])
            if v in seen:
                continue
            seen.add(v)
            need = v[0] * T[0] + v[1] * T[1]
            if need > 0:
                out.append((v, {p: v[0] * w[0] + v[1] * w[1] for p, w in V.items()}, float(need)))
    return out


def miss(k, n, ms, xs=None, target_only=False):
    """n: {kind: number of pairs, or None for no limit}.  Returns (least largest error of 1/alpha, x, {kind: sum of logarithms})."""
    kinds = [p for p in n if n[p] != 0]
    best = (99.0, None, None)
    for x in np.arange(1, 25.01, 0.25) if xs is None else xs:
        r, big = light(x, ms)
        cap = log(big / ms)
        A = np.array([SLOPE[p] / 2 / pi for p in kinds]).T.reshape(3, len(kinds))
        rhs = r - x * np.array([1, 1, float(k)])
        one = np.ones((3, 1))
        s = linprog(np.r_[np.zeros(len(kinds)), 1], A_ub=np.r_[np.c_[A, -one], np.c_[-A, -one]], b_ub=np.r_[rhs, -rhs], bounds=[(0, None if n[p] is None else n[p] * cap) for p in kinds] + [(0, None)], method="highs")
        if s.status == 0 and s.fun < best[0] - 1e-9:
            best = float(s.fun), float(x), dict(zip(kinds, map(float, s.x[:-1]), strict=True))
    return best


def fewest(k, n, ms, xs=None):
    """Least sum of logarithms that closes the forces exactly (None if it cannot), with the content n."""
    kinds = [p for p in n if n[p] != 0]
    best = None
    for x in np.arange(1, 25.01, 0.125) if xs is None else xs:
        r, big = light(x, ms)
        cap = log(big / ms)
        A = np.array([SLOPE[p] / 2 / pi for p in kinds]).T.reshape(3, len(kinds))
        s = linprog(np.ones(len(kinds)), A_eq=A, b_eq=r - x * np.array([1, 1, float(k)]), bounds=[(0, None if n[p] is None else n[p] * cap) for p in kinds], method="highs")
        if s.status == 0 and (best is None or s.fun < best[0] - 1e-9):
            best = float(s.fun), float(x), dict(zip(kinds, map(float, s.x), strict=True)), big
    return best


def pairs(e):
    """Extra pairs of a live model of order6, those swallowed by heavy gauge bosons taken away (the light Higgs pair too)."""
    import order6_class as cl
    import order6_close as K
    import order6_full as f
    import order6_residual as R

    P = [np.array(p) / 2 for p in e["P1,P2,A x2"]]
    w, J, _, S, Y, den = R.model(P, *e["torsion"], e["Y"])
    C, E = Counter(), Counter()
    key = lambda x: (*np.rint(K.T @ x).astype(int).tolist(), round(6 * float(x @ Y) * den) / den)  # noqa: E731
    for x, m in zip(w / 6, J[:, 6].tolist(), strict=True):
        C[key(x)] += m
    for x in f.gauge_roots(S):
        E[key(x)] += 1
    out = {n: int(min(C[k], C[k[1], k[0], k[2], -k[3]]) - E[k]) for k, n in cl.KIND.items()}
    out["L"] -= 1
    rest = {str(k): v for k, v in C.items() if min(k[:3]) >= 0 and k not in cl.KIND and (k[1], k[0], k[2], -k[3]) not in cl.KIND and k != (0, 0, 0, 0)}
    return out, rest


if __name__ == "__main__":
    K173 = Fr(17, 3)
    out = {"k, l": {str(k): {p: [str(z) for z in vector(k, p)] for p in KINDS} for k in (Fr(5, 3), K173, Fr(29, 3))}}
    for k in (Fr(5, 3), K173):
        print("k_Y", k, "T", target(k, 8, 3e3))
        for v, c, need in bounds(k, 8, 3e3):
            print("  ", v, {p: str(z) for p, z in c.items()}, "need", round(need, 1))
    out["bounds 17/3, x = 8, 3 TeV"] = [[v, {p: str(z) for p, z in c.items()}, round(need, 2)] for v, c, need in bounds(K173, 8, 3e3)]
    print("no pairs, best miss for several k_Y")
    for k in (Fr(5, 3), Fr(3), Fr(11, 3), Fr(14, 3), K173, Fr(29, 3), Fr(41, 3), Fr(53, 3)):
        row = {"none": miss(k, {}, 3e3)[0]}
        for r in (1, 2):
            for c in itertools.combinations(KINDS, r):
                m = miss(k, dict.fromkeys(c), 3e3)
                if m[0] < 0.3:
                    row["".join(c)] = [round(m[0], 3), m[1], {p: round(v, 1) for p, v in m[2].items()}]
        print(k, row)
        out[f"k_Y {k}: kinds with miss below 0.3"] = row
    rows = []
    for e in json.loads((DATA / "order6_live.json").read_text()):
        n, rest = pairs(e)
        for ms in (1e3, 3e3, 1e5):
            m, f = miss(Fr(e["k_Y"]), n, ms), fewest(Fr(e["k_Y"]), n, ms)
            row = {"id": e["id"], "group": e["group"], "pairs": n, "other charges": rest, "m_S": ms, "miss": round(m[0], 3), "x of the miss": m[1]}
            if f:
                row |= {"closes": True, "x": f[1], "M_s": f[3], "sum of ln(M_s/m)": {p: round(v, 2) for p, v in f[2].items() if v > 1e-6}, "masses if all pairs of the kind are equal (GeV)": {p: float(f"{f[3] * exp(-v / n[p]):.2g}") for p, v in f[2].items() if v > 1e-6}}
            rows.append(row)
            print(row)
    out["live models"] = rows
    (DATA / "order6hyper_forces.json").write_text(json.dumps(out, indent=1) + "\n")

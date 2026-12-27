# ruff: noqa: E501
r"""Referee's checks of origin.md, written without its anomaly scripts (task origin-2).

quarks(D): in the Z3 models (spectra from origin_strings, whose charges are the only input) take every colour SU(3) and every weak SU(2) that commutes with it and count
  A3 = net triplets (cubic index) and N = net (3,2) (cubic index x 2 x index).  Prediction for one B field: D = 8: A3 k2 = 12 N; D = 4: A3 = 0; D = 6: N = 0.
exotic(): field theory in D = 8 with N != 0, no net triplet and no anomaly in colour and weak force, thanks to a (3bar, 3): the hypothesis on extra coloured matter is needed above level 1.
factor(): where the 4 of mu = 4 t comes from, for N_c colours, N_g families and any levels (exact).
planes(): two exchanged sets of five charge planes against the stored A2^3 models.   Run: python FILE
"""

import json
import pathlib
from collections import Counter
from fractions import Fraction as F

import numpy as np
import sympy as sp
from origin2_weights import cusp


def indices(weights, net, a, b, c):
    """(A3, N) for colour roots a, b (a.b = -1) and a weak root c orthogonal to both; roots of norm 2, level 1."""
    w = (2 * a + b) / 3
    x, y = weights @ w, weights @ c / 2
    net = net / 2       # D = 4k: each particle appears again as minus the conjugate of the other hand
    return float((net * x**3).sum() / (2 / 9)), float((net * x**3 * y**2).sum() / (2 / 9 / 2))


def quarks(D, tries=60):
    import origin_strings as st

    out, rng = Counter(), np.random.default_rng(1)
    for s in st.classes(D):
        r = st.model(s, D)
        if not r["net"]:
            continue
        p, n = np.array(list(r["net"]), float) / 18, np.array(list(r["net"].values()), float)
        e, a = s
        v = np.concatenate([3 * st.REP[x] for x in e] + [6 * np.array([1, -1, 0]) * t for t in a])
        roots = st.left(s, D, k=0, dual=False)
        roots = roots[((roots**2).sum(1) == 648) & (roots @ v % 324 == 0)] / 18
        g = np.rint(roots @ roots.T)
        for i in rng.permutation(len(roots))[:tries]:
            j = np.flatnonzero(g[i] == -1)
            if len(j):
                j = rng.choice(j)
                for k in {int(z) for z in rng.permutation(np.flatnonzero((g[i] == 0) & (g[j] == 0)))[:20]}:
                    a3, nn = indices(p, n, roots[i], roots[j], roots[k])
                    out[abs(round(a3, 6)), abs(round(nn, 6)), round(a3 / nn, 6) if abs(nn) > 1e-9 else None] += 1
    return out


def exotic():
    """All colour-weak terms of I_10 for left-handed 4 (3,2) + (3b,3) + 5 (3b,1), as polynomials; p1 s, c s and a s must vanish."""
    x, y1, y2 = sp.symbols("x y1 y2")
    c3, c2, c1 = (y1, y2, -y1 - y2), (x, -x), (0,)
    bar, tri = tuple(-z for z in c3), (2 * x, 0, -2 * x)
    f = [(4, c3, c2), (1, bar, tri), (5, bar, c1)]
    return {n: sp.expand(sum(m * (u + v) ** n for m, cu, cv in f for u in cu for v in cv)) for n in (1, 3, 5)}, "net (3,2) = 4, net triplets = 8 - 3 - 5 = 0"


def level_two(e, a, colour, weak):
    """Net matter of a D = 8 string under a subgroup SU(3) x SU(2) embedded in several simple factors.
    colour = list of pairs (a_i, b_i) of roots, one per copy; weak = list of roots; levels = number of copies.  Returns {(dim, Dynkin of SU(3), spin): net}."""
    import origin_strings as st

    net = st.model((e, a), 8)["net"]
    p, n = np.array(list(net), float) / 18, np.array(list(net.values()), float)
    lab = Counter()
    d1 = np.rint(p @ sum(np.array(x[0]) for x in colour)).astype(int)
    d2 = np.rint(p @ sum(np.array(x[1]) for x in colour)).astype(int)
    s = np.rint(p @ sum(np.array(x) for x in weak)).astype(int)
    for k in zip(d1.tolist(), d2.tolist(), s.tolist(), n.tolist(), strict=True):
        lab[k[:3]] += k[3]
    # peel off representations: SU(2) by differences, SU(3) by the Weyl numerator (net content = coefficient of the shifted dominant weight in character x denominator)
    out = Counter()
    den = [((0, 0), 1), ((-2, 1), -1), ((1, -2), -1), ((-3, 0), 1), ((0, -3), 1), ((-2, -2), -1)]
    for (x, y, z), m in lab.items():
        for (u, v), sg in den:
            for w, sh in ((0, 1), (-2, -1)):
                out[x + u, y + v, z + w] += sg * sh * m
    assert all(abs(v - round(v)) < 1e-9 for v in out.values())
    return {k: round(v) for k, v in out.items() if abs(v) > 1e-9 and min(k) >= 0 and k[0] != k[1]}


def d8_level_two():
    """(1) the SU(9)^2 string without tachyons: colour = 3 of one SU(9) with 3bar of the other, weak = diagonal of two SU(2) of the first; (2) the SO(14) string: colour in SO(6), weak = diagonal of two SU(2) of SO(8)."""
    import origin_strings as st

    res = {}
    for name, e, a, k in (("SU(9)^2", (8, 8), (1,), 72), ("SO(14)", (0, 4), (1,), 84)):
        v = np.concatenate([3 * st.REP[x] for x in e] + [6 * np.array([1, -1, 0]) * t for t in a])
        r = st.left((e, a), 8, k=0, dual=False)
        r = r[((r**2).sum(1) == 648) & (r @ v % 324 == 0)] / 18
        one = [x for x in r if (abs(x[:8]) < 1e-9).all() and (abs(x[8:16]) > 1e-9).any()]
        two = [x for x in r if (abs(x[8:]) < 1e-9).all()]
        assert k == len(one)
        rng = np.random.default_rng(5)

        def chain(roots, want, seen, rng=rng):
            """Random roots with prescribed products with the ones already chosen."""
            while True:
                x = roots[rng.integers(len(roots))]
                if all(round(float(x @ y)) == w for y, w in zip(seen, want, strict=True)):
                    return x

        found = Counter()
        for _ in range(40):
            a1 = chain(one, [], [])
            b1 = chain(one, [-1], [a1])
            w1 = chain(one, [0, 0], [a1, b1])
            w2 = chain(one, [0, 0, 0], [a1, b1, w1])
            if name == "SO(14)":
                copies = [[(a1, b1)]]
            else:
                a2 = chain(two, [], [])
                b2 = chain(two, [-1], [a2])
                copies = [[(a1, b1), (a2, b2)], [(a1, b1), (b2, a2)]]
            for c in copies:
                m = level_two(e, a, c, [w1, w2])
                found[tuple(sorted(m.items()))] += 1
        res[name] = found
    return res


def factor():
    """mu (1 + N_g (r - r0)) = r N_c t + (r - r0) delta_u + (r - r0 + 1) delta_d - delta_e, r = (k2 + kY) / (2 k3), r0 = N_c q_u^2 = (N_c + 1)^2 / (4 N_c)."""
    nc, ng, t, hu, hd, su, sd, se, r = sp.symbols("N_c N_g t H_u H_d SU SD SE r")   # SU = sum over families of Q + u, SD = Q + d, SE = L + e
    qu, qd = (1 + 1 / nc) / 2, (1 / nc - 1) / 2
    # fermion of a field of charge x: x - t/2; gaugino: t/2.  Indices: colour doubled; electric charge squared.
    colour = nc * t + (su - ng * t) + (sd - ng * t)
    parts = {"W gauginos": t, "Higgsinos": hu + hd - t, "up": nc * qu**2 * (su - ng * t), "down": nc * qd**2 * (sd - ng * t), "electrons": se - ng * t}
    du, dd, de = su + ng * hu - ng * t, sd + ng * hd - ng * t, se + ng * hd - ng * t
    r0 = nc * qu**2
    lhs = sp.expand(sum(parts.values()) - r * colour)
    rhs = (hu + hd) * (1 + ng * (r - r0)) - r * nc * t - (r - r0) * du - (r - r0 + 1) * dd + de
    assert sp.simplify(lhs - rhs) == 0
    return {"identity": True, "factor at r = r0": sp.factor(r0 * nc), "values N_c = 1..7": [r0.subs(nc, k) * k for k in range(1, 8)],
            "factor for N_c = 3 and any r": sp.factor(3 * r / (1 + ng * (r - sp.Rational(4, 3))))}


def planes():
    """For every stored A2^3 model: eigenvalues -1 of the left twist and the part of y^2 = 5/3 inside exchanged blocks.  Two exchanged orthogonal sets of five planes need at least five and the whole 5/3."""
    data = json.loads((pathlib.Path(__file__).parents[1] / "data" / "a2cubed_wide.json").read_text(encoding="utf8"))
    import origin_551d as o

    flip = {2: 1, 6: 2, 8: 0}
    out = Counter()
    for m, lat, fr in o.stored():
        c = data["cases"][m["case"]]
        minus = 0
        for i, (kind, j, s) in enumerate(zip(c["blocks"], c["perm"], c["sign"], strict=True)):
            if j != i:
                minus += F(int(kind), 2)
            elif s == -1:
                minus += flip[int(kind)]
        inside = sum((F(x["y^2"]) for x in lat.read(*fr)["F by orbit of blocks"] if x["nu"] == "swap"), F(0))
        name = "M1" if m["key"] == "551D40AD725A" else ""
        out[name, int(minus), str(inside)] += 1
    return dict(out)


if __name__ == "__main__":
    for D in (8, 6, 4):
        q = quarks(D)
        print("D =", D, "| pairs (colour, weak):", sum(q.values()), "| ratios A3/N found:", {k[2] for k in q}, "| (|A3|, |N|):", sorted({k[:2] for k in q}))
    print("D = 8 exotic set:", exotic())
    for name, f in d8_level_two().items():
        for c, k in f.items():
            print("  subgroup SU(3) x SU(2)_2 of", name, "| draws", k, "| net (Dynkin labels of SU(3), 2 x spin): number", dict(c))
    print("factor 4:", factor())
    print("planes (model, eigenvalues -1, y^2 in exchanged blocks): models", planes())
    print("m - n allowed for net spinors of SO(2m) at level 1:", [d for d in range(17) if cusp(12 + d)])

# ruff: noqa: E501, N803, N806
r"""Superpartner scale m_S from the three forces, for every stored A2^3 content, before any vacuum (task high-scale, questions 2 to 5).

Exact for given m_S and string coupling: each extra pair has 0 <= ln(M_s/m) <= its floor, so the errors of the three 1/alpha form a zonotope; the least largest error is
    max over n of (n.q - h(n)) / |n|_1,  h(n) = sum_p max(0, n.b_p) cap_p / 2 pi,  n = every cross product of two generators (pairs and the three unit errors).
This contains the six inequalities of triangle.py and the third equation that they leave out: the common coupling x = 1/alpha_string fixes M_s = 5.27e17 GeV sqrt(4 pi / x).
LIGHT at m_S besides the superpartners: nothing; one Q pair (the mass from K that the invisible Z3 forces in 15 contents); one L and one e pair.
FLOORS: least mass of the extra pairs, in M_s.  Threshold allowance EPS: largest error accepted in each 1/alpha.  x >= XMIN keeps the coupling weak.
Loops: one; or two for the Standard Model and for the superpartners with the light set (heavy pairs always one loop).
Run: python FILE OUT.json
"""

import ast
import itertools
import json
import sys
from functools import lru_cache
from math import log, pi
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from relations3_forces import INV, LEVEL, MZ, SM, SUSY, slope  # noqa: E402

DATA = Path(__file__).resolve().parents[1] / "data"
NAMES = {"551D40AD725A": "M1", "0D0A9B9832EE": "M2", "B565D9970A05": "M3", "C14C91A0588D": "M4", "E62FC0CF2572": "M5", "E16B8B00F3E2": "M6", "0EF54B38C4FD": "M7", "A2875013B181:0:2": "M9", "5FFD60EB0115": "M11", "681DC3917E31": "M12", "C20-D627C772": "M13", "40658D881442": "M14", "3D9BBDB6B447": "M15", "B5D572C08D8E": "M16", "A2875013B181": "M17", "774B35277CC6": "M18"}
LOGS = np.round(np.arange(3.5, 15.01, 0.1), 2)
X = np.arange(1, 16.01, 0.1)
XMIN, EPS = 3.0, 0.3
FLOORS = (1e-1, 1e-2, 1e-3, 1e-4)
SETS = {"none": {}, "Q": {"Q": 1}, "Le": {"L": 1, "e": 1}}
T3, D3 = {(0, 0): 0, (1, 0): 0.5, (0, 1): 0.5, (1, 1): 3, (2, 0): 2.5, (0, 2): 2.5}, {(0, 0): 1, (1, 0): 3, (0, 1): 3, (1, 1): 8, (2, 0): 6, (0, 2): 6}


@lru_cache(None)
def beta(kind):
    """(b3, b2, bY) of one pair; exotic kinds are written (l1, l2, 2T, 6Y) and are complex."""
    if not kind.startswith("("):
        return np.array([float(z) for z in slope(kind)])
    a, b, w, y = ast.literal_eval(kind)
    c, w = (a, b), w + 1
    return 2 * np.array([T3[c] * w, D3[c] * w * (w * w - 1) / 12, D3[c] * w * y**2 / 36])


def big(x):
    return 5.27e17 * np.sqrt(4 * pi / x)


@lru_cache(None)
def left(light, loops=1, a3=0.1180, shift=(0.0, 0.0, 0.0)):
    """q = 1/alpha(M_s) - k x of the light spectrum: array (m_S, x, force). shift: added to 1/alpha at m_S (split superpartners)."""
    lt = sum((n * beta(k) for k, n in SETS[light].items()), np.zeros(3))
    B, out = big(X), np.empty((len(LOGS), len(X), 3))
    if loops == 1:
        inv = np.array([1 / a3, *INV[1:]])
        for i, e in enumerate(LOGS):
            out[i] = inv - np.outer(np.log(B / MZ), SM) / 2 / pi - np.outer(np.log(B / 10**e), SUSY + lt) / 2 / pi
    else:
        from e6_charm_running import HIGGS, SMF, susy
        from e6_high_scale import standard
        from scipy.integrate import solve_ivp

        reps = [*SMF, *HIGGS, *{"none": [], "Q": [(2, 1, 2, 3)], "Le": [(2, 3, 2, 1), (2, 6, 1, 1)]}[light]]
        b, bb = susy(reps)
        for i, e in enumerate(LOGS):
            z = standard(172.60, 125.13, a3)(e * log(10))

            def rhs(t, w):
                a, g = 1 / np.maximum(w[:3], 0.5), 4 * pi / np.maximum(w[:3], 0.5)
                dy = 6 * w[3] ** 2 - 16 / 3 * g[2] - 3 * g[1] - 13 / 15 * g[0]
                return np.r_[-b / 2 / pi - bb @ a / 8 / pi**2 + np.array([26 / 5, 6, 4]) * w[3] ** 2 / 32 / pi**3, w[3] * dy / 16 / pi**2]

            s = solve_ivp(rhs, (e * log(10), log(2e18)), np.r_[4 * pi / z[:3] ** 2, z[3] / np.sin(np.arctan(1.6))], rtol=1e-7, atol=1e-8, dense_output=True).sol
            v = s(np.log(B))
            out[i] = np.c_[v[2], v[1], 5 / 3 * v[0]]
    return out + np.array(shift) - X[:, None] * LEVEL


def normals(kinds):
    g = [beta(k) for k in kinds] + list(np.eye(3))
    n = np.array([np.cross(a, b) for a, b in itertools.combinations(g, 2)])
    n = n[np.abs(n).sum(1) > 1e-9]
    n = np.unique((n / np.abs(n).sum(1)[:, None]).round(12), axis=0)
    return np.r_[n, -n]


def miss(groups, light="none", loops=1, xmin=XMIN, a3=0.1180, shift=(0.0, 0.0, 0.0), where=False):
    """Least largest error of 1/alpha for each m_S of LOGS.  groups: [(kind, number, floor)], floor in M_s, or a function of (m_S array, M_s array) giving a mass in GeV."""
    q = left(light, loops, a3, shift)
    keep = X >= xmin - 1e-9
    q, B = q[:, keep], big(X[keep])
    n = normals(sorted({k for k, *_ in groups}))
    v = q @ n.T                                                                 # (m_S, x, normal)
    for k, c, f in groups:
        cap = np.log(B / f(10.0 ** LOGS[:, None], B)) if callable(f) else np.full((1, len(B)), -log(f))
        v = v - np.maximum(0, n @ beta(k)) * (c * np.maximum(cap, 0))[..., None] / 2 / pi
    e = np.maximum(v.max(2), 0)
    return (e.min(1), X[keep][e.argmin(1)]) if where else e.min(1)


def window(m, eps=EPS):
    """[least, largest] log10 m_S with miss <= eps on the grid; None if none; and whether it has holes."""
    ok = np.flatnonzero(m <= eps + 1e-9)
    if not len(ok):
        return None
    return [float(LOGS[ok[0]]), float(LOGS[ok[-1]])]


def contents():
    return {k: c["pairs"] for k, c in json.load(open(DATA / "controlled_sets_forces.json"))["contents"].items()}


def groups(pairs, light, floor, dfloor=None, danger=None):
    """Extra pairs left after taking the light set out; None if the content does not have them. dfloor for the d pairs (only danger of them if given)."""
    p = dict(pairs)
    for k, n in SETS[light].items():
        p[k] = p.get(k, 0) - n
        if p[k] < 0:
            return None
    out = []
    for k, n in p.items():
        if n and k == "d" and dfloor is not None:
            m = n if danger is None else danger
            out += [(k, m, dfloor)] * (m > 0) + [(k, n - m, floor)] * (n - m > 0)
        elif n:
            out.append((k, n, floor))
    return out


def dangerous():
    """{key: d pairs that couple to baryon and lepton number at once} for the 15 contents with one Q pair of mass from K."""
    return {r["key"]: r["dangerous d pairs"] for r in json.load(open(DATA / "m15_physics_floor.json"))["contents of pattern {Q}"]}


# ---------------------------------------------------------------- proton: least mass of a d pair for a product c of its two couplings
def six(c, years=2.4e34):
    from triangle import mass6

    return mass6(c, years)


@lru_cache(None)
def dfloor(c, k5=None):
    """GeV.  Dimension six: 3.2e15 sqrt(c) (p -> e pi0, 2.4e34 years).  Dimension five, only without the Z3: M m_S >= k5 c GeV^2."""
    m6 = six(c)
    return lambda ms, B: np.minimum(np.maximum(m6, (k5 or 0) * c / ms), B)


def spread(ws):
    ws = [w for w in ws if w]
    if not ws:
        return None
    a = np.array(ws)
    return {"contents with a window": len(ws), "lower end: least, median, largest": np.quantile(a[:, 0], (0, 0.5, 1)).round(1).tolist(), "upper end": np.quantile(a[:, 1], (0, 0.5, 1)).round(1).tolist()}


def main(out):
    from collections import Counter

    cs, dz = contents(), dangerous()
    memo = {}

    def win(pairs, light, floor, d=None, danger=None, eps=(EPS,), **k):
        key = (tuple(sorted(pairs.items())), light, floor, d if not callable(d) else id(d), danger, tuple(sorted(k.items())))
        if key not in memo:
            g = groups(pairs, light, floor, d, danger)
            memo[key] = None if g is None else miss(g, light, **k)
        return [None if memo[key] is None else window(memo[key], e) for e in eps]

    res = {"note": __doc__, "all contents": {}, "fifteen": {}, "named": {}}
    H = (4.0, 10.5)
    # 1. every content, three light sets, four floors, two allowances, one and two loops
    for light in SETS:
        has = {k: p for k, p in cs.items() if groups(p, light, 0.1) is not None}
        for f in FLOORS:
            for lo in (1, 2):
                r = {k: win(p, light, f, eps=(0.3, 1.0), loops=lo) for k, p in has.items()}
                for i, e in enumerate((0.3, 1.0)):
                    w = {k: v[i] for k, v in r.items()}
                    s = spread(w.values()) or {"contents with a window": 0}
                    s |= {"of": len(has), "contains 10^8.5": sum(bool(v) and v[0] <= 8.5 <= v[1] for v in w.values()), "contains 3 TeV": sum(bool(v) and v[0] <= 3.5 for v in w.values()), "nothing between 1e4 and 10^10.5": sum(bool(v) and (v[1] < H[0] or v[0] > H[1]) for v in w.values()), "median width": round(float(np.median([v[1] - v[0] for v in w.values() if v] or [0])), 1)}
                    res["all contents"][f"light {light}, floor {f:g}, allowance {e:g}, loops {lo}"] = s
                    print(light, f, e, lo, s, flush=True)
    # 2. the fifteen with the Z3: floors, allowance, coupling, loops, split partners
    split = {"gauginos and higgsino at m_S/3": tuple(-log(3) * z / 2 / pi for z in (2, 2, 2 / 3)), "gauginos and higgsino at 3 m_S": tuple(log(3) * z / 2 / pi for z in (2, 2, 2 / 3)), "Q pair at m_S/3": tuple(-log(3) * z / 2 / pi for z in beta("Q")), "Q pair at 3 m_S": tuple(log(3) * z / 2 / pi for z in beta("Q"))}
    for k, n in dz.items():
        p, row = cs[k], {"name": NAMES.get(k), "pairs": cs[k], "dangerous d": n}
        for f in FLOORS:
            row[f"all above {f:g}, allowance 0.3 and 1"] = win(p, "Q", f, eps=(0.3, 1.0))
        row["all above 0.01, two loops"] = win(p, "Q", 1e-2, loops=2)[0]
        row["all above 0.01, x >= 1"] = win(p, "Q", 1e-2, xmin=1.0)[0]
        row["all above 0.01, x >= 5"] = win(p, "Q", 1e-2, xmin=5.0)[0]
        row["all above 0.01, alpha_s one sigma"] = [win(p, "Q", 1e-2, a3=a)[0] for a in (0.1171, 0.1189)]
        row["all above 0.01, split"] = {q: win(p, "Q", 1e-2, shift=s)[0] for q, s in split.items()}
        for c in (1.0, 0.05):
            for f in (1e-2, 1e-3):
                row[f"dangerous d with coupling product {c:g}, others above {f:g}"] = win(p, "Q", f, dfloor(c), n)[0]
                row[f"the same, two loops: {c:g}, {f:g}"] = win(p, "Q", f, dfloor(c), n, loops=2)[0]
        m, x = miss(groups(p, "Q", 1e-2), "Q", where=True)
        i = int(m.argmin())
        row["least miss at 0.01: value, log10 m_S, x"] = [round(float(m[i]), 2), float(LOGS[i]), round(float(x[i]), 1)]
        row["miss at 0.01, 3 TeV"] = round(float(m[0]), 2)
        res["fifteen"][k] = row
        print(k, json.dumps(row), flush=True)
    # 3. contents without that symmetry: all d dangerous, dimension five open
    for light in ("none", "Q"):
        for c in (1.0, 0.05, 1e-3):
            for k5 in (1.4e27, 1.4e28):
                d = dfloor(c, k5)
                w = {k: win(p, light, 1e-2, d)[0] for k, p in cs.items() if groups(p, light, 0.1) is not None}
                s = spread(w.values()) or {"contents with a window": 0}
                res["all contents"][f"proton, no Z3: light {light}, product {c:g}, K5 {k5:.1e}, others above 0.01"] = s | {"of": len(w), "window above 1e4 GeV and below 10^10.5": sum(bool(v) and v[1] >= 4 and v[0] <= 10.5 for v in w.values())}
                print(light, c, k5, s, flush=True)
    for k, n in NAMES.items():
        if k in cs:
            res["named"][n] = {"pairs": cs[k]} | {f"light {q}, all above {f:g}": win(cs[k], q, f)[0] for q in ("none", "Q") if groups(cs[k], q, 0.1) is not None for f in FLOORS}
            print(n, res["named"][n])
    # 4. which inequality binds: light Q, floor 0.01
    bind = Counter()
    for k in dz:
        g = groups(cs[k], "Q", 1e-2)
        n = normals(sorted({z for z, *_ in g}))
        for i in (0, 45):
            q = left("Q")[i][X >= XMIN]
            v = q @ n.T - sum(np.maximum(0, n @ beta(z)) * c * -log(f) / 2 / pi for z, c, f in g)
            j = np.unravel_index(v.max(1).argmin(), (len(v),))[0]
            bind[f"m_S = 10^{LOGS[i]:g}: normal (color, weak, 6Y) " + str((n[v[j].argmax()] / np.abs(n[v[j].argmax()]).max()).round(2).tolist())] += 1
    res["binding inequality in the fifteen, floor 0.01"] = dict(bind)
    print(bind)
    json.dump(res, open(out, "w"), indent=0)


if __name__ == "__main__":
    main(sys.argv[1])

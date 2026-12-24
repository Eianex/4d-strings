"""One-loop forces of A6 (0, 0) and A6 (1, 2) with their exact string thresholds.

1/alpha_a(M_Z) = k_a x + Delta_a / 4 pi + [b_SM ln(M_s/M_Z) + sum_j db_j ln(M_s/M_j)] / 2 pi, x =
1/alpha_st,
M_s = 5.27e17 GeV sqrt(4 pi / x). Ranges and definitions: the criterion in
reports/local-z3xz6-thresholds.md.
Miss = largest |difference| of the three, least over x and the common superpartner mass (1-10 TeV).
Run: python FILE OUT.json
"""

import itertools
import json
import sys
from math import log, pi

import e6_dot_three_forces as f
import numpy as np
from scipy.optimize import linprog

K = np.array([2, 2, 10 / 3])
C_B, C_K = 0.0680012222997, -9.887510598013  # z3xz6_thresholds_formula.py
SUSY = np.array([float(sum(d[i] for d in f.SPART.values())) for i in range(3)])
DB = {  # one pair (or one weak triplet): colour, weak, Y
    "d": (1, 0, 2 / 3),
    "L": (0, 1, 1),
    "e": (0, 0, 2),
    "T": (0, 2, 0),
    "t1/6": (1, 0, 1 / 6),
    "D0": (0, 1, 0),
    "s1/2": (0, 0, 1 / 2),
}
FLOOR = {"d": 1e16, "t1/6": 1e12, "D0": 1e12, "s1/2": 1e12, "L": 1e3, "e": 1e3, "T": 1e3}
# copies (one L pair is the Higgs pair), least k of what must be light, b of the spectrum
MODELS = {
    "A6 (0, 0)": (
        {"d": 4, "t1/6": 7, "D0": 7, "s1/2": 23, "L": 7, "e": 5, "T": 1},
        {"T": 7},
        (8, 17, 130 / 3),
    ),
    "A6 (1, 2)": (
        {"d": 4, "t1/6": 8, "D0": 5, "s1/2": 22, "L": 7, "e": 6, "T": 1},
        {},
        (9, 15, 45),
    ),
}
# number of singlet vevs of each copy: largest D-flat set, small one (5 = nothing found up to 4)
ORDERS = {
    ("A6 (0, 0)", "largest"): {
        "d": [1] * 4,
        "t1/6": [1] * 5 + [4] * 2,
        "D0": [1] * 4 + [2] + [4] * 2,
        "s1/2": [1] * 17 + [2] * 6,
        "L": [1] * 5 + [2] * 2,
        "e": [1] * 2 + [4] * 3,
        "T": [7],
    },
    ("A6 (0, 0)", "small"): {
        "d": [1] + [5] * 3,
        "t1/6": [1] * 4 + [4] * 3,
        "D0": [1] * 3 + [4] * 4,
        "s1/2": [1] * 9 + [2] * 5 + [4] * 9,
        "L": [1] * 2 + [2] * 3 + [4] * 2,
        "e": [4] * 3 + [5] * 2,
        "T": [7],
    },
    ("A6 (1, 2)", "largest"): {
        "d": [1] * 4,
        "t1/6": [1] * 5 + [2] * 3,
        "D0": [1] * 4 + [4],
        "s1/2": [1] * 16 + [2] * 4 + [4] * 2,
        "L": [1] * 5 + [2] * 2,
        "e": [1] * 5 + [2],
        "T": [4],
    },
    ("A6 (1, 2)", "small"): {
        "d": [1] * 3 + [4],
        "t1/6": [1] * 3 + [2] * 2 + [4] * 3,
        "D0": [1] * 2 + [4] * 3,
        "s1/2": [1] * 10 + [2] + [4] * 11,
        "L": [1] * 4 + [2] * 3,
        "e": [1] * 3 + [4] * 2 + [5],
        "T": [5],
    },
}
XS = np.arange(5, 25.001, 0.05)


class Fit:
    def __init__(self, model, thr=True):
        self.n, self.light, b = MODELS[model]
        self.g = {t: np.array(DB[t], float) * c for t, c in self.n.items()}
        assert np.allclose(sum(self.g.values()) + np.array([-3, 1, 11]), b)
        self.delta = (C_B * np.array(b) + C_K * K) / 4 / pi * thr

    def rhs(self, x):
        m = f.ms(x)
        return f.INV - f.SM * log(m / f.MZ) / 2 / pi - K * x - self.delta

    def bounds(self, t, x):
        m = f.ms(x)
        lo = -self.light[t] * log(0.3) / 2 / pi if t in self.light else 0.0
        return lo, log(m / FLOOR[t]) / 2 / pi

    def lp(self, x, types, goal=None, cap=None, fixed=None):
        """Least miss (goal None) or the least / largest log of a type with miss <= cap."""
        r, m, fixed = self.rhs(x), f.ms(x), fixed or {}
        a = np.array([SUSY, *(self.g[t] for t in types)]).T
        bd = [(log(m / 1e4) / 2 / pi, log(m / 1e3) / 2 / pi)]
        for t in types:
            u = log(m / fixed[t]) / 2 / pi if t in fixed else None
            bd.append((u, u) if t in fixed else self.bounds(t, x))
        n = a.shape[1]
        one = np.ones((3, 1))
        c = np.zeros(n + 1)
        if goal is None:
            c[n] = 1
        else:
            c[1 + types.index(goal[0])] = goal[1]
        s = linprog(c, np.block([[a, -one], [-a, -one]]), np.r_[r, -r], bounds=[*bd, (0, cap)])
        return s

    def miss(self, types, xs=XS, fixed=None):
        best = (99.0, None, None)
        for x in xs:
            s = self.lp(x, types, fixed=fixed)
            if s.status == 0 and s.fun < best[0] - 1e-9:
                u = s.x[:-1]
                best = (
                    float(s.fun),
                    float(x),
                    dict(
                        zip(["susy", *types], (f.ms(x) * np.exp(-2 * pi * u)).tolist(), strict=True)
                    ),
                )
        return best

    def center(self, types, cap):
        """Masses in the middle of the exact region: the LP point is a vertex, so average the
        extremes."""
        pts = []
        for x in XS[::4]:
            for t in types:
                for sg in (1, -1):
                    s = self.lp(x, types, (t, sg), cap)
                    if s.status == 0:
                        pts.append(log(f.ms(x)) - 2 * pi * s.x[1:-1])
        return {t: float(np.exp(np.mean(pts, 0)[i])) for i, t in enumerate(types)} if pts else None

    def window(self, types, t, cap, fixed=None):
        lo, hi = np.inf, 0.0
        for x in XS[::2]:
            for sg in (1, -1):
                s = self.lp(x, types, (t, sg), cap, fixed)
                if s.status == 0:
                    m = float(f.ms(x) * np.exp(-2 * pi * s.x[1 + types.index(t)]))
                    lo, hi = min(lo, m), max(hi, m)
        return [lo, hi] if hi else None

    def fast_miss(self, t3):
        """Least miss over x and the superpartner mass for the shifts t3(x) = sum_j g_j t_j:
        [points]."""
        best = np.full(t3(10.0).shape[0], 99.0)
        for x in XS[::2]:
            r = self.rhs(x) - t3(x)
            for m in (1e3, 10**3.5, 1e4):
                best = np.minimum(best, np.abs(r - SUSY * log(f.ms(x) / m) / 2 / pi).max(1))
        return best

    def fraction(self, types, caps=(0.5, 1, 2), n=60):
        """Share of the allowed box of log masses (flat) with a miss below each cap."""
        box = []
        for t in types:
            top = f.ms(12.0) * np.exp(-2 * pi * self.bounds(t, 12.0)[0])
            box.append(np.geomspace(FLOOR[t], top, n))
        ma = np.array(list(itertools.product(*box)))
        g = np.array([self.g[t] for t in types])
        m = self.fast_miss(lambda x: np.maximum(np.log(f.ms(x) / ma), 0) / 2 / pi @ g)
        return {str(c): float((m <= c).mean()) for c in caps}


def one_number(fit, order, rng, n=10000):
    """Masses eps^k M_s with coefficients 1, and with log-uniform coefficients in [1/3, 3]."""

    def shift(eps, coef=None):
        def t3(x):
            top, tot = log(f.ms(x)), 0
            for i, (t, ks) in enumerate(order.items()):
                k = np.array(ks, float)
                y = -k[None] * np.log(eps)[:, None]
                if coef is not None:
                    y = y - coef[i]
                y = np.clip(y, 0, top - log(1e3))
                tot = tot + y.sum(1)[:, None] * np.array(DB[t]) / 2 / pi
            return tot

        return t3

    eps = np.geomspace(1e-3, 1, 241)
    m = fit.fast_miss(shift(eps))
    i = int(m.argmin())
    best = np.full(n, 99.0)
    coef = [rng.uniform(-log(3), log(3), (n, len(k))) for k in order.values()]
    fr = {}
    for e in np.geomspace(1e-3, 1, 61):
        y = fit.fast_miss(shift(np.full(n, e), coef))
        best = np.minimum(best, y)
        if abs(e - 0.1) < 1e-6:
            fr["eps = 0.1"] = {str(c): float((y <= c).mean()) for c in (0.5, 1, 2)}
    fr["best eps for each draw"] = {str(c): float((best <= c).mean()) for c in (0.5, 1, 2)}
    fr["median miss, best eps"] = float(np.median(best))
    near = {str(e): float(m[np.abs(eps - e).argmin()]) for e in (0.03, 0.1, 0.2, 0.3, 0.5, 1.0)}
    return {
        "miss": float(m[i]),
        "eps": float(eps[i]),
        "miss at eps": near,
        "coefficients 1/3 to 3": fr,
    }


def lowest(fit, masses, x):
    """Smallest 1/alpha of the three forces between M_Z and M_s (straight lines between masses)."""
    ms = f.ms(x)
    marks = sorted([f.MZ, ms, *(m for m in masses.values() if m < ms)])
    out = []
    for mu in marks:
        v = f.INV - f.SM * log(mu / f.MZ) / 2 / pi
        for t, m in masses.items():
            if m < mu:
                v = v - (SUSY if t == "susy" else fit.g[t]) * log(mu / m) / 2 / pi
        out.append(v)
    return np.min(out, 0).tolist()


def main(out):
    res = {}
    for name, (count, light, _) in MODELS.items():
        rng = np.random.default_rng(6580)
        res[name] = r = {}
        for thr in (False, True):
            fit = Fit(name, thr)
            forced = list(light)
            cand = [t for t in count if t not in light]
            tab = {}
            for n in range(3):
                for c in itertools.combinations(cand, n):
                    ty = [*forced, *c]
                    m = fit.miss(ty, XS[::4])
                    m = min(m, fit.miss(ty, XS[np.abs(XS - m[1]) < 0.3]), key=lambda y: y[0])
                    tab[" + ".join(ty) or "none"] = {"miss": m[0], "x": m[1], "masses": m[2]}
            r["with thresholds" if thr else "without"] = tab
            print("==", name, "thresholds", thr, "Delta/4pi", fit.delta.round(4))
            for t, v in sorted(tab.items(), key=lambda y: y[1]["miss"])[:12]:
                print(
                    f"  {t:20s} miss {v['miss']:.3f} x {v['x']:.2f}",
                    {a: f"{b:.1e}" for a, b in v["masses"].items()},
                )
        r["windows"] = w = {}
        for t, v in tab.items():
            ty = t.split(" + ")
            if v["miss"] > 2 or t == "none":
                continue
            w[t] = d = {"fraction of the box": fit.fraction(ty) if len(ty) < 3 else None}
            cen = fit.center(ty, max(0.05, v["miss"] + 0.02))
            m = fit.miss(ty, XS[::2], fixed=cen)
            d["centre"] = {
                "masses": cen,
                "miss": m[0],
                "x": m[1],
                "lowest 1/alpha": lowest(fit, m[2], m[1]),
            }
            for cap in (0.5, 1, 2):
                if cap < v["miss"]:
                    continue
                d[f"free, {cap}"] = {q: fit.window(ty, q, cap) for q in ty}
                d[f"others fixed, {cap}"] = {
                    q: fit.window(ty, q, cap, {a: b for a, b in cen.items() if a != q}) for q in ty
                }
            print(
                name,
                t,
                "miss",
                round(v["miss"], 3),
                "centre",
                {a: f"{b:.1e}" for a, b in cen.items()},
                "x",
                round(m[1], 2),
                "low",
                np.round(d["centre"]["lowest 1/alpha"], 1),
                "box",
                d["fraction of the box"],
            )
            for q, z in d.items():
                if "," in q:
                    print(
                        "    ",
                        q,
                        {
                            a: b
                            and [f"{y:.1e}" for y in b] + [round(float(np.log10(b[1] / b[0])), 2)]
                            for a, b in z.items()
                        },
                        flush=True,
                    )
        r["one number"] = {}
        for (mod, s), o in ORDERS.items():
            if mod == name:
                assert {t: len(k) for t, k in o.items()} == count
                r["one number"][s] = y = one_number(fit, o, rng)
                print(name, "one number", s, json.dumps(y), flush=True)
        with open(out, "w", encoding="utf8", newline="\n") as h:
            json.dump(res, h, indent=0)


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf8")
    main(sys.argv[1])

"""Can a condensate fix the coupling in A6 (0, 0), A6 (1, 2), A8 (2, 1)? (task z3xz6-dilaton)

mesons   A6: the doublets that no mass can remove; hypercharge of their six mesons. SU(2) with four
         doublets has Pf M = Lambda^4 (hep-th/9402044): some meson is nonzero.
masses   A8, SU(2)_1 kept: lowest order of the Y = +-1 doublet mass, and the largest prod m that the
         D-flat vevs allow, |v|^2 = y / (48 pi^2 alpha'), coefficients 1 or 10, each m <= M_s, for
         sum |v|^2 alpha' <= 1/2 or 1 (beyond that the expansion in vevs is not under control).
forces   A8, SU(2)_1 kept: x = 1/alpha_st for which one loop fits within 0.5 with n free masses, the
         Y = +-1 hidden doublets (two e pairs) at most at M_s 0.3^7; range of their mass.
potential  K = -ln(S + Sbar) + sum |v|^2 with the vevs on the D-flat orbit (heavy vector integrated
         out: K'' = (1 + r)^-1 / (2 Re S)^2, r <= sum |v|^2 / M_P^2), w = N 7.07 (.216)^3 prod^(1/2)
         exp(-4 pi^2 S) as in e6_dilaton_hidden.scale. One condensate; one condensate plus constant.
         x is the one the forces fit without thresholds. Exact thresholds of z3xz6-thresholds
         (2edc4a04), 1/alpha_a = k_a x' + (0.0680012 b_a - 9.8875106 k_a) / 4 pi: they shift x' to
         x = x' - 0.787 for every group and add 0.0054 b_a, b = sum T - 6 = -2 for SU(2)_1.
combined  m_3/2 at every x, with the mass of the hidden Y = +-1 pair taken from the force fit.
Run: SIB as in z3xz6_dilaton_hidden.py, whose output it reads: python FILE SIB [--save]
"""

import itertools
import json
import math
import sys
from fractions import Fraction as Fr
from pathlib import Path

import e6_dilaton_racetrack as rt
import numpy as np
import z3xz6_check_flat as fl
import z3xz6_check_orders as zo
import z3xz6_dilaton_hidden as hd
from scipy.optimize import brentq, linprog, minimize

PI, MP = math.pi, 2.435e18
SHIFT, HID = 9.8875106 / 4 / PI, -2 * .0680012 / 4 / PI
C0 = 2 * 2.5 * .216**3 * 2**1.5


def mesons(d):
    out = {}
    for n in ("A6", "A6_t1_l2"):
        y = []
        for w, k in d[n]["factors"][0]["cannot be paired"].items():
            y += [Fr(int(w.split(")")[0].split(",")[-1]), 6)] * k
        out[n] = {"doublets Y": [str(a) for a in y],
                  "meson Y": [str(a + b) for a, b in itertools.combinations(y, 2)]}
        assert len(y) == 4 and all(a + b for a, b in itertools.combinations(y, 2))
    return out


def masses(x, ids):
    """Best prod of the four doublet-pair masses over the D-flat vevs of ids (local optimum of 12
    starts, so a lower bound of the maximum)."""
    s7 = zo.Search(x.f, ids, 7)
    low = {k: len(s7.matches((28, 97), k)) for k in range(1, 7)}
    mono = {}

    def add(key, pair, k):
        mono[key] = [tuple(map(int, r)) for r in s7.allowed(pair, s7.matches(pair, k))]
    add("1", (28, 97), 7)
    add("1/2", (43, 80), 1)
    neutral = {4: (114, 115), 5: (145, 146), 6: (205, 206), 7: (287, 288)}
    for a, b in itertools.combinations(neutral, 2):
        for k in range(1, 5):
            add((a, b), (neutral[a][0], neutral[b][1]), k)
            if mono[a, b]:
                break
    assert zo.invariant(x.f, (28, 97, *mono["1"][0]))
    a, b = x.system(ids)
    pos = {i: j for j, i in enumerate(ids)}
    lo = linprog(np.ones(len(ids)), A_eq=a, b_eq=b)
    best = {}
    rng = np.random.default_rng(66)
    for match in (((4, 5), (6, 7)), ((4, 6), (5, 7)), ((4, 7), (5, 6))):
        keys = ["1", "1/2", *match]
        if not all(mono[k] for k in keys):
            continue
        for coef, cap in itertools.product((1., 10.), (.5, 1.)):
            ub, lim = np.ones((1, len(ids))), cap * 48 * PI**2
            top = (-1e9,)
            for _ in range(12):
                y = linprog(rng.exponential(size=len(ids)), A_eq=a, b_eq=b, A_ub=ub,
                            b_ub=lim, bounds=(1e-6, None)).x
                y = .5 * y + .5 * linprog(rng.exponential(size=len(ids)), A_eq=a, b_eq=b,
                                          A_ub=ub, b_ub=lim, bounds=(1e-6, None)).x
                old = -1e9
                for _ in range(8):
                    lv = .5 * np.log(y / 48 / PI**2)
                    pick = [max(mono[k], key=lambda m: sum(lv[pos[i]] for i in m)) for k in keys]
                    # concave: maximise sum min(0, log coef + sum lv) by SLSQP on y
                    n = np.zeros((4, len(ids)))
                    for r, m in enumerate(pick):
                        for i in m:
                            n[r, pos[i]] += 1
                    cons = [{"type": "eq", "fun": lambda t: a @ t - b, "jac": lambda t: a},
                            {"type": "ineq", "fun": lambda t, lim=lim: lim - t.sum()}]

                    def val(t, n=n, coef=coef):
                        e = math.log(coef) + n @ (.5 * np.log(np.maximum(t, 1e-9) / 48 / PI**2))
                        return -np.minimum(0, e).sum()

                    r = minimize(val, y, method="SLSQP", constraints=cons,
                                 bounds=[(1e-6, 400)] * len(ids), options={"maxiter": 60})
                    if (np.abs(a @ r.x - b).max() < 1e-6 and r.x.sum() < lim * 1.001
                            and val(r.x) < val(y)):
                        y = r.x
                    e = -val(y)
                    if e > top[0]:
                        vals = [math.log(coef) + sum(.5 * math.log(y[pos[i]] / 48 / PI**2)
                                                     for i in m) for m in pick]
                        top = e, pick, [math.exp(min(0, v)) for v in vals], float(y.sum())
                    if e - old < 1e-6:
                        break
                    old = e
            best[f"{match} coefficient {coef:g}, sum <= {cap:g}"] = {
                "prod m / M_s^4": math.exp(top[0]),
                "masses (Y = 1, Y = 1/2, neutral, neutral)": top[2], "vevs": top[1],
                "sum |v|^2 alpha'": top[3] / 48 / PI**2}
    # prod m exp(-8 pi^2 S) neutral: charges of the 8 doublets = Tr q / 12 = minus the vevs
    pairs = [i for t in ((28, 29), (43, 44), (79, 80), (96, 97), *neutral.values()) for i in t]
    tot = x.q[pairs].sum(0) // 2
    vev = x.q[[i for k in ("1", "1/2", (4, 5), (6, 7)) for i in mono[k][0]]].sum(0)
    ok = bool(not (tot + vev).any() and not (12 * tot - x.t).any())
    return {"prod m exp(-8 pi^2 S) neutral, 14 charges, exact": ok,
            "monomials of Y = +-1 mass by k (charges)": low, "at k = 7, allowed": len(mono["1"]),
            "least sum |v|^2 alpha'": float(lo.fun) / 48 / PI**2, "best": best}


def forces(sib):
    import z3xz6_sib_forces as sfo

    rows = json.loads((sib / "z3xz6_siblings.json").read_text(encoding="utf8"))["rows"]
    r = next(t for t in rows if t["model"] == ["A8", 2, 1])
    ty0 = sfo.setup(r)
    keep = json.loads(json.dumps(r))
    keep["pairs"]["(0, 0, 0, 6)"] -= 2
    ty1 = sfo.setup(keep)
    ty1["hidden e"] = {"n": 2, "db": sfo.db((0, 0, 0, 6), 6, 2), "floor": 1e3, "class": "n",
                       "light k": 7}
    lev, out = (2, 2, Fr(10, 3)), {}
    xs = np.arange(5, 14.01, .5)
    for name, ty in (("SU(2)_1 broken", ty0), ("SU(2)_1 kept", ty1)):
        cand = [t for t in ty if not ty[t]["light k"]]
        for n in range(4):
            fit = {}
            for c in itertools.combinations(cand, n):
                for x in xs:
                    m = sfo.miss(lev, ty, c, [x])
                    if m[0] <= .5 and (x not in fit or m[0] < fit[x][0]):
                        fit[x] = m[0], c, m[2]
            miss = min(sfo.miss(lev, ty, c, xs)[0] for c in itertools.combinations(cand, n)
                       ) if n < 3 else None
            out[f"{name}, {n} free masses"] = {
                "least miss": miss,
                "x within 0.5": [float(min(fit)), float(max(fit))] if fit else None,
                "examples": {str(x): fit[x][1:] for x in sorted(fit)}}
            print(name, n, out[f"{name}, {n} free masses"], flush=True)
    return out


def dw(s, w, w0, r):
    """V e^-(sum |v|^2) and D_S W for real S; w = w(s), a = 4 pi^2; w0 real of opposite sign."""
    a = 4 * PI**2
    big = w + w0
    return ((1 + r) * (2 * s * a * w + big)**2 - 3 * big**2) / 2 / s


def potential(prods, xs=(5, 6, 7, 8, 9, 10, 11, 12, 14)):
    a, out = 4 * PI**2, {}
    s = np.linspace(.05, 2.4, 40001)                     # x = 0.6 to 30
    mono = {}
    for r in (0, .1, .5):
        for sig in (0, .1, .5):                          # sum |v|^2 = sig at Re S = 1, times 1/s
            v = np.log(dw(s, np.exp(-a * (s - .05)), 0, r)) + sig / s
            i = np.flatnonzero(np.diff(np.sign(np.diff(v))))
            mono[f"r = {r}, sum |v|^2 = {sig}/Re S"] = len(i)
    out["stationary points of V, one condensate, 1/alpha 0.6 to 30"] = mono
    z = np.linspace(.1, 5, 490001)
    v = np.exp(-z) / z * ((z + 1)**2 - 3)
    out["control: 2 a Re S of the only maximum, expected sqrt 2"] = float(z[np.argmax(v)])
    c = rt.study(8 * PI**2 * np.array([1 / 6, 1 / 7]), np.array([1., -.3]), 42 / 4 / PI)
    out["control SU(6) x SU(7)"] = [c[0], c[1][0][0]]
    out["table"] = [{"prod m": name, **point(x, p)} for name, p in prods.items() for x in xs]
    return out


def point(x, p):
    """Condensate and constant at the visible coupling x; two methods for the vacuum."""
    a, s0 = 4 * PI**2, (x + SHIFT) / 4 / PI
    w = C0 * math.sqrt(p) * math.exp(-PI * (x + HID))
    w0 = -w * (1 + 2 * a * s0)                           # D_S W = 0

    def v(u):
        return dw(u, w * math.exp(-a * (u - s0)), w0, 0) / w0**2

    g = brentq(lambda u: v(u + 1e-5) - v(u - 1e-5), s0 - .015, s0 + .02)
    assert abs(g - s0) < 1e-3 * s0 and v(g) < min(v(g - .01), v(g + .01)), (g, s0)
    k = MP / math.sqrt(2 * s0)
    return {"x": x, "m_3/2 scale of the condensate alone (GeV)": k * w,
            "W0 needed (M_P^3)": abs(w0), "m_3/2 with W0 (GeV)": k * abs(w + w0)}


def combined(fits):
    out = []
    for n in (2, 3):
        for x, e in fits[f"SU(2)_1 kept, {n} free masses"]["examples"].items():
            x = float(x)
            m = float(e[1]["hidden e"]) / (5.27e17 * math.sqrt(4 * PI / x))
            for name, rest in (("others at M_s", 1.), ("others at 0.3, 0.3^4, 0.3^4", .3**9)):
                out.append({"free masses": n, "Y = 1 pair / M_s": m, "rest": name,
                            **point(x, m * rest)})
    return out


def main(sib, save):
    sib = Path(sib)
    d = json.loads((hd.DATA / "z3xz6_dilaton_hidden.json").read_text(encoding="utf8"))
    res = {"mesons": mesons(d)}
    print(res)
    hd.patch(sib)
    x = fl.Flat("A8_t2_l1")
    ids = d["A8_t2_l1"]["factors"][0]["flat set that keeps it"]["ids"]
    res["masses"] = masses(x, ids)
    print(json.dumps(res["masses"], indent=1), flush=True)
    b = res["masses"]["best"]
    prods = {"all at M_s": 1.}
    for c in ("1", "10"):
        for cap in ("0.5", "1"):
            t = f"coefficient {c}, sum <= {cap}"
            prods["best D-flat, " + t] = max(v["prod m / M_s^4"] for k, v in b.items()
                                             if k.endswith(t))
    prods["Y = 1 pair at 0.3^7, the rest at M_s"] = .3**7
    prods["Y = 1 pair at 0.3^7, the rest at 0.3, 0.3^4, 0.3^4"] = .3**16
    res["potential"] = potential(prods)
    for k, v in res["potential"].items():
        if k != "table":
            print(k, v)
    for r in res["potential"]["table"]:
        print([f"{t:.2g}" if isinstance(t, float) else t for t in r.values()])
    res["forces"] = forces(sib)
    res["combined"] = combined(res["forces"])
    for r in res["combined"]:
        print([f"{t:.2g}" if isinstance(t, float) else t for t in r.values()])
    if save:
        (hd.DATA / "z3xz6_dilaton_scale.json").write_text(
            json.dumps(res, separators=(",", ":"), default=str) + "\n", encoding="utf8",
            newline="\n")


if __name__ == "__main__":
    main(sys.argv[1], "--save" in sys.argv)

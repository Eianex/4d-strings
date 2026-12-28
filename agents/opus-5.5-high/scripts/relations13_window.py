# ruff: noqa: E501, E741
r"""lambda(M_s) >= 0, joined forces and y_t <= g at the same masses, without supersymmetry; declared tests B1 to B3  (task relations-13)

Standard Model at two loops, extra pairs in the forces at one loop, no coupling of them to the Higgs, M_s = 5.27e17 g GeV, one free mass per kind between 1 TeV and M_s (the conventions of relations12_scales.py).
B1: least and largest lambda(M_s) over the masses that join the forces (gap < 0.4 in 1/alpha): successive linear programmes with the numerical gradient, for each 1/alpha = x.
Run: python relations13_window.py FILTERED.json OUT.json      (FILTERED: nosusy_confine_scan + nosusy_confine_filter on the 17 strings of the stored list)
"""
import json
import sys
import time

import numpy as np
from e6_high_scale import sm_rhs, standard
from nosusy_e6_forces import MZ, SM, A, beta
from relations12_scales import C, run
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, linprog

GOOD = "../data/nosusy_e6_good.json"
MIN = np.log(1e3)


def contents(path):
    out = {}
    for o in json.loads(open(path).read()):
        if not o.get("gap"):
            continue
        n = {}
        for t in o["neutral pairs"]:
            n["", *t[:3]] = n.get(("", *t[:3]), 0) + t[3]
        for t in o["charged pairs"] + o["held pairs"]:
            n["H", *t[:3]] = n.get(("H", *t[:3]), 0) + t[4]
        sp = [(k[0], tuple(k[1:]), v) for k, v in sorted(n.items())]
        out.setdefault(json.dumps([o["V"], o["kY"], sp]), (o["V"], o["kY"], sp, o["HN"]))
    good = min(json.loads(open(GOOD).read()), key=lambda o: o["gap"])
    out["whole"] = (good["V"], good["kY"], [("", tuple(t[:3]), t[3]) for t in good["pairs"]], "whole charges, best")
    return list(out.values())


def programme(sp, kY, x, w, gap=.4):
    """Extreme point of w.l over the masses that join the forces at 1/alpha = x."""
    b = np.array([n * beta(k) for _, k, n in sp]) / (2 * np.pi)
    Ms = 5.27e17 * np.sqrt(4 * np.pi / x)
    need = A - SM / (2 * np.pi) * np.log(Ms / MZ) - np.array([1, 1, kY]) * x
    r = linprog(w, A_ub=np.vstack([b.T, -b.T]), b_ub=np.r_[need + gap, gap - need], bounds=(0, np.log(Ms) - MIN), method="highs")
    return (Ms, r.x) if r.status == 0 else None


def couplings(sp, x, Ms, l, **c):
    return run(sp, (x, Ms, np.maximum(l, 0), 0), **(c or C))


def extreme(sp, kY, x, sign, what=lambda z: z[4]):
    """Largest (sign = 1) or least (-1) value of what(couplings at M_s) at fixed x; lambda by default."""
    o = programme(sp, kY, x, np.ones(len(sp)))
    if o is None:
        return None
    Ms, l = o
    f = lambda l: sign * what(couplings(sp, x, Ms, l))  # noqa: E731
    best = f(l), l
    for _ in range(6):
        g = np.array([(f(l + .3 * e) - f(l)) / .3 for e in np.eye(len(l))])
        n = programme(sp, kY, x, -g)[1]
        v = f(n)
        if v > best[0] + 1e-6:
            best, l = (v, n), n
        else:
            break
    return sign * best[0], best[1], Ms


def b1(path):
    out = []
    for V, kY, sp, H in contents(path):
        t0, xs, lo, hi = time.time(), [], None, None
        for x in np.arange(2, 50, 1.):
            if programme(sp, kY, x, np.ones(len(sp))) is None:
                continue
            xs.append(float(x))
            for s in (1, -1):
                v = extreme(sp, kY, x, s)
                z = couplings(sp, x, v[2], v[1])
                e = {"lambda": v[0], "1/alpha": float(x), "log10 masses": dict(zip([f"{a}{k}" for a, k, _ in sp], ((np.log(v[2]) - v[1]) / np.log(10)).round(2).tolist(), strict=True)), "y_t/g2": z[3] / z[1], "c2": z[4] / z[1]**2}
                if s > 0 and (hi is None or v[0] > hi["lambda"]):
                    hi = e
                if s < 0 and (lo is None or v[0] < lo["lambda"]):
                    lo = e
        out.append({"V": V, "kY": kY, "H": H, "pairs": [[a, *k, n] for a, k, n in sp], "joins for 1/alpha": [min(xs), max(xs)] if xs else None, "least": lo, "largest": hi, "seconds": round(time.time() - t0, 1)})
        print(V, kY, H, out[-1]["joins for 1/alpha"], lo and round(lo["lambda"], 4), hi and round(hi["lambda"], 4), out[-1]["seconds"], flush=True)
    return out


def more(path):
    """Not declared, asked after B1: largest lambda/g2^2 and largest y_t/g2 over all masses that join the forces."""
    out = []
    for V, kY, sp, H in contents(path):
        xs = [x for x in np.arange(2, 50, 1.) if programme(sp, kY, x, np.ones(len(sp))) is not None]
        if xs:
            c = [extreme(sp, kY, x, 1, lambda z: z[4] / z[1]**2)[0] for x in xs]
            y = [extreme(sp, kY, x, 1, lambda z: z[3] / z[1])[0] for x in xs]
            out.append({"V": V, "kY": kY, "H": H, "largest c2": max(c), "at 1/alpha": xs[int(np.argmax(c))], "(1 + 1/kY)/8": (1 + 1 / kY) / 8, "largest y_t/g2": max(y)})
            print({k: z if not isinstance(z, float) else round(z, 4) for k, z in out[-1].items()}, flush=True)
    return out


def at_string(sp, l0, **c):
    """Couplings at the scale of gravity with one mass exp(l0) for all of sp."""
    x, sp = 47., sp or [("", (1, 1, 0.), 0)]
    for _ in range(30):
        Ms = 5.27e17 * np.sqrt(4 * np.pi / x)
        z = run(sp, (x, Ms, np.full(len(sp), np.log(Ms) - l0), 0), **(c or C))
        y = 4 * np.pi / z[1]**2
        if abs(y - x) < 1e-6:
            break
        x = y
    return z, Ms


def b2():
    kinds = {"d": (3, 1, -.3333), "u": (3, 1, .6667), "Q": (3, 2, .1667), "L": (1, 2, .5), "e": (1, 1, 1.), "(1,2) Y = 0": (1, 2, 0.), "(1,1) Y = 1/2": (1, 1, .5), "(3,1) Y = 1/6": (3, 1, .1667)}
    out = {"none": float(at_string([], MIN)[0][4])}
    for a, k in kinds.items():
        for n in (1, 2, 3, 5, 10):
            f = lambda q: at_string([("", k, n)], q)[0][4]  # noqa: B023, E731
            q = np.linspace(MIN, np.log(2e17), 30)                      # grid: with many pairs a force has a pole before M_s for the lightest masses
            z = np.array([f(p) for p in q])
            i = np.flatnonzero((z >= 0) & (z < 1))
            out[f"{n} {a}"] = {"lambda at 1 TeV": float(z[0]) if abs(z[0]) < 1 else "a force becomes strong before M_s",
                               "log10 of the largest mass with lambda >= 0": brentq(f, q[i[-1]], q[i[-1] + 1], xtol=1e-3) / np.log(10) if len(i) else None}
    return out


def b3():
    """Least jump of lambda at M_V (Standard Model running above, vector itself not in the running) with lambda(M_s) >= 0, as r = 4 jump / g2^2; and lambda >= 0 at every scale above M_V."""
    s, out = standard(**C), []
    top = at_string([], MIN)[1]
    for q in range(3, 18):
        z = s(np.log(10.**q))
        f = lambda d: solve_ivp(sm_rhs, (np.log(10.**q), np.log(top)), np.r_[z[:4], z[4] + d], rtol=1e-8, atol=1e-10).y[4, -1]  # noqa: B023, E731
        d = 0. if f(0.) > 0 else brentq(f, 0, .3)
        out.append({"log10 M_V": q, "lambda below": float(z[4]), "least jump": d, "r": 4 * d / z[1]**2})
    return out


if __name__ == "__main__":
    if len(sys.argv) > 3:
        with open(sys.argv[2]) as fh:
            res = json.load(fh)
        res["not declared: largest c2 and y_t/g2"] = more(sys.argv[1])
        with open(sys.argv[2], "w") as fh:
            json.dump(res, fh, indent=1)
        sys.exit()
    res = {"B2": b2(), "B3": b3()}
    print(json.dumps(res, indent=0))
    res["B1"] = b1(sys.argv[1])
    with open(sys.argv[2], "w") as fh:
        json.dump(res, fh, indent=1)

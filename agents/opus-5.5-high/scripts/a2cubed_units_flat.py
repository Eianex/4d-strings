# ruff: noqa: E501
"""Forces of a2cubed-flat with vevs in 1/sqrt(alpha') (units-rerun). Same sets, seeds and grids as a2cubed_flat_{evaluate,natural}.py.

Every mass is min(M_s, e^SHIFT M_s * product of vevs); SHIFT = 0 is the published choice.
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE FIELDS SETS.json OUT.json
"""

import json
import sys
from math import exp, log, pi

import a2cubed_flat_forces as ff
import a2cubed_flat_lib as fl
import a2cubed_flat_masses as fm
import a2cubed_flat_natural as fn
import a2cubed_flat_search as fs
import a2cubed_units as un
import numpy as np


def residual(shift):
    """ff.residual with the mass of a copy at min(M_s, e^shift M_s eps^k)."""

    def new(copies, grid):
        top = np.array([log(m / t) for _, t, m, _ in ff.NEED])
        out = np.repeat(np.array([r for *_, r in ff.NEED])[None], len(grid), 0)
        for n, z in copies:
            u = np.inf if z is None else np.maximum(z * np.log(1 / np.array(grid))[:, None] - shift, 0)
            out -= np.minimum(u, top)[..., None] * np.array(ff.DB[n]) / 2 / pi
        return out, top

    return new


def scaled(sv, shift):
    return {n: [min(1.0, v * exp(shift)) for v in s] for n, s in sv.items()}


def orders(f, m):
    out = {}
    for n, (p, q) in fm.PAIRS.items():
        low = [[next((k for k in range(1, m.kmax + 1) if m.terms.get((n, i, j), {}).get(k)), 0) for j in f.of[q]] for i in f.of[p]]
        out[n] = ff.exponents(low)
    out["L"] = out["L"][:8]
    return out


def study(f, on, kmax=8):
    m, pt, res = fm.Masses(f, on, kmax), fs.exact_point(f, on), {}
    ks = orders(f, m)
    res["orders"] = ks
    draws = {}
    for s in range(100):
        for lam in (1.0, 1.12, 1.46):  # sensitivity: factor per vev, g_st and 1.3 g_st at 1/alpha_st = 10
            rng = np.random.default_rng(1000 + s)
            v0 = {i: (fn.FI * float(pt[i]) * rng.uniform(0.3, 3)) ** 0.5 * np.exp(2j * pi * rng.random()) for i in on}
            v, bad = fm.flat_point(f, v0, fn.FI)
            assert bad < 1e-6
            v = {i: lam * z for i, z in v.items()}
            sv = {n: np.linalg.svd(m.matrix(n, v, rng), compute_uv=False).tolist() for n in fm.PAIRS}
            sv["L"] = sv["L"][:-1]
            draws.setdefault(lam, []).append(sv)
    keep = ff.residual
    for tag, shift, lam in (("old", 0.0, 1.0), ("new", un.SHIFT, 1.0), ("new, g_st per vev", un.SHIFT, 1.12), ("new, 1.3 g_st per vev", un.SHIFT, 1.46)):
        r = res[tag] = {}
        w = sorted(fn.grid_miss(scaled(d, shift))[0] for d in draws[lam])
        r["miss of 100 draws: least, median, largest"] = [round(w[i], 2) for i in (0, 50, 99)]
        med = {n: np.median([d[n] for d in draws[lam]], 0).tolist() for n in fm.PAIRS}
        g = fn.grid_miss(scaled(med, shift))
        r["miss, 1/alpha_st, susy with the median masses"] = [round(float(z), 2) for z in g]
        unit = un.MS_1 * un.g_st(10) * exp(shift)
        r["median masses in GeV at 1/alpha_st = 10"] = {n: [f"{min(v * unit, un.MS_1 * un.g_st(10)):.1e}" for v in s] for n, s in med.items()}
        r["range of the lightest d and of T, 16-84 %, GeV"] = {n: [f"{q * unit:.1e}" for q in np.percentile([d[n][-1] for d in draws[lam]], [16, 84])] for n in "dST"}
        r["least tuning: decades, 1/alpha_st, susy, moves"] = fn.tuning(scaled(med, shift))
        if lam == 1.0:
            ff.residual = residual(shift)
            a = ff.miss(ks)
            r["miss, eps, 1/alpha_st, susy for one eps"] = [round(z, 3) for z in a]
            r["miss for eps = 0.05, 0.1, 0.2, 0.3"] = [round(ff.miss(ks, [e])[0], 2) for e in (0.05, 0.1, 0.2, 0.3)]
            grid = np.exp(np.linspace(log(0.03), log(0.5), 12))
            r["tuned copies"] = ff.tuned(ks, grid, most=2)
            r["best miss with 0, 1 free copies"] = [round(min(ff.fit(left(ks, c), [q[0] for q in c], grid, None)[0] for c in cs), 3) for cs in singles(ks)]
            r["sextet and triplet free: miss, eps, x, susy, masses for each eps"] = [ff.fit(left(ks, c), ["S", "T"], [e], None) for e in (0.05, 0.1, 0.2, 0.3) for c in [[("S", ks["S"][0]), ("T", ks["T"][0])]]]
    ff.residual = keep
    return res


def left(ks, chosen):
    c = [(n, z) for n, k in ks.items() for z in k]
    for q in chosen:
        c.remove(q)
    return c


def singles(ks):
    return [[]], [[q] for q in sorted({(n, z) for n, k in ks.items() for z in k}, key=str)]


def main(path, sets, out):
    f, res = fl.Fields(path), {}
    d = json.load(open(sets, encoding="utf8"))["sets"]
    for name in (n for n in d if n in ("parity_light_higgs_31", "light_higgs_46", "heavy27_dflat_F_not_zero")):
        res[name] = study(f, sorted(d[name]["index"]))
        for k, v in res[name].items():
            print(name, k, json.dumps(v, indent=None), flush=True)
        with open(out, "w", encoding="utf8", newline="\n") as fo:
            json.dump(res, fo, indent=1)
            fo.write("\n")


if __name__ == "__main__":
    main(*sys.argv[1:])

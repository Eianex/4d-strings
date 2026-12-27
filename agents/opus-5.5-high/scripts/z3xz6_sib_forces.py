"""Test 5 and table of z3xz6-siblings: one-loop couplings with the real light content.

Formulas and data of e6_dot_three_forces.py: 1/alpha_i(M_s) = k_i x, x = 1/alpha_st,
M_s = 5.27e17 GeV sqrt(4 pi / x), Y(e^c) = 1, no string thresholds. One mass for all superpartners,
1-10 TeV; x >= 5; coloured pairs of ordinary charge >= 1e16 GeV, pairs with fractional charge
>= 1e12 GeV, others >= 1 TeV. A type whose mass matrix is not full with k <= 4 vevs is LIGHT: its
mass is at most M_s 0.3^k, with its least k (5 if none is known). All the other types sit at M_s,
except the TUNED ones, with one free mass for each type. Least miss (largest |difference| in
1/alpha) with 0, 1, 2, 3 tuned types; pass if <= 0.5; linear programme for each x and subset.
Run: python FILE DEEP GENERAL OUT
"""

import itertools
import json
import sys
from ast import literal_eval
from fractions import Fraction as Fr
from math import log, pi

import e6_dot_three_forces as f
import numpy as np
from scipy.optimize import linprog

T3 = {
    (0, 0): (0, 1),
    (1, 0): (Fr(1, 2), 3),
    (0, 1): (Fr(1, 2), 3),
    (2, 0): (Fr(5, 2), 6),
    (0, 2): (Fr(5, 2), 6),
    (1, 1): (3, 8),
}
T2 = {0: 0, 1: Fr(1, 2), 2: 2}
XS = np.arange(5, 25, 0.1)
KNOWN = {("A6", 0, 0, 3.33333, "(0, 0, 2, 0)"): 7}  # z3xz6-check: least k of the weak triplet


def db(w, unit, n):
    """(db3, db2, dbY) of n pairs; self-conjugate types: doublets in pairs, others one by one."""
    t3, d3 = T3[w[:2]]
    d2, y = w[2] + 1, Fr(w[3], unit)
    two = 1 if (w[0] == w[1] and w[3] == 0 and w[2] % 2 == 0) else 2
    return tuple(n * two * a for a in (t3 * d2, T2[w[2]] * d3, d3 * d2 * y * y))


def setup(r, extra_light=None):
    unit, types = r["charge unit"], {}
    ranks = r["ranks"]
    frac = set(r["fractional"])
    for s, n in r["pairs"].items():
        w = literal_eval(s)
        higgs = abs(w[3]) == unit // 2 and w[:3] == (0, 0, 1)
        n -= higgs
        if not n:
            continue
        need, by = ranks[s]["needed"], ranks[s]["by k"]
        full = max(by.values(), default=0) >= need
        cls = "f" if s in frac else "c" if w[0] or w[1] else "n"
        floor = {"f": 1e12, "c": 1e16, "n": 1e3}[cls]
        k = None if full else KNOWN.get((*r["model"], r["kY"], s), 5)
        if extra_light and s in extra_light:
            k = extra_light[s]
        types[s] = {"n": n, "db": db(w, unit, n), "floor": floor, "class": cls, "light k": k}
    return types


def miss(levels, types, tuned, xs=XS, top=None):
    """Least miss over x for this set of tuned types: (miss, x, masses)."""
    susy = np.array([float(sum(d[i] for d in f.SPART.values())) for i in range(3)])
    names = [t for t in types if types[t]["light k"] or t in tuned]
    a = np.array([susy, *([float(z) for z in types[t]["db"]] for t in names)]).T
    best = (9e9,)
    for x in xs:
        m = f.ms(x)
        r = f.INV - f.SM * log(m / f.MZ) / 2 / pi - np.array(levels, float) * x
        bounds = [(log(m / 1e4) / 2 / pi, log(m / 1e3) / 2 / pi)]
        for t in names:
            k = types[t]["light k"]
            lo = 0.0 if not k else -k * log(0.3) / 2 / pi
            bounds.append((lo, max(lo, log(m / types[t]["floor"]) / 2 / pi)))
        n = a.shape[1]
        s = linprog(
            np.eye(n + 1)[n],
            np.block([[a, -np.ones((3, 1))], [-a, -np.ones((3, 1))]]),
            np.r_[r, -r],
            bounds=[*bounds, (0, None)],
        )
        if s.x[n] < best[0] - 1e-9:
            best = (
                float(s.x[n]),
                round(float(x), 2),
                {
                    t: f"{m * np.exp(-2 * pi * u):.1e}"
                    for t, u in zip(["susy", *names], s.x, strict=False)
                },
            )
    return best


def forces(r, extra_light=None, nmax=3):
    ty = setup(r, extra_light)
    lev = (*r["levels"], Fr(r["kY"]).limit_denominator(1000))
    out = {"light": {t: v["light k"] for t, v in ty.items() if v["light k"]}, "tuned": {}}
    cand = [t for t in ty if not ty[t]["light k"]]
    coarse = XS[::10]
    for n in range(nmax + 1):
        res = []
        for c in itertools.combinations(cand, n):
            m = miss(lev, ty, c, coarse)
            res.append((m[0], c, m[1]))
        res.sort(key=lambda t: t[0])
        fine = min(
            (miss(lev, ty, c, XS[np.abs(XS - x) < 1.01]) + (c,) for _, c, x in res[:3]),
            key=lambda t: t[0],
        )
        out["tuned"][n] = {
            "miss": round(fine[0], 3),
            "1/alpha_st": fine[1],
            "types": fine[3],
            "masses GeV": fine[2],
            "subsets within 0.5": sum(t[0] <= 0.5 for t in res),
            "of": len(res),
        }
        if fine[0] <= 0.5:
            out["least tuned"] = n
            break
    return out


def main(deep, general, out):
    gen = [json.loads(t) for t in open(general, encoding="utf8")]
    rows = []
    for line in open(deep, encoding="utf8"):
        r = json.loads(line)
        g = next(
            (g for g in gen if all(g[k] == r[k] for k in ("model", "frame", "kY", "index"))), None
        )
        why = None
        if r["D-flat"] != "yes":
            why = "2: Fayet-Iliopoulos term cannot be cancelled"
        elif g and any(
            p[2] > p[3]
            for p in g["(|D|^2/2, zero components, unbroken hidden generators, Killing rank)"]
        ):
            why = "2: an extra U(1) stays"
        if g and "ranks, all singlets" in g:
            r["ranks"] = g["ranks, all singlets"]
            r["fractional without full rank"] = g["fractional without full rank"]
            r["hidden group left"] = "diagonal SU(2)" if why is None else "U(1)"
        if why is None and r["fractional without full rank"]:
            why = "3: no full rank with k <= 4 for " + ", ".join(r["fractional without full rank"])
        if why is None and not any(int(k) <= 1 for k in r["top"]["entries by k"]):
            why = "4: no top"
        if why is None:
            r["forces"] = forces(r)
            if "least tuned" not in r["forces"]:
                why = "5: miss " + str(r["forces"]["tuned"][3]["miss"]) + " with 3 tuned masses"
        r["fails"] = why
        rows.append(r)
        print(
            r["model"],
            r["kY"],
            r["index"],
            "extras",
            r["extras"],
            "| fails",
            why,
            "|",
            json.dumps(r.get("forces", {}))[:1200],
            flush=True,
        )
    good = [r for r in rows if not r["fails"]]
    good.sort(
        key=lambda r: (
            r["extras"],
            r["forces"]["least tuned"],
            abs(r["kY"] - 10 / 3) > 1e-3,
            "0" not in r["top"]["entries by k"],
        )
    )
    print("\nranking")
    for r in good:
        print(r["model"], r["kY"], r["index"], r["extras"], r["forces"]["least tuned"], r["pairs"])
    with open(out, "w", encoding="utf8", newline="\n") as h:
        json.dump(rows, h)


if __name__ == "__main__":
    main(*sys.argv[1:])

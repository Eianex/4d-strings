# ruff: noqa: E501
"""One-loop forces of a2cubed models with the string thresholds; masses, floors and grid of a2cubed_forces.py.

1/alpha_a(M_Z) = k_a x + Delta_a / 4 pi + ..., so the thresholds enter as INV -> INV - Delta / 4 pi of
e6_dot_three_forces.py. Variants A, B, C: floors of the masses as there; one superpartner mass.
Run: python FILE survey SCAN.json OUT.json |
     python FILE ENGINE.json THRESHOLDS.json OUT.json (ENGINE: data/a2cubed.json of branch local-a2cubed)
"""

import json
import sys
from math import log, pi

import e6_dot_three_forces as f
import numpy as np
from a2cubed_forces import case

XS = np.arange(1, 60, 0.05)
INV = f.INV.copy()


def windows(name, level, delta):
    """Exact and 0.5 windows of x = 1/alpha_st, least miss, and one solution."""
    f.INV = INV - np.array(delta) / (4 * pi)
    _, v = f.scan(name, level, xs=XS, one_susy=True)

    def ends(ok):
        return [round(float(XS[ok].min()), 2), round(float(XS[ok].max()), 2)] if ok.any() else None

    ok = np.flatnonzero(v <= 0)
    i = int(ok[len(ok) // 2]) if len(ok) else int(v.argmin())
    names, g, lo, hi, r = f.setup(name, float(XS[i]), level, one_susy=True)
    s, t = f.lp(g, lo, hi, r)
    out = {
        "exact": ends(v <= 0),
        "miss <= 0.5": ends(v <= 0.5),
        "least miss": round(max(float(v.min()), 0), 4),
        "at x": round(float(XS[i]), 2),
        "one solution (GeV)": {
            a: f"{f.ms(XS[i]) * np.exp(-2 * pi * u):.1e}" for a, u in zip(names, t, strict=True)
        },
        "threshold / tree level": [
            round(float(d / 4 / pi / (k * XS[i])), 3)
            for d, k in zip(delta, f.CASES[name][0], strict=True)
        ],
        "1/alpha at M_s (tree + threshold)": [
            round(float(k * XS[i] + d / 4 / pi), 2)
            for d, k in zip(delta, f.CASES[name][0], strict=True)
        ],
    }
    assert abs(s - out["least miss"]) < 2e-3 or len(ok), (s, out["least miss"])
    f.INV = INV
    return out


def ranges(name, level, delta, x):
    """Extremes of ln(M / GeV) / ln 10 of every free mass over the exact fits at this x (linear programmes)."""
    from scipy.optimize import linprog

    f.INV = INV - np.array(delta) / (4 * pi)
    names, g, lo, hi, r = f.setup(name, x, level, one_susy=True)
    f.INV = INV
    a = np.array(g, float).T
    out = {}
    for i, n in enumerate(names):
        e = np.eye(len(names))[i]
        s = [linprog(z * e, A_eq=a, b_eq=r, bounds=[*zip(lo, hi, strict=True)]) for z in (1, -1)]
        if all(y.status == 0 for y in s):
            big = [(log(f.ms(x)) - 2 * pi * y.x[i]) / log(10) for y in s]
            out[n] = [round(float(b), 2) for b in big[::-1]]
    return out


FAM = {(0, 1, 1, 1), (1, 0, 0, -4), (1, 0, 0, 2), (0, 0, 1, -3), (0, 0, 0, 6)}


def record(content):
    """The form that case() wants: {type: [left, conjugate]}, singlets left out."""
    c = {tuple(int(float(u)) for u in k.strip("()").split(",")): v for k, v in content.items()}
    out = {}
    for t in {*c, *((a[1], a[0], a[2], -a[3]) for a in c)}:
        tc = (t[1], t[0], t[2], -t[3])
        if any(t) and (t in FAM or (tc not in FAM and t >= tc)):
            out[str(t)] = [c.get(t, 0), c.get(tc, 0)]
    return {"multiplets (l1, l2, 2T, 6Y): [left, conjugate]": out}


def survey(scan, out):
    """Variant C for every model of the scan of a2cubed_thresholds_formula.py, without and with thresholds."""
    with open(scan, encoding="utf8") as fo:
        models = json.load(fo)
    res = []
    for r in models:
        f.CASES["m"] = case(record(r["content"]))
        d = [x * k for x, k in zip(r["Delta/k"], (2, 2, 10 / 3), strict=True)]
        a, b = (windows("m", "C", x) for x in ([0, 0, 0], d))
        row = {
            "content row": r["content row"],
            "extra": {k: v[0] for k, v in f.CASES["m"][1].items()},
        }
        for tag, w in (("without", a), ("with", b)):
            row[tag] = {k: w[k] for k in ("exact", "miss <= 0.5", "least miss", "at x")}
        res.append(row)
        print(json.dumps(row), flush=True)
    with open(out, "w", encoding="utf8", newline="\n") as fo:
        json.dump(res, fo, indent=1)
        fo.write("\n")


def main(engine, thr, out):
    with open(engine, encoding="utf8") as fo:
        recs = json.load(fo)["three families"]
    with open(thr, encoding="utf8") as fo:
        th = json.load(fo)
    res = {}
    for spec, j in (("28:0:0:0", 3), ("2:0:1:0", 0), ("7:0:1:0", 1)):
        if f"content {spec}" not in th:
            continue
        t, name = th[f"content {spec}"], f"content {spec}"
        f.CASES[name] = case(recs[j])
        b = [float(x) for x in f.CASES[name][2]]
        assert np.abs(np.array(b) - t["b"][:3]).max() < 1e-6, (b, t["b"][:3])
        d = [t["Delta/k"][i] * t["level"][i] for i in range(3)]
        res[name] = {}
        for level in "ABC":
            for tag, dd in (("without", [0, 0, 0]), ("with", d)):
                w = res[name][f"{level} {tag}"] = windows(name, level, dd)
                if w["exact"]:
                    w["log10 M range at this x"] = ranges(name, level, dd, w["at x"])
                print(name, level, tag, json.dumps(w), flush=True)
    with open(out, "w", encoding="utf8", newline="\n") as fo:
        json.dump(res, fo, indent=1)
        fo.write("\n")


if __name__ == "__main__":
    if sys.argv[1] == "survey":
        survey(*sys.argv[2:])
    else:
        main(*sys.argv[1:])

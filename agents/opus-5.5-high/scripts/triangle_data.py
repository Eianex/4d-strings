# ruff: noqa: E501, N806
r"""The inequalities of triangle.py against everything already computed (task triangle, question 4).  No new point is made.

contents  the 838 stored contents: bound of the polygon against the linear programme of controlled_sets_forces.py; then: least miss when every d pair weighs at least M_d and all the other pairs are free between m_S and M_s
points    the stored points with masses: M15 (eight), M3 (class 18, draws and witnesses), T3 (GB1, GE1, GH1, GU1, GV, GW1, GX1): recorded miss against (a) the bound with all the stored masses, (b) the bound that uses only the d masses, all other pairs free
          and for M15 the exchange amplitudes against couplings and masses
tables    numbers of the report: what forces ask of the d pairs, with the proton bounds
Run: python FILE OUT.json
"""

import json
import sys
from math import exp, log
from pathlib import Path

import numpy as np
import triangle as tr

DATA = Path(__file__).resolve().parents[1] / "data"
NAMES = {"3D9BBDB6B447": "M15", "551D40AD725A": "M1", "0D0A9B9832EE": "M2", "B565D9970A05": "M3", "C14C91A0588D": "M4", "B5D572C08D8E": "M16", "A2875013B181:0:2": "M9", "C20-D627C772": "M13", "40658D881442": "M14", "E62FC0CF2572": "M5", "E16B8B00F3E2": "M6", "0EF54B38C4FD": "M7", "5FFD60EB0115": "M11", "681DC3917E31": "M12"}


def load(f):
    return json.load(open(DATA / f"{f}.json"))


def contents(out):
    cs, memo, worst = load("controlled_sets_forces")["contents"], {}, []
    grid = np.arange(1, 25.01, 1.0)
    for key, c in cs.items():
        p = {k: n for k, n in c["pairs"].items() if k in tr.STANDARD}
        if len(p) < len(c["pairs"]):
            continue                                                            # 41 contents with other kinds of pairs
        h = tuple(sorted(p.items()))
        if h not in memo:
            m = tr.least_miss(lambda b, p=p: {k: n * log(100) for k, n in p.items()}, 3e3, xs=np.arange(5.5, 25.6, 0.5))[0]
            row = {"polygon": round(m, 2)}
            for ms in (3e3, 1e5):
                for md in (1e12, 1e14, 1e15, 1e16, 1e17):
                    row[f"{ms:.0e} {md:.0e}"] = round(tr.least_miss(lambda b, p=p, md=md, ms=ms: {k: n * log(b / (md if k == "d" else ms)) for k, n in p.items()}, ms, xs=grid)[0], 2)
            memo[h] = row
        worst.append((memo[h]["polygon"] - c["miss at 3 TeV"], key))
    keep = {k: memo[tuple(sorted((a, n) for a, n in c["pairs"].items()))] for k, c in cs.items() if all(a in tr.STANDARD for a in c["pairs"])}
    kinds = {k: "with octet" if "8" in cs[k]["pairs"] else "u, no octet" if "u" in cs[k]["pairs"] else "neither u nor octet" for k in keep}
    out["contents"] = {
        "compared": len(keep), "different lists": len(memo),
        "polygon minus linear programme (3 TeV, masses above 0.01): largest, least": [round(max(worst)[0], 3), round(min(worst)[0], 3)],
        "forces within 0.5 with every d pair above M_d, all others free from m_S up: contents that can": {c: {q: f"{sum(r[q] <= 0.5 for k, r in keep.items() if kinds[k] == c)} of {sum(z == c for z in kinds.values())}" for q in next(iter(keep.values())) if q != "polygon"} for c in sorted(set(kinds.values()))},
        "named": {n: {"pairs": cs[k]["pairs"], **memo[tuple(sorted(cs[k]["pairs"].items()))]} for k, n in NAMES.items() if k in keep},
    }


HELP = "du8t"


def free(kinds, masses, ms):
    """caps(M_s): the pairs of masses at their own masses, every other pair (kinds: number) anywhere from m_S to M_s."""
    return lambda b: {**{k: n * max(0.0, log(b / ms)) for k, n in kinds.items()}, **{k: sum(max(0.0, log(b / m)) for m in v) for k, v in masses.items()}}


def m15(out):
    rows, pts = [], []
    a = load("relations3_point")[0]
    for ms, f in a["forces"].items():
        pts.append(("zero 1", float(ms), a["masses in string units, degree"], f))
    pts += [(f"moved {i + 1}", p["m_S"], p["masses"], p["forces"]) for i, p in enumerate(load("relations3_tune3d")["points"])]
    for name, ms, m, f in pts:
        x = [f[1]]
        fixed = lambda b, m=m, ms=ms: {**{k: sum(log(1 / z[0]) for z in v) for k, v in m.items()}, "Q": sum(log(1 / z[0]) for z in m.get("Q", [])) + log(b / ms)}  # noqa: B023, E731
        same = tr.least_miss(lambda b: {}, ms, xs=x, light=fixed)[0]
        loose = tr.least_miss(lambda b, m=m, ms=ms: {"d": sum(log(1 / z[0]) for z in m["d"]), **{k: n * log(b / ms) for k, n in {"L": 4, "e": 4, "W": 1}.items()}}, ms, xs=np.arange(1, 25.01, 0.05), light=lambda b, ms=ms: {"Q": log(b / ms)})
        rows.append({"point": name, "m_S": ms, "recorded miss": f[0], "from the inequalities with the same masses": round(same, 2), "bound from the d masses alone, any x": round(loose[0], 2), "holds": loose[0] <= f[0] + 0.02})
    amp = []
    for p in load("m15_physics_sixth")["points"]:
        r = [z["d of class 0: Q L and u d"] for z in p["rows"]]
        cc = [z["amplitude, GeV^-2"]["p to nu K"] * z["masses, GeV"][-1] ** 2 for z in r]
        low = [z["masses, GeV"][-1] for z in r]
        geo = [exp(np.mean(np.log(z["masses, GeV"]))) for z in r]
        amp.append({"point": p["point"], "lightest pair of class 0, GeV (median)": float(f"{np.median(low):.1e}"), "geometric mean": float(f"{np.median(geo):.1e}"), "product of couplings at the lightest pair": float(f"{np.median(cc):.1e}"), "mass that the product asks for": float(f"{tr.mass6(np.median(cc)):.1e}"), "years": p["median years"]["d of class 0: Q L and u d: p to nu K"]})
    out["M15"] = {"forces": rows, "proton": amp}


def m3(out):
    d, rows, bad = load("chosen_review_forces"), [], 0
    for name, v in d.items():
        for r in v["draws"]:
            m = {{"T": "W"}.get(k, k): [10.0**z for z in q] for k, q in r["log10 masses GeV"].items()}
            w = r["witness"]
            tests = [("as computed", m, r["miss by K"]["0"], None)]
            if w:
                n = {k: list(q) for k, q in m.items()}
                for k, old, new in w["chosen"]:
                    k = {"T": "W"}.get(k, k)
                    i = int(np.argmin([abs(np.log10(z) - old) for z in n[k]]))
                    n[k][i] = 10.0**new
                tests.append(("witness", n, w["miss"], w["m_S"]))
            for t, q, miss, ms in tests:
                b = min((tr.least_miss(free({k: len(z) for k, z in q.items() if k not in HELP}, {k: z for k, z in q.items() if k in HELP}, s), s, xs=np.arange(1, 25.01, 1.0)) for s in ([ms] if ms else np.logspace(3, 12, 10))), key=lambda z: z[0])
                ok = b[0] <= miss + 0.05
                bad += not ok
                rows.append({"set": name[-60:], "draw": r["draw"], "case": t, "recorded miss": miss, "bound from the d, u and octet masses, the rest free": round(b[0], 2), "holds": ok, "lightest d": f"{min(q['d']):.0e}", "octet": f"{q['8'][0]:.0e}"})
    pick = [r for r in rows if "preset" in r["set"] and r["case"] == "witness"]
    out["M3"] = {"tests": len(rows), "violations": bad, "largest bound": max(r["bound from the d, u and octet masses, the rest free"] for r in rows), "how many bounds are above zero": sum(r["bound from the d, u and octet masses, the rest free"] > 0 for r in rows), "triplets raised to 2e16 GeV and forces closed: draws, largest recorded miss": [len(pick), max((r["recorded miss"] for r in pick), default=None)], "example": pick[:2]}


COUNT = {"d": 9, "u": 1, "f": 24, "e": 1, "t": 8, "L": 4, "n": 16}


def t3(out):
    rows, src = [], []
    for f in ("GB1", "GE1"):
        src += [(f, r) for r in load(f"t3_screen_forces_{f}")[0]["forces"]]
    src += [(k, r) for k, v in load("t3_screen_forces_heavy").items() if isinstance(v, list) for r in v if isinstance(r, dict)]
    src += [(k, r) for k, v in load("t3_gh1_points").items() if isinstance(v, dict) for r in v.get("forces") or []]
    for name, r in src:
        if not r.get("miss") or not r.get("string scale"):
            continue
        b, ms = r["string scale"], r["partners"]
        low = {k: max(v, ms) for k, v in r["lightest"].items()}
        x = [4 * np.pi * (5.27e17 / b) ** 2]
        caps = lambda big, low=low, b=b, ms=ms: {k: n * max(0.0, log(b / (low[k] if k in HELP else ms))) for k, n in COUNT.items()}  # noqa: B023, E731
        q = tr.least_miss(caps, ms, xs=x)[0]
        rows.append((q - r["miss"], name, ms, r["log10 K mass"], r["miss"], round(q, 2)))
    out["T3"] = {"rows": len(rows), "largest excess of the bound over the recorded two-loop miss (point, m_S, log10 K mass, recorded, bound)": max(rows)[1:], "excess": round(max(rows)[0], 2)}


def tables(out):
    res, xs = {}, (4, 8, 12)
    res["what the d pairs must add up to, sum ln(M_s/m_d), when no u, octet or t pair is below M_s: no light pair; one light Q (x = 4, 8, 12)"] = {
        f"{ms:.0e}": [[round(max(tr.need(b := tr.string_mass(x), ms, {}, "k-l") / 2, tr.need(b, ms, {}, "-l"), -9), 1) for x in xs],
                      [round(max(tr.need(b := tr.string_mass(x), ms, {}, "k-l") / 2, tr.need(b, ms, {}, "-l") + log(b / ms)), 1) for x in xs]] for ms in (3e3, 1e4, 1e5, 1e6, 1e8, 1e10)}
    rows = []
    for q in (0, 1):
        for n in range(1, 10):
            for eps in (0.0, 0.5):
                row = {"light Q": q, "d pairs": n, "allowance in 1/alpha": eps}
                ok5 = {}
                for ms in np.logspace(3.5, 12, 35):
                    top = 0.0                                                   # largest geometric mean of the d masses for any coupling
                    for x in np.arange(1, 25, 0.5):
                        b = tr.string_mass(x)
                        s = max(tr.need(b, ms, {}, "k-l", eps) / 2, tr.need(b, ms, {}, "-l", eps) + q * log(b / ms), 0)
                        if s <= n * log(b / ms):
                            top = max(top, b * exp(-s / n))
                    ok5[ms] = top
                    if abs(np.log10(ms) - 3.5) < 1e-9:
                        row["largest mean mass at 3 TeV"] = float(f"{top:.1e}")
                for tanb in (2, 10):
                    row[f"least m_S for dimension five, tan beta {tanb}"] = next((float(f"{ms:.0e}") for ms, t in ok5.items() if t >= tr.mass5(ms, tanb)), None)
                rows.append(row)
    res["largest geometric mean of n d masses that the forces allow"] = rows
    res["least mass of a d pair, GeV"] = {"dimension six, couplings f_s f_d of the quarks": {t: float(f"{tr.mass6(tr.yukawa2(t)):.1e}") for t in (2, 10, 50)}, "dimension six, product of couplings 1e-2": float(f"{tr.mass6(1e-2):.1e}"), "dimension five, tan beta 2 and 10": {f"{ms:.0e}": [float(f"{tr.mass5(ms, t):.1e}") for t in (2, 10)] for ms in (3e3, 1e5, 1e7, 1e9)}}
    # pairs that close the forces alone, all d at M_s: total logarithms solving the two equations exactly (x = 8)
    pairs = {}
    for ms in (3e3, 1e5):
        T = tr.target(tr.string_mass(8), ms)
        for a, b in (("8", "W"), ("Q", "u"), ("Q", "8"), ("8", "L"), ("Q", "t"), ("d", "Q"), ("d", "W"), ("t", "W"), ("t", "n"), ("u", "8")):
            s = np.linalg.solve(np.array([[float(z) for z in tr.KL[a]], [float(z) for z in tr.KL[b]]]).T, T)
            pairs[f"{a} and {b}, {ms:.0e}"] = [round(float(z), 1) for z in s]
    res["total logarithms of two kinds that close the forces with nothing else (M_s = 6.6e17; ln(M_s/m_S) = 33.0 and 29.5)"] = pairs
    res["facets"] = {n: {**{p: str(tr.dot(v, p)) for p in tr.B}, "error weight": round(float(tr.weight(v)), 1), "v.T at 3 TeV, x = 8": round(float(np.dot(v, tr.target(tr.string_mass(8), 3e3))), 1)} for n, v in tr.FACETS.items()}
    v = tr.FACETS["k-l"]
    res["change of the first facet per e-fold of a superpartner mass"] = {p: str(Fr_(v, b)) for p, b in tr.PARTNERS.items()}
    # levels: ratio k_Y / k_2 for which the light spectrum needs no extra pair; thresholds needed
    ks = {}
    for ms in (3e3, 1e5):
        r = tr.INV - tr.SM * log(tr.string_mass(8) / tr.MZ) / 2 / np.pi - tr.SUSY * log(tr.string_mass(8) / ms) / 2 / np.pi
        ks[f"{ms:.0e}"] = {"1/alpha (3, 2, Y)": [round(float(z), 2) for z in r], "k_Y/k_2 from weak and hypercharge": round(float(r[2] / r[1]), 3), "k_3/k_2": round(float(r[0] / r[1]), 3), "error in each 1/alpha that removes every inequality": round(max(float(np.dot(v, tr.target(tr.string_mass(8), ms)) / float(tr.weight(v))) for v in tr.FACETS.values()), 2)}
    res["levels and thresholds"] = ks
    # prices: no superpartners at all (pairs: Dirac fermions, two thirds of the slope); light sets that a symmetry asks for
    b = tr.string_mass(8)
    none = dict.fromkeys(tr.PARTNERS)
    res["no superpartners, pairs without scalars, x = 8: what the d pairs must add up to"] = round(1.5 * max(float(np.dot((1, -1), tr.target(b, 3e3, partners=none))) / 2, float(-tr.target(b, 3e3, partners=none)[1])), 1)
    sets = {}
    for light in ("", "Q", "Le", "ud", "WW", "d", "Qu", "8", "QQ"):
        L, T = log(b / 3e3), tr.target(b, 3e3)
        T = T - L * sum((np.array([float(z) for z in tr.KL[p]]) for p in light), np.zeros(2))
        sets[light or "none"] = {"k, l": [str(sum(tr.KL[p][i] for p in light)) for i in (0, 1)], "sum over the heavy d pairs at least (no u, octet or t pair below M_s)": round(float(max(np.dot((1, -1), T) / 2, -T[1], 0)), 1)}
    res["light pairs at 3 TeV, x = 8"] = sets
    # largest lifetime for n pairs coupled like the triplet of SU(5)
    hk = {}
    for n in (3, 4, 6, 8):
        for ms in (3e4, 1e5, 1e6):
            top = max(tr.string_mass(x) * exp(-max(tr.need(tr.string_mass(x), ms, {}, "k-l") / 2, tr.need(tr.string_mass(x), ms, {}, "-l")) / n) for x in np.arange(1, 25, 0.5))
            hk[f"{n} pairs, m_S = {ms:.0e}"] = [float(f"{5.9e33 * (top / tr.mass5(ms, t)) ** 2:.1e}") for t in (2, 10)]
    res["largest lifetime of p to nu K, years, tan beta 2 and 10, couplings equal to those of the Higgs"] = hk
    out["tables"] = res


def Fr_(v, b):
    from fractions import Fraction as Fr

    b = [Fr(z).limit_denominator(12) for z in b]
    return v[0] * (Fr(8, 3) * b[0] - b[1] - b[2]) / 2 + v[1] * (b[1] - b[0])


def main(path):
    out = {"note": __doc__}
    for f in (tables, m15, m3, t3, contents):
        f(out)
        print(f.__name__, json.dumps(out[list(out)[-1]], indent=1)[:9000], flush=True)
        json.dump(out, open(path, "w"), indent=0)


if __name__ == "__main__":
    main(sys.argv[1])

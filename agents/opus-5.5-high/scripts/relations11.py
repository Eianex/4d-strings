# ruff: noqa: E501, E741, N806
r"""Relations between forces, masses and proton that do not contain the heavy masses, hence not J (task relations-11).

A pair of kind p with ln(M_s/m_p) = L_p moves the two combinations of forces that do not see the axion by (k_p, l_p) L_p (integers of R8446, triangle.KL).  A combination v = (v1, v2) of the two is free of the heavy masses iff v.(k_p, l_p) = 0 for
every kind p of heavy pair: the vectors of the heavy kinds must lie on one line.
lines     that test in the 205 stored contents, for no light pair and for each pattern of light pairs with neutral mu (relations3_table: patterns; k = 1 mod 3)
scale     when they do lie on one line, the relation left is v.T(m_S) = ln(M_s/m_S) v.(k, l)(light): it fixes m_S; also the ends that every other v gives
still     M15, zeros of one and the same W at different places of its flat directions (relations4_full): is any v constant?  The two differences of (sum k L, sum l L) must be parallel
intervals linear programmes (one loop, triangle.target): with every heavy mass between m_S and M_s and the dangerous d pairs above M_p, the least sum of the d pairs with m_S and 1/alpha free, the largest m_S, and the interval of alpha_3 and ln J
axion     E - (1 + kappa) N of the phases: random charges, no supersymmetry and with it: equals the winding of J
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE CACHE.jsonl   (CACHE: output of relations3_order9.py, the 205 contents; data/relations11.json)
"""

import itertools
import json
import sys
from collections import Counter
from fractions import Fraction as Fr
from math import exp, log, pi
from pathlib import Path

import numpy as np
from relations3_forces import INV
from relations4_forces import pairs
from scipy.optimize import brentq, linprog
from triangle import FACETS, KL, string_mass, target

DATA = Path(__file__).resolve().parents[1] / "data"
KLF = {p: (float(a), float(b)) for p, (a, b) in KL.items()}
W = {p: -KL[p][0] for p in "QudLe8W"}                                        # exponent of the pair in J (kappa = 5/3)


def line(kinds):
    """The v (primitive integers) that kills every kind, None if there is none, 'any' if there is no heavy pair."""
    vs = [KL[p] for p in kinds]
    if not vs:
        return "any"
    a, b = vs[0]
    v = (b, -a)
    if any(v[0] * x + v[1] * y for x, y in vs):
        return None
    d = np.lcm(Fr(v[0]).denominator, Fr(v[1]).denominator)
    p, q = int(v[0] * d), int(v[1] * d)
    g = int(np.gcd(p, q))
    return (p // g, q // g) if (p, q) > (0, 0) else (-p // g, -q // g)


def lines(cache):
    tab = {r["key"]: r for r in json.loads((DATA / "relations3_table.json").read_text())["rows"]}
    rows, free = [], []
    for r in map(json.loads, open(cache)):
        ex = pairs(r)
        pats = [{}] + [json.loads(p.replace('"(0, 0, 2, 0)"', '"W"')) for p in tab[r["key"]].get("patterns", {})]
        for lt in pats:
            heavy = {k: n - lt.get(k, 0) for k, n in ex.items() if n > lt.get(k, 0)}
            v = line(sorted(heavy))
            rows.append((r["key"], lt, heavy, v))
            if v:
                free.append({"key": r["key"], "light": lt, "heavy": heavy, "v": v})
    kinds = Counter("".join(sorted(h)) for _, lt, h, _ in rows if not lt)
    return rows, {"contents": len({r[0] for r in rows}), "cases with light pattern": sum(bool(r[1]) for r in rows), "kinds of heavy pair, no light pair": dict(kinds.most_common()), "relation without heavy masses": free}


def scale(v, light, x):
    """m_S that the relation v fixes when no heavy pair enters it; None if none between 1 TeV and 1e16 GeV."""
    big = string_mass(x)
    c = sum(n * (v[0] * KLF[p][0] + v[1] * KLF[p][1]) for p, n in light.items())
    f = lambda s: float(np.dot(v, target(big, exp(s)))) - c * log(big / exp(s))  # noqa: E731
    a, b = log(1e3), log(min(1e16, big))
    return float(f"{exp(brentq(f, a, b)):.2g}") if f(a) * f(b) < 0 else None


def still():
    """Per draw of W of M15: (k-sum, l-sum) of the heavy pairs at each stored place and the sine of the angle between the two differences."""
    out, by = [], {}
    for r in json.loads((DATA / "relations4_full.json").read_text()):
        for s in ("found", "relaxed", "tuned"):
            if isinstance(r.get(s), dict):
                m = r[s]["-log masses"]
                z = np.array([sum(sum(q) * KLF[p][i] for p, q in m.items() if p in KLF) for i in (0, 1)])
                by.setdefault((r["key"], r["seed"], r["coefficients"]), []).append((s, z, {p: sum(q) for p, q in m.items()}, r[s]["forces"]))
    for k, v in by.items():
        if len(v) == 3:
            a, b = v[1][1] - v[0][1], v[2][1] - v[0][1]
            out.append({"content, draw": f"{k[0]} {k[1]} {k[2]}", "(k, l) sums": [np.round(z[1], 1).tolist() for z in v], "sine of the angle between the differences": round(float((a[0] * b[1] - a[1] * b[0]) / np.linalg.norm(a) / np.linalg.norm(b)), 3)})
    return out


# ---------------------------------------------------------------- intervals
def programme(heavy, light, x, ms, goal, a3=None, eps=0.0, safe=0, mp=None, w_inside=True):
    """Extreme of goal (dict kind -> weight of its sum of logarithms) at given x, m_S; d pairs: safe ones down to m_S, the others above MP."""
    big = string_mass(x)
    if ms > big:
        return None
    inv = INV if a3 is None else np.array([1 / a3, INV[1], INV[2]])
    top = log(big / ms)
    from relations3_forces import MZ, SM, SUSY
    from triangle import B
    r = inv - SM * log(big / MZ) / 2 / pi - SUSY * top / 2 / pi - x * np.array([1, 1, 5 / 3])
    r = r - sum((n * top * np.array([float(z) for z in B[p]]) / 2 / pi for p, n in light.items()), np.zeros(3))
    ks = [k for k in heavy if k != "d"] + (["d", "s"] if "d" in heavy else [])
    A = np.array([[float(z) / 2 / pi for z in B["d" if k == "s" else k]] for k in ks]).reshape(-1, 3).T
    cap = [heavy[k] * top if k not in "ds" else (heavy["d"] - safe) * max(0.0, log(big / max(mp or ms, ms))) if k == "d" else safe * top for k in ks]
    c = [goal.get("d" if k == "s" else k, 0.0) for k in ks]
    s = linprog(c, A_ub=np.r_[A, -A], b_ub=np.r_[r + eps, -r + eps], bounds=[(0, q) for q in cap], method="highs")
    return None if s.status else (float(s.fun), dict(zip(ks, np.round(s.x, 1).tolist(), strict=True)))


XS, MS = np.arange(1, 45.01, 2.0), np.logspace(3, 13, 41)


def floor(heavy, light, eps, xs=XS, **k):
    """Least sum of ln(M_s/m) of the d pairs and largest m_S, over x and m_S."""
    best, hi = None, None
    for x, m in itertools.product(xs, MS):
        z = programme(heavy, light, x, m, {"d": 1.0}, eps=eps, **k)
        if z:
            hi = max(hi or 0, m)
            if best is None or z[0] < best[0]:
                best = z[0], x, float(f"{m:.1e}"), float(f"{string_mass(x):.2e}"), z[1]
    return {"least sum of the d": [round(best[0], 1), *best[1:]] if best else None, "largest m_S": float(f"{hi:.1e}") if hi else None}


def alpha_interval(heavy, light, ms, eps, xs, **k):
    """alpha_3(M_Z) for which some masses close the three forces (grid of 1/alpha_3 in steps of 0.25) and the interval of ln J without the Yukawas."""
    ok, js = [], []
    j = {p: -KLF[p][0] for p in heavy}                                          # - sum k L = heavy part of -ln J
    for inv in np.arange(2.0, 40.01, 0.25):
        good = [q for x in xs for q in [programme(heavy, light, x, ms, {}, a3=1 / inv, eps=eps, **k)] if q]
        if good:
            ok.append(inv)
    for x in xs:
        for s in (1, -1):
            z = programme(heavy, light, x, ms, {p: s * q for p, q in j.items()}, eps=eps, **k)
            if z:
                js.append(-s * z[0])
    return {"alpha_3 from, to": [round(1 / max(ok), 4), round(1 / min(ok), 4)] if ok else None, "heavy part of ln J from, to (measured alpha_3)": [round(min(js), 1), round(max(js), 1)] if js else None}


def contents(rows, eps=0.4):
    """Contents with one light Q pair and neutral mu: floor of the d pairs and ceiling of m_S when no u nor octet pair is heavy; geometric mean of the d pairs."""
    memo, out = {}, []
    for key, lt, h, _ in rows:
        if lt != {"Q": 1}:
            continue
        t = tuple(sorted(h.items()))
        if t not in memo:
            memo[t] = floor(h, lt, eps) if not set(h) & {"u", "8"} else None
        z, n = memo[t], h.get("d", 0)
        s = z and z["least sum of the d"]
        out.append({"key": key, "heavy": h, **(z or {"u or octet present": True}), "largest geometric mean of the d, GeV": float(f"{s[3] * exp(-s[0] / n):.1e}") if s and n else None})
    return out


def window():
    """Stored points of M15 with the forces nearly closed: sum over the d pairs against the floor."""
    out = []
    for p in json.loads((DATA / "m15_window_points.json").read_text())["points"]:
        out.append({"point": p["letter"], "miss": p["forces: miss, x, m_S"][0], "m_S": p["forces: miss, x, m_S"][2], "sum of the d": round(sum(sum(p["logs"][k]) for k in ("T", "Tb", "d71")), 1), "sum of e minus W": round(sum(sum(p["logs"][k]) for k in ("e", "e75")) - sum(p["logs"]["W"]), 1)})
    return out


def miss(kinds="dL"):
    """Least miss of the three 1/alpha over x and m_S (1 TeV up) when only pairs of these kinds exist, any number and mass."""
    from triangle import least_miss
    z = min((least_miss(lambda b, ms=ms: {k: 60 * log(b / ms) for k in kinds}, ms, xs=np.arange(1, 45.01, 1.0)), float(ms)) for ms in np.logspace(3, 13, 21))
    return {"kinds": kinds, "least miss, x": [round(z[0][0], 2), z[0][1]], "m_S": float(f"{z[1]:.1e}")}


def bare(x=16):
    """The same targets without superpartners: (T1, T2) and v.T for each v that kills one kind."""
    t = target(string_mass(x), None, partners=dict.fromkeys(("gluino", "wino", "higgsino", "second Higgs", "sfermions")))
    return {"T1, T2": np.round(t, 1).tolist(), **{f"v.T that kills {p}": [line(p), round(float(np.dot(line(p), t)), 1)] for p in "QudLe8W"}}


# ---------------------------------------------------------------- axion
Y6 = {"Q": (3, 2, 1), "u": (3, 1, -4), "d": (3, 1, 2), "L": (1, 2, -3), "e": (1, 1, 6)}


def anomaly(c, w, y6, q):
    """(N, E) of a left-handed fermion with integer charge q: N = sum q 2 T(colour), E = sum q 2 Q_em^2."""
    em = [Fr(y6, 6) + s for s in ((Fr(1, 2), Fr(-1, 2)) if w == 2 else (1, 0, -1) if w == 3 else (0,))]
    return q * w * {1: 0, 3: 1, 8: 6}[c], 2 * q * c * sum(z * z for z in em)


def axion(draws=300, seed=3):
    """Phase rotations with charges of the fermions: E - (8/3) N against the winding of J, field by field; Higgs charges without a fermion (no supersymmetry) or with higgsinos, gauginos neutral."""
    rng = np.random.default_rng(seed)
    f = lambda: int(rng.integers(-9, 10))  # noqa: E731
    sizes = Counter()
    for i in range(draws):
        susy = i % 2 == 0
        n = int(rng.integers(1, 5))
        q = {k: [f() for _ in range(n)] for k in Y6}
        hu, hd = f(), f()
        N = E = Fr(0)
        add = [(Y6[k], z) for k, v in q.items() for z in v] + ([((1, 2, 3), hu), ((1, 2, -3), hd)] if susy else [])
        prs = [(str(rng.choice(list("QudLe8W"))), f()) for _ in range(5)]
        for (c, w, y), z in add:
            a = anomaly(c, w, y, z)
            N, E = N + a[0], E + a[1]
        for p, z in prs:                                                        # z: winding of the mass of the pair
            a = anomaly(*(Y6[p] if p in Y6 else (8, 1, 0) if p == "8" else (1, 3, 0)), Fr(z) if p in Y6 else Fr(z, 2))
            N, E = N + a[0], E + a[1]
        # J = det Ye / det Yd (times mu) prod m^W: windings of the mass matrices themselves
        down, lepton = sum(q["Q"]) + sum(q["d"]), sum(q["L"]) + sum(q["e"])
        wind = lepton - down + (hu + hd if susy else 0) + sum(W[p] * z for p, z in prs)
        assert E - Fr(8, 3) * N == 2 * wind, (E, N, wind)
        sizes["0" if wind == 0 else "not 0"] += 1
    return {"draws": draws, "E - 8/3 N = 2 winding of J": True, "winding": dict(sizes)}


def main(cache):
    out = {"note": __doc__, "axion": axion()}
    print(out["axion"])
    rows, out["lines"] = lines(cache)
    print({k: v for k, v in out["lines"].items()})
    for r in out["lines"]["relation without heavy masses"]:
        if r["v"] != "any":
            r["m_S fixed, x = 4, 8, 16, 24"] = [scale(r["v"], r["light"], x) for x in (4, 8, 16, 24)]
            r["v.T at 3 TeV, x = 8, against the light pairs"] = [round(float(np.dot(r["v"], target(string_mass(8), 3e3))), 1), round(sum(n * float(np.dot(r["v"], KLF[p])) for p, n in r["light"].items()) * log(string_mass(8) / 3e3), 1)]
            print(r)
    out["light Q, heavy pairs only d and L: m_S for x = 4, 8, 16, 24"] = [scale((1, 1), {"Q": 1}, x) for x in (4, 8, 16, 24)]
    print("scale {Q}", out["light Q, heavy pairs only d and L: m_S for x = 4, 8, 16, 24"])
    out["M15, same W"] = still()
    for r in out["M15, same W"]:
        print(r)
    m15 = {"d": 6, "L": 4, "e": 4, "W": 1}
    out["only d and L (u, e)"] = [miss("dL"), miss("dLue")]
    out["without superpartners, x = 16"] = bare()
    out["M15 window points"] = window()
    out["floor"] = {}
    for name, h, lt in (("M15", m15, {"Q": 1}), ("light Q, d, L and e, any number", {"d": 60, "L": 60, "e": 60}, {"Q": 1}), ("light Q, d, L, e, W, Q, any number", {k: 60 for k in "dLeWQ"}, {"Q": 1})):
        for eps in (0.0, 0.4):
            out["floor"][f"{name}, error {eps}"] = floor(h, lt, eps)
    for k in ("only d and L (u, e)", "without superpartners, x = 16", "M15 window points", "floor"):
        print(k, json.dumps(out[k], default=float))
    out["contents with a light Q"] = contents(rows)
    for r in out["contents with a light Q"]:
        print(json.dumps(r, default=float))
    out["alpha_3"] = {}
    for name, h, lt in (("M15", m15, {"Q": 1}), ("three of each, light Q", {k: 3 for k in "QudLe8W"}, {"Q": 1})):
        for ms, mp in itertools.product((3e3, 1e8), (None, 1e13, 1e15)):
            z = alpha_interval(h, lt, ms, 0.4, np.arange(4, 25.01, 1.0), mp=mp, safe=1)
            out["alpha_3"][f"{name}, m_S {ms:.0e}, dangerous d above {mp or ms:.0e}"] = z
            print(name, ms, mp, z)
    (DATA / "relations11.json").write_text(json.dumps(out, indent=0, default=float))


if __name__ == "__main__":
    assert FACETS["k+l"] == (1, 1)
    main(*sys.argv[1:])

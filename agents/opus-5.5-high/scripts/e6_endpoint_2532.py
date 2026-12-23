"""Model 2532 when the neutral scalars A (theta^-1, B-L = -1) and B (theta^3 h) switch on.

Data: lambda of g^2 |A|^2 |B|^2 for the 3 x 16 neutral pairs at six points of the tachyon-free
region (e6_mixed_quartic.py, checked by e6_endpoint_check.py).

`flat`       The B can be on along D-flat directions, where their own quartic potential vanishes.
             There m_A^2 = g^2 sum_B lambda_AB |B|^2, so the origin is stable at quartic order only
             if this is >= 0 for every D-flat choice: a linear program. lambda > -1 for each pair is
             not enough.
`truncated`  Potential of A, a D-flat pair B, B' (charges q, -q) and the two light scalars chi of
             theta^2 h with charges q_A -+ q, kept as fields: masses, cubics, D-terms and the
             known contact |A|^2 |B|^2 (lambda plus the exchanges). NOT known: the contacts of chi;
             kappa puts g^2 kappa |chi|^2 (|A|^2 + |B|^2 + |B'|^2). Units: g phi sqrt(alpha') and
             V alpha'^2 g^2.
`physics`    Selection rules at the point with 226 fermions with A on: unbroken U(1)s, masses of the
             extra pairs, Yukawas, neutrinos, proton. X = B-L + W and T + 6 W are blind to A.

`charged`    One weight of each Standard Model multiplet of A against the same neutral B.

Run (2 min): PYTHONPATH=src:agents/opus-5.5-high/scripts python .../e6_endpoint_2532.py
Rebuild the tables (half an hour, one process): --table CACHE, --charged CACHE,
with the cache of e6_cubics_2532.py.
"""

import argparse
import json
from collections import Counter
from pathlib import Path

import e6_fi_2532 as fi
import e6_region_masses as em
import numpy as np
from scipy.optimize import linprog, minimize

DATA = Path(__file__).resolve().parents[1] / "data" / "e6_endpoint_2532.json"
X = fi.U1["B-L"] + fi.U1["W"]


def table(cache, extra=()):
    """{point: [[i, j, q_A.q_B, lambda, poles of the two channels]]} and the charges."""
    import e6_cubics_2532 as c
    import e6_vacuum_moduli as vm
    q, x = c.Quartic(cache), c.vc.model()
    move = json.loads(em.OUT.read_text())["states"]["2532"]["move"]
    pot, s = c.vc.energy(cache), q.states.S
    pts = {"inner": {"moves": [x["inner_eps"]]}, "generic": {"moves": [x["inner_eps"], move]}}
    pts |= {p["name"]: {"frames": vm.point_from(pot.mod, p["y"])} for p in c.vc.load()["points"]
            if p["name"] in ("plane", "saddle")}
    pts |= {k: {"frames": tuple(map(np.array, z))} for k, z in json.loads(
        c.OUT.read_text())["frames"].items()}
    pts |= {k: {"frames": z} for k, z in extra}
    a = [i for i in sorted(q.states.neutral) if s[i]["k"] == (5, 0)]
    b = [i for i in sorted(q.states.neutral) if s[i]["k"] == (3, 1) and s[i]["L"][20] > 0]
    out = {"6 q": {i: np.round(6 * s[i]["q"]).astype(int).tolist() for i in a + b},
           "ginv": q.states.gi.tolist(), "A": a, "B": b, "points": {}}
    for name, p in pts.items():
        q.at(*p.get("moves", ()), frames=p.get("frames"))
        rows = out["points"][name] = []
        for i in a:
            for j in b:
                dot, poles, lam = q.pair(i, j)
                rows.append([i, j, round(dot, 4), round(lam, 3),
                             [[[round(t, 5) for t in e] for e in z] for z in poles]])
                print(name, rows[-1], flush=True)
    return out


def charged(cache):
    """Same rows with one weight of each Standard Model multiplet: A charged and B neutral, then
    A neutral and B charged. Points "inner" and "generic"."""
    import e6_cubics_2532 as c
    q, x = c.Quartic(cache), c.vc.model()
    move = json.loads(em.OUT.read_text())["states"]["2532"]["move"]
    s, neutral = q.states.S, q.states.neutral
    a, b = ([i for i, z in enumerate(s) if z["k"] == k and (k == (5, 0) or z["L"][20] > 0)
             and z["col"] in ((0, 0), (0, -1), (0, 1)) and z["t3"] >= 0] for k in ((5, 0), (3, 1)))
    pairs = [(i, j) for i in a for j in b if (i in neutral) != (j in neutral)]
    out = {"fields": {i: [*s[i]["col"], s[i]["t3"], s[i]["Y"]] for i in a + b if i not in neutral},
           "points": {}}
    for name, moves in (("inner", [x["inner_eps"]]), ("generic", [x["inner_eps"], move])):
        q.at(*moves)
        rows = out["points"][name] = []
        for i, j in pairs:
            dot, _, lam = q.pair(i, j)
            rows.append([i, j, round(dot, 4), round(lam, 3)])
            print(name, rows[-1], flush=True)
    return out


def flat(raw, name, rows=None):
    """{A: (smallest sum_B lambda |B|^2 over D-flat |B|^2 with sum 1, the B that are on)}."""
    q = np.array([raw["6 q"][str(j)] for j in raw["B"]]) / 6
    out, rows = {}, rows or raw["points"][name]
    for i in sorted({r[0] for r in rows if r[1] in raw["B"]}):
        lam = {r[1]: r[3] for r in rows if r[0] == i}
        r = linprog([lam[j] for j in raw["B"]], A_eq=np.vstack([q.T, np.ones(len(q))]),
                    b_eq=[0] * 14 + [1], bounds=(0, None), method="highs")
        out[i] = float(r.fun), [j for j, w in zip(raw["B"], r.x, strict=True) if w > 1e-6]
    return out


def truncated(raw, name, i, j, k, kappa, sign=1, single=False):
    """Lowest value found of the truncated potential: (V, fields |A|, |B|, |B'|,
    |chi|, |chi'|, alpha' m^2 of the five moduli of the fields).
    sign: relative sign of the four cubics (not known); single: B' = 0."""
    rows = {(r[0], r[1]): r for r in raw["points"][name]}
    r, t, gi = rows[i, j], rows[i, k], np.array(raw["ginv"])
    qa, qb = (np.array(raw["6 q"][str(n)]) / 6 for n in (i, j))
    assert np.abs(qb + np.array(raw["6 q"][str(k)]) / 6).max() < 1e-9
    low = [[z[0] for z in u[4]] for u in (r, t)]                  # lightest of each channel
    m2 = [2 * z[0] for z in low[0]]                               # charges q_A - q_B, q_A + q_B
    y = [[(8 * z[1])**.5 for z in u] for u in low]
    con = [x[3] + sum(4 * z[1] / z[0] for z in u) for x, u in zip((r, t), low, strict=True)]
    c1, c2 = qa - qb, qa + qb

    def v(f):
        a, b, d, x, z = f if not single else (f[0], f[1], 0, f[3], f[4])
        own = qb * (b * b - d * d) + 0 * qa
        chi = c1 * x * x + c2 * z * z
        out = m2[0] * x * x + m2[1] * z * z + con[0] * (a * b)**2 + con[1] * (a * d)**2
        out -= 2 * a * (x * (y[0][0] * b + y[1][1] * d) + z * (y[0][1] * b + sign * y[1][0] * d))
        out += (own @ gi @ own + a**4 * (qa @ gi @ qa) + chi @ gi @ chi) / 2
        out += a * a * (qa @ gi @ chi) + own @ gi @ chi
        return out + kappa * (x * x + z * z) * (a * a + b * b + d * d)
    rng, best = np.random.default_rng(0), None
    for _ in range(30):
        s = minimize(v, rng.normal(size=5), method="BFGS")
        if best is None or s.fun < best.fun - 1e-12:
            best = s
    f, h, e = np.abs(best.x) * ([1, 1, 0, 1, 1] if single else 1), 1e-3, np.eye(5)
    z = best.x
    hess = [[(v(z + h * (p + r)) - v(z + h * (p - r)) - v(z - h * (p - r)) + v(z - h * (p + r)))
             / (4 * h * h) for r in e] for p in e]
    return float(best.fun), f.round(3).tolist(), (np.linalg.eigvalsh(hess) / 2).round(3).tolist()


def physics():
    m = fi.model()
    s, t, S = fi.fields(m), m.gi @ m.trace, m.S
    a = [i for i in sorted(m.neutral) if S[i]["k"] == (5, 0)]
    nu = [i for i, f in enumerate(m.F) if (f["col"], f["t3"], f["Y"], f["k"]) == (
        (0, 0), 0, 0, (1, 1)) and round(float(f["q"] @ fi.U1["B-L"])) == 1]
    lep = [i for i in m.f["L"] if m.F[i]["k"] == fi.FAMILY["L"]]
    hu = [i for i, f in enumerate(S) if (f["col"], f["t3"], f["Y"]) == ((0, 0), 1, 3)]
    u1 = {"6Y": fi.U1["6Y"], "B-L": fi.U1["B-L"], "W": fi.U1["W"], "T": t, "X": X,
          "T+6W": t + 6 * fi.U1["W"]}
    sets = {"15 of theta^3 h (R6079)": s["A"], "40 (R6079)": s["B"], "A + 12": a + s["twelve"],
            "A + 15": a + s["A"], "A + 15 + W=6": a + s["A"] + s["odd"], "A + 40": a + s["B"]}
    out = {"A": {k: sorted({round(float(S[i]["q"] @ x), 3) + 0. for i in a})
                 for k, x in u1.items()},
           "X": {k: round(float(m.F[next(i for i in (nu if k == "nu" else m.f[k])
                                         if m.F[i]["k"] == fi.FAMILY.get(k, (1, 1)))]["q"] @ X), 3)
                 + 0. for k in ("Q", "u", "d", "L", "e", "nu")},
           "X of the doublets H_u": sorted(Counter(
               round(float(S[i]["q"] @ X)) for i in m.hu).items()), "sets": {}}
    for k, sel in sets.items():
        on, q = fi.closed(m, sel), np.array([S[i]["q"] for i in sel])
        st = fi.study(m, sel, True)
        out["sets"][k] = {
            "rank": int(np.linalg.matrix_rank(q, 1e-6)),
            "unbroken": [n for n, x in u1.items() if np.abs(q @ x).max() < 1e-6],
            "roots of SU(3) x SU(2) and hidden left": [sum(
                bool(np.abs(q @ m.gi @ np.array(r)).max() < 1e-6) for r in m.roots),
                len(m.roots)],
            "masses": {n: st[n] for n in "QudLe"},
            "yukawas": {n: st[n] for n in ("up", "down", "lepton")},
            "Majorana": em.rank(m.some_order(nu, nu, on), nu, nu),
            "Dirac": em.rank(m.some_order(lep, nu, on, hu), lep, nu),
            "proton": fi.proton(m, sel)}
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--table", metavar="CACHE")
    ap.add_argument("--charged", metavar="CACHE")
    args = ap.parse_args()
    if args.table:
        raw = json.loads(json.dumps(table(args.table)))
    else:
        raw = json.loads(DATA.read_text())
    if args.charged:
        raw["charged"] = json.loads(json.dumps(charged(args.charged)))
    raw["flat"], raw["truncated"] = {}, {}
    if "charged" in raw:
        raw["charged flat"] = {k: flat(raw, k, v) for k, v in raw["charged"]["points"].items()}
        print(raw["charged flat"], flush=True)
    for name in raw["points"]:
        z = raw["flat"][name] = flat(raw, name)
        print(name, z, flush=True)
    for name in ("inner", "generic", "plane"):
        for i, j, k in ((23, 227, 248), (27, 228, 239)):
            for kw in ({"kappa": 0.}, {"kappa": 1.}, {"kappa": 3.}, {"kappa": 1., "sign": -1},
                       {"kappa": 1., "single": True}):
                key = f"{name} {i} {j} {k} {json.dumps(kw)}"
                raw["truncated"][key] = truncated(raw, name, i, j, k, **kw)
                print(key, raw["truncated"][key], flush=True)
    raw["physics"] = physics()
    print(json.dumps(raw["physics"], indent=1))
    DATA.write_text(json.dumps(raw) + "\n")


if __name__ == "__main__":
    main()

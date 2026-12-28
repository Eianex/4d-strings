# ruff: noqa: E501, N806
r"""ln J at stored zeros, against the value that the measured forces ask for with the Yukawas of the same zero; no point is moved (task relations-6).

J = det Ye / det Yd  prod m^(w)  over the pairs with mass from W, w = -1 for d and Q, -4 octet, +1 for L, e and weak triplet (times mu if mu comes from W); a pair from K at m_S counts apart (relations6.index).
FITTED says whether the forces were a condition when the point was chosen: such points are no test.
Points: relations4_full.json (found: first zero, relaxed / tuned: same coefficients, other place of the same flat directions), m16_points.json, m15_window_points.json, relations_vacua.json (M1, 30 draws; median).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE   (data/relations6_vacua.json)
"""

import json
from math import log

import numpy as np
import relations6 as r6
from triangle import string_mass

read = lambda f: json.loads((r6.DATA / f).read_text())  # noqa: E731
G = np.sqrt(4 * np.pi / 5.0)


def asked(ye_yd, ms, x):
    """ye_yd: ln(det Ye/det Yd) of the model at M_s; it is run to m_S with the gauge terms (1/alpha taken linear in the logarithm between its value at m_S and x).
    One light Q or d pair and mu from K, or mu from W and no light pair: the same 9 powers of M_s."""
    big = string_mass(x)
    a, det = r6.low(ms)
    end = (x, x)
    mean = [log(p / q) / (p - q) if abs(p - q) > 1e-9 else 1 / p for p, q in ((a[0], end[0]), (a[2], end[1]))]
    run = -3 * (16 / 3 * mean[1] - 4 / 3 * mean[0]) * log(big / ms) / 4 / np.pi
    return r6.need(ms, big, kahler=True) - log(big / ms) - (det[2] - det[1]) + ye_yd + run


def points():
    out = []
    for r in read("relations4_full.json"):
        for s in ("found", "relaxed", "tuned"):
            if isinstance(r.get(s), dict):
                z, m, y = r[s], r[s]["-log masses"], r[s]["-log Yukawas"]
                out.append((f"{r['key'][:4]} draw {r['seed']} {'exact 6' if '6' in r['coefficients'] else 'cubics'} {s}", s != "found", {k: sum(v) for k, v in m.items()}, sum(y["lepton"]) - sum(y["down"]), z["forces"]))
    for i, r in enumerate(read("m16_points.json")):
        m, y = r["report"]["masses"], r["report"]["yukawas"]
        out.append((f"{r['key'][:4]} zero {i}", True, {k: float(-np.log(G * np.array(v)).sum()) if v else 0.0 for k, v in m.items()}, float(-np.log(y["lepton"]).sum() + np.log(y["down"]).sum()), [r["report"]["forces, m_S: miss, x"]["3e+03"][0], r["report"]["forces, m_S: miss, x"]["3e+03"][1], 3e3]))
    kind = {"T": "d", "Tb": "d", "d71": "d", "e": "e", "e75": "e", "Hu": "L", "Hd": "L", "L46": "L", "W": "W"}
    for r in read("m15_window_points.json")["points"]:
        s = {}
        for b, v in r["logs"].items():
            s[kind[b]] = s.get(kind[b], 0) + sum(v)
        out.append((f"3D9B window {r.get('letter', r['point'])}", True, s, float(-np.log(r["lepton"]).sum() + np.log(r["down"]).sum()), r["forces: miss, x, m_S"]))
    return out


def main():
    rows = []
    for name, fitted, s, y, f in points():
        logs = {k: round(float(v), 1) for k, v in s.items()}
        lnj = s.get("d", 0) + s.get("Q", 0) + 4 * s.get("8", 0) - s.get("L", 0) - s.get("e", 0) - s.get("W", 0) - y
        a = {f"{ms:.0e}": round(float(asked(-y, ms, f[1])), 1) for ms in (3e3, 1e4, 1e6, 1e8)}
        rows.append({"point": name, "forces used to choose it": fitted, "sums of ln(M_s/m)": logs, "ln det Ye/det Yd": round(-y, 1), "ln J": round(lnj, 1), "asked at m_S": a, "asked at its own m_S": round(float(asked(-y, f[2], f[1])), 1), "m_S": f[2], "miss of the three forces": f[0]})
        r = rows[-1]
        print(f"{name:32s} fitted {fitted!s:5s} ln J {r['ln J']:6.1f} asked 3 TeV {a['3e+03']:6.1f} own m_S {r['asked at its own m_S']:6.1f} ({f[2]:.0e}) forces miss {f[0]:.2f}")
    m1 = read("relations_vacua.json")["M1, R7326"]
    q = m1["first draw"]
    j = m1["ln J1, 30 draws of the couplings: median, least, largest"]
    rows.append({"point": "M1 R7326, 30 draws", "forces used to choose it": False, "ln J": [round(v, 1) for v in j], "asked at m_S": {f"{ms:.0e}": round(float(asked(q["det Ye"] - q["det Yd"], ms, 8)), 1) for ms in (3e3, 1e4, 1e6, 1e8)}, "note": "mu from W, tuned; determinants of the first draw"})
    print(rows[-1])
    v = [r["ln J"] for r in rows[:-1]]
    un = [r["ln J"] for r in rows[:-1] if not r["forces used to choose it"]]
    fam = {}
    for r in rows[:-1]:
        fam.setdefault(r["point"].rsplit(" ", 1)[0], []).append(r["ln J"])
    out = {"note": __doc__, "rows": rows, "ln J, all: least, median, largest": [min(v), float(np.median(v)), max(v)], "first zeros only": un, "ln J along one family (same W)": {k: z for k, z in fam.items() if len(z) > 1 and "draw" in k}}
    print({k: z for k, z in out.items() if k not in ("note", "rows")})
    (r6.DATA / "relations6_vacua.json").write_text(json.dumps(out, indent=0))


if __name__ == "__main__":
    main()

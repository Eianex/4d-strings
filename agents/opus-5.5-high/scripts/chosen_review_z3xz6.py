# ruff: noqa: E501
"""The Z3 x Z6 rows that failed test 5 (forces with three tuned masses at most), once more with every mass free.

Usage: chosen_review_z3xz6.py OUT

Rows of data/z3xz6_siblings.json and data/larger_groups.json whose only failure is "5: miss ... with 3 tuned
masses". Programme and formulas of z3xz6_sib_forces.py (one loop, no string thresholds), with three changes, one
at a time:
  all     every type of extra pair has a free mass (not three at most); superpartners still at 1 to 10 TeV;
  m_S     the same, with the mass of the superpartners free from 1 TeV to 1e12 GeV;
  bounds  the same, with the floors that come from experiment only (colour 2.5 TeV, the rest 1 TeV) in place of
          1e16 GeV for colour and 1e12 GeV for fractional charges, and vevs up to 0.6 in place of 0.3.
The miss is the largest difference in 1/alpha; 0.5 or less passes.
"""

import json
import sys
from fractions import Fraction as Fr
from math import log, pi
from pathlib import Path

import e6_dot_three_forces as f
import numpy as np
import z3xz6_sib_forces as sf
from scipy.optimize import linprog

DATA = Path(__file__).resolve().parents[1] / "data"
XS = np.arange(5, 25, 0.2)


def miss(levels, types, top_ms, floors, eps):
    susy = np.array([float(sum(d[i] for d in f.SPART.values())) for i in range(3)])
    names = list(types)
    a = np.array([susy, *([float(z) for z in types[t]["db"]] for t in names)]).T
    best = (9e9, None, None)
    for x in XS:
        m = f.ms(x)
        r = f.INV - f.SM * log(m / f.MZ) / 2 / pi - np.array(levels, float) * x
        bounds = [(log(m / top_ms) / 2 / pi, log(m / 1e3) / 2 / pi)]
        for t in names:
            k = types[t]["light k"]
            lo = 0.0 if not k else -k * log(eps) / 2 / pi
            bounds.append((lo, max(lo, log(m / floors[types[t]["class"]]) / 2 / pi)))
        n = a.shape[1]
        s = linprog(np.eye(n + 1)[n], np.block([[a, -np.ones((3, 1))], [-a, -np.ones((3, 1))]]), np.r_[r, -r], bounds=[*bounds, (0, None)])
        if s.status == 0 and s.x[n] < best[0] - 1e-9:
            best = (float(s.x[n]), round(float(x), 2), {t: f"{m * np.exp(-2 * pi * u):.1e}" for t, u in zip(["susy", *names], s.x, strict=False)})
    return best


def main(out):
    rows = []
    for name, key in (("z3xz6_siblings.json", "rows"), ("larger_groups.json", None)):
        d = json.loads((DATA / name).read_text())
        for r in d[key] if key else d:
            if not (r.get("fails") or "").startswith("5:"):
                continue
            if any(k not in r for k in ("ranks", "pairs", "fractional", "charge unit", "levels")):
                rows.append({"file": name, "model": r["model"], "kY": r["kY"], "published": r["fails"], "skipped": "pairs, ranks or fractional charges not stored"})
                continue
            ty = sf.setup(r)
            lev = (*r["levels"], Fr(r["kY"]).limit_denominator(1000))
            old = {"f": 1e12, "c": 1e16, "n": 1e3}
            res = {"all": miss(lev, ty, 1e4, old, 0.3), "m_S": miss(lev, ty, 1e12, old, 0.3), "bounds": miss(lev, ty, 1e12, {"f": 1e3, "c": 2.5e3, "n": 1e3}, 0.6)}
            rows.append({"file": name, "model": r["model"], "kY": r["kY"], "index": r.get("index"), "extras": r.get("extras"), "published": r["fails"], "types": len(ty),
                         **{k: {"miss": round(v[0], 3), "1/alpha_st": v[1], "masses GeV": v[2]} for k, v in res.items()}})
            print(r["model"], r["kY"], r.get("index"), "|", r["fails"], "|", {k: round(v[0], 2) for k, v in res.items()}, flush=True)
    Path(out).write_text(json.dumps(rows, indent=1) + "\n")
    done = [r for r in rows if "all" in r]
    print("rows", len(rows), "done", len(done), {k: sum(r[k]["miss"] <= 0.5 for r in done) for k in ("all", "m_S", "bounds")})


if __name__ == "__main__":
    main(*sys.argv[1:])

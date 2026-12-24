"""Vacua of a Z6-I model without supersymmetry near the origin: one-loop masses + tree D-terms.

V / g_a^2 = sum_i mu_i |phi_i|^2 + (1/2) |sum_i |phi_i|^2 q_i|^2 on one weight of each field (roots
of the level-2 factors have q^2 = 1), mu in units M_s^2/(48 pi^2).
Obstruction. With any vevs that act through D-terms only, field j has mass mu_j + q_j.X, X = sum
|phi|^2 q. If c_j >= 0, sum c_j q_j = 0 and sum c_j mu_j < 0, no X makes all of them non-negative.
`obstruction` finds the most negative sum with sum c = 1 (linear programme) for a set of fields.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE ROW FRAME
"""

import json
import pickle
import sys
from collections import Counter
from pathlib import Path

import e6_z6i_masses as ms
import numpy as np
from scipy.optimize import linprog

TMP = Path("/tmp/z6i-su4")


def load(row, frame):
    """(weights: list of dicts with charge q, mu, sector, SM labels; roots; SM directions)."""
    _, roots, frs, *_ = pickle.loads((TMP / f"q{row}.pkl").read_bytes())
    a, b, w, f = frs[frame]
    y = f - (4 * a + 2 * b) / 3 - w
    out = []
    for m, o in enumerate(ms.report(row)):
        orb = [o["x"]]
        for x in orb:
            for r in roots:
                z = x - 2 * (x @ r) / (r @ r) * r
                if not any(np.abs(z - u).max() < 1e-5 for u in orb):
                    orb.append(z)
        for x in orb:
            la, lb, t = (round(2 * x @ v) for v in (a, b, w))
            y6 = round(6 * x @ y)
            out.append({"multiplet": m, "x": x, "mu": o["pole"] + o["smooth"], "n": o["n"],
                        "sector": o["sector"], "r": o["r"], "sm": (la, lb, t, y6),
                        "pole": o["pole"], "smooth": o["smooth"], "tail": o["tail"],
                        "dim": len(orb), "singlet": not any((la, lb, t, y6)),
                        "colour": bool(la or lb), "Q": round(t / 2 + y6 / 6, 4)})
    return out, roots, np.array([a, b, w, y])


def obstruction(fields):
    """(value, [(coefficient, field)]) of min sum c mu, c >= 0, sum c q = 0, sum c = 1."""
    q = np.array([f["x"] for f in fields])
    r = linprog([f["mu"] for f in fields], A_eq=np.vstack([q.T, np.ones(len(q))]),
                b_eq=np.r_[np.zeros(q.shape[1]), 1], bounds=(0, None), method="highs")
    if r.status:
        return None, []
    return r.fun, [(round(float(c), 4), f) for c, f in zip(r.x, fields, strict=True) if c > 1e-7]


def show(name, fields):
    v, c = obstruction(fields)
    print(name, "none" if v is None else round(v, 3))
    for k, f in c:
        print("   ", k, f["sector"], "SM", f["sm"], "Q", f["Q"], "mu", round(f["mu"], 2))
    return v


def table(fields):
    seen = {}
    for f in fields:
        seen.setdefault(f["multiplet"], []).append(f)
    rows = []
    for g in seen.values():
        c = Counter(tuple(f["sm"]) for f in g if min(f["sm"][:3]) >= 0)
        f = g[0]
        rows.append([f["sector"], f["dim"], f["n"], round(f["pole"], 2), round(f["smooth"], 2),
                     round(f["tail"], 2), round(f["mu"], 2), {str(k): v for k, v in c.items()}])
    return sorted(rows, key=lambda t: t[6])


def main(row, frame):
    fields, roots, _ = load(row, frame)
    rows = table(fields)
    for r in rows:
        print(*r)
    if len(sys.argv) > 3:
        Path(sys.argv[3]).write_text(json.dumps(rows))
    show("all fields", fields)
    show("singlets", [f for f in fields if f["singlet"]])
    show("without singlets", [f for f in fields if not f["singlet"]])
    show("coloured", [f for f in fields if f["colour"]])
    show("electrically charged", [f for f in fields if f["Q"]])
    show("doublets", [f for f in fields if f["sm"][2] and not f["colour"]])


if __name__ == "__main__":
    main(int(sys.argv[1]), int(sys.argv[2]))

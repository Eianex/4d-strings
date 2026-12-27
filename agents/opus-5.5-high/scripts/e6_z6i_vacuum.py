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
from scipy.optimize import Bounds, LinearConstraint, linprog, milp

TMP = Path("/tmp/z6i-su4")


def load(row, frame):
    """(weights: list of dicts with charge q, mu, sector, SM labels; roots; SM directions)."""
    d = pickle.loads((TMP / f"q{row}.pkl").read_bytes())
    roots, frs = d["roots"], d["frames"]
    a, b, w, f = frs[frame]
    y = f - (4 * a + 2 * b) / 3 - w
    span = np.linalg.pinv(roots) @ roots
    rho = roots[roots @ np.random.default_rng(1).normal(size=18) > 0].sum(0) / 2
    out = []
    for m, o in enumerate(ms.report(row)):
        orb = [o["x"]]
        for x in orb:
            for r in roots:
                z = x - 2 * (x @ r) / (r @ r) * r
                if not any(np.abs(z - u).max() < 1e-5 for u in orb):
                    orb.append(z)
        top = max(orb, key=lambda x: x @ rho)                   # Casimir of the nonabelian group
        cas = top @ span @ top + 2 * top @ rho
        for x in orb:
            la, lb, t = (round(2 * x @ v) for v in (a, b, w))
            y6 = round(6 * x @ y)
            out.append({"multiplet": m, "x": x, "mu": o["pole"] + o["smooth"], "n": o["n"],
                        "C2": cas,
                        "sector": o["sector"], "r": o["r"], "sm": (la, lb, t, y6),
                        "pole": o["pole"], "smooth": o["smooth"], "error": o["error"],
                        "dim": len(orb), "singlet": not any((la, lb, t, y6)),
                        "colour": bool(la or lb), "Q": round(t / 2 + y6 / 6, 4)})
    return out, roots, np.array([a, b, w, y])


def obstruction(fields):
    """(value, [(coefficient, field)]) of min sum c mu, c >= 0, sum c q = 0, sum c = 1."""
    q = np.array([f["x"] for f in fields])
    n, eps = q.shape[1], 1e-6                                 # the charges are good to 1e-7
    r = linprog([f["mu"] for f in fields], A_ub=np.vstack([q.T, -q.T]), b_ub=np.full(2 * n, eps),
                A_eq=np.ones((1, len(q))), b_eq=[1], bounds=(0, None), method="highs")
    if r.status:
        return None, []
    return r.fun, [(round(float(c), 4), f) for c, f in zip(r.x, fields, strict=True) if c > 1e-7]


def flat(fields, key=lambda f: f["mu"]):
    """The steepest direction with every D-term zero, off-diagonal ones included: at most one
    weight of each multiplet, so no root connects two vevs of one field. (value, [(w, field)])."""
    m, q = len(fields), np.array([f["x"] for f in fields])
    ids = sorted({f["multiplet"] for f in fields})
    one = np.array([[f["multiplet"] == i for f in fields] for i in ids], float)
    zero = np.zeros((m, m))
    r = milp(np.r_[[key(f) for f in fields], np.zeros(m)],
             integrality=np.r_[np.zeros(m), np.ones(m)],
             bounds=Bounds(0, 1), constraints=[
                 LinearConstraint(np.hstack([q.T, 0 * q.T]), -1e-6, 1e-6),
                 LinearConstraint(np.r_[np.ones(m), np.zeros(m)][None], 1, 1),
                 LinearConstraint(np.hstack([np.eye(m), -np.eye(m)]), -np.inf, 0),
                 LinearConstraint(np.hstack([zero[:len(ids)], one]), -np.inf, 1)])
    if r.x is None:
        return None, []
    return r.fun, [(round(float(c), 4), f) for c, f in zip(r.x, fields, strict=False) if c > 1e-5]


def neutral_runaway(fields, roots, sm):
    """Slope along neutral flat directions, its value with every error against it, what is left."""
    even = [f for f in fields if f["singlet"] and f["sector"][2] == "0"]
    for name, sel in (("k even", even), ("all", [f for f in fields if f["singlet"]])):
        v, c = flat(sel)
        w, _ = flat(sel, lambda f: f["mu"] + f["error"])
        print("strict neutral flat direction,", name, v, "errors against", w)
        for k, f in c:
            print("   ", k, f["sector"], "dim", f["dim"], "n", f["n"], "mu", round(f["mu"], 2))
        if c:
            x = np.array([f["x"] for _, f in c])
            left = roots[np.abs(roots @ x.T).max(1) < 1e-4]
            lab = Counter(tuple(int(round(t)) for t in 2 * sm[:3] @ r) for r in left)
            print("   rank broken", np.linalg.matrix_rank(x, tol=1e-4), "roots left", dict(lab))


def couplings(fields):
    """Marks "lift": a cubic term with one neutral scalar can give the field a mass.

    Sectors with even k: charge, point group and H-momentum -1 in each plane. If two of the fields
    have k = 1 only charge and point group are asked, so "lift" there means "not excluded".
    """
    both = []
    for f in fields:
        a, k = (int(t) for t in f["sector"].split("."))
        f["lift"], r = [], -f["r"][1:]
        both.append((a, k, f["x"], r, f))
        if a in (0, 3):
            both.append((a, k, -f["x"], -r, f))
        else:
            both.append((6 - a, k, -f["x"], -r, f))
    a, k = np.array([t[0] for t in both]), np.array([t[1] for t in both])
    x, r = np.array([t[2] for t in both]), np.array([t[3] for t in both])
    for s in np.flatnonzero([t[4]["singlet"] for t in both]):
        for i, t in enumerate(both):
            ok = (np.abs(x + x[i] + x[s]).max(1) < 1e-5) & ((a + a[i] + a[s]) % 6 == 0) & (
                (k + k[i] + k[s]) % 2 == 0)
            even = (k + k[i] + k[s]) == 0
            ok &= ~even | (np.abs(r + r[i] + r[s] + 1).max(1) < 1e-5) | (
                np.abs(r + r[i] + r[s] - 1).max(1) < 1e-5)
            for j in np.flatnonzero(ok):
                t[4]["lift"].append((both[s][4], both[j][4], bool(even[j])))


def show(name, fields):
    v, c = obstruction(fields)
    print(name, "none" if v is None else round(v, 3))
    for k, f in c:
        print("   ", k, f["sector"], "SM", f["sm"], "Q", f["Q"], "mu", round(f["mu"], 2),
              "dim", f["dim"], "lift", len(f.get("lift", [])))
    return v


def table(fields):
    seen = {}
    for f in fields:
        seen.setdefault(f["multiplet"], []).append(f)
    rows = []
    for g in seen.values():
        c = Counter(tuple(f["sm"]) for f in g if min(f["sm"][:3]) >= 0)
        f = g[0]
        rows.append([f["sector"], f["dim"], f["n"], round(float(f["C2"]), 3),
                     round(f["pole"], 2), round(f["smooth"], 2),
                     round(f["mu"], 2), round(f["error"], 2), {str(k): v for k, v in c.items()}])
    return sorted(rows, key=lambda t: t[6])


def main(row, frame):
    fields, roots, sm = load(row, frame)
    couplings(fields)
    rows = table(fields)
    print("sector, dimension, copies, C2, pole, smooth, total, error, weights (SU(3), 2 T3, 6 Y)")
    for r in rows:
        print(*r)
    if len(sys.argv) > 3:
        Path(sys.argv[3]).write_text(json.dumps(rows))
    charged = [f for f in fields if not f["singlet"]]
    show("all fields", fields)
    show("singlets", [f for f in fields if f["singlet"]])
    show("singlets, k even", [f for f in fields if f["singlet"] and f["sector"][2] == "0"])
    neutral_runaway(fields, roots, sm)
    show("charged", charged)
    show("charged, colourless, no cubic term with a singlet",
         [f for f in charged if not f["colour"] and not f["lift"]])
    show("charged, no cubic term with a singlet", [f for f in charged if not f["lift"]])


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]))

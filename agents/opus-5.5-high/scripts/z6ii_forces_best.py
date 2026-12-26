# ruff: noqa: E501
r"""Best sets of content 16, their forces, and the mass of the (3,2,-5/6) pair (task z6ii-forces).

1. Mass of X: for each content, superpartners at 1 TeV, vectors at M_s: lowest M_X with a miss <= 0.5 when every mass is free (linear programme for
   each x), and fewest lowered copies when one X pair is forced to 1e16, 1e14 or 1e10 GeV.
2. Sets of kind SU2 and d (z6ii_forces_16.py) with the best mass pattern: mass orders again up to k = 8 with two coefficient models, cubic up matrix for 12 draws of each, protected H_u at
   k <= 8, masses of the hidden doublets left (SU2), least miss with natural masses, fewest tuned copies (only the sets that
   pass and the three with the least natural miss).
Run: python FILE FIELDS.json CONTENTS.json SU2.json D.json OUT.json (CONTENTS.json = - skips part 1)
"""

import json
import sys

import numpy as np
import z6ii_forces_loop as lo
import z6ii_forces_masses as zm
import z6ii_forces_search as zs
from scipy.optimize import linprog


def x_mass(pairs, limit=.5):
    """(lowest M_X in GeV, {M_X: fewest copies lowered, X included})."""
    low, cost = np.inf, {}
    for x in lo.XS:
        m, r, names, a, top, _, _ = lo.setup(pairs, [], x, 1e3, 2.5e3, False)
        n, c = np.array([pairs[t] for t in names]), limit * 2 * np.pi
        s = linprog(-(np.array(names) == "X").astype(float), np.r_[a, -a], np.r_[r + c, c - r], bounds=[(0, h) for h in n * top], method="highs")
        if s.status == 0:
            low = min(low, m * np.exp(s.fun / pairs["X"]))
    for mx in (1e16, 1e14, 1e10):
        best = None
        for x in lo.XS:
            m = 5.27e17 * np.sqrt(4 * np.pi / x)
            r = dict(pairs) | {"X": pairs["X"] - 1}
            keep = lo.INV.copy()
            lo.INV = keep - lo.DB["X"] * np.log(m / mx) / 2 / np.pi
            xs, lo.XS = lo.XS, np.array([x])
            try:
                f = lo.fewest(r, [], 1e3, 2.5e3)
            finally:
                lo.INV, lo.XS = keep, xs
            if f and (best is None or (f[0] + 1, f[1]) < best[:2]):
                best = (f[0] + 1, f[1], f[2], f[3])
        cost[f"{mx:.0e}"] = best
    return float(low), cost


def doublets(f, vevs, mass, seed=0):
    """Doublets of the hidden SU(2) left and their generic mass rank."""
    dot = f.q @ f.g
    root = next(np.array(a) for a in f.hid if all(abs(dot[i] @ np.array(a)) < 1e-9 for i in vevs))
    w = 2 * (dot @ root) / (root @ f.g @ root)
    up, dn = ([i for i in f.one if abs(w[i] - s) < 1e-6] for s in (1, -1))
    z = np.array([[mass.terms(a, b)[0] for b in dn] for a in up])
    c = np.where(z < 99, np.random.default_rng(seed).normal(size=z.shape), 0)
    return {"doublets": len(up), "rank": int(np.linalg.matrix_rank(c)), "larger": sum(bool(abs(w[i]) > 1.5) for i in f.one)}


def main(fields, contents, su2, dd, out):
    f = zs.Fields(fields)
    res = {"X": {}, "sets": []}
    cs = []
    if contents != "-":
        with open(contents, encoding="utf8") as fo:
            cs = json.load(fo)
    for c in cs:
        p = dict(c["pairs"])
        for t in c["vectors"]:
            p[t] -= 1
        if p.get("X"):
            res["X"][c["content"]] = {"pairs of X": p["X"], "lowest M_X": None, "fewest": None}
            a, b = x_mass(p)
            res["X"][c["content"]].update({"lowest M_X": a if np.isfinite(a) else None, "fewest": b})
            print("X", c["content"], p["X"], f"{a:.1e}", {k: v and (v[0], round(v[1], 2), v[3]) for k, v in b.items()}, flush=True)
    for kind, path, want in (("SU2", su2, {}), ("d", dd, {"d": 1})):
        with open(path, encoding="utf8") as fo:
            rs = [r for r in json.load(fo) if r["no mass"] == want and r["free"]["light Q, u, H_u"][2] == 1]
        nat = []
        for r in rs:
            m = zm.Masses(f, r["vevs"], 8)
            a, b = m.run(r["seed"], .2, False), m.run(r["seed"], .2, True)
            miss = {t: sum(k is None for k in v) for t, v in a["orders"].items() if None in v}
            missb = {t: sum(k is None for k in v) for t, v in b["orders"].items() if None in v}
            draws = np.array([[m.run(s, .2, tied)["up"][0] for s in range(12)] for tied in (False, True)])
            tops, second = np.median(draws[..., 0], axis=1), float((draws[..., 1] / draws[..., 0].clip(1e-12)).max())
            zero = zm.forces(a["orders"], 1e3, most=0)[1]
            rec = {"kind": kind, "seed": r["seed"], "order": r["order"], "vevs": r["vevs"], "|v|^2": r["|v|^2"], "algebra left (Cartan, roots)": r["algebra left (Cartan, roots)"],
                   "orders k <= 8": a["orders"], "massless": [miss, missb], "light H_u k <= 8": [a["light Q, u, H_u"][2], b["light Q, u, H_u"][2]],
                   "top, median of 12 draws (free, tied)": tops.round(4).tolist(), "largest second / top": second, "natural miss": zero, "fewest tuned": None,
                   "natural miss 1e10": zm.forces(a["orders"], 1e10, most=0)[1][0]}
            if kind == "SU2":
                rec["hidden doublets"] = doublets(f, r["vevs"], m)
            nat.append(rec)
            rec["pass"] = bool(tops.min() >= .1 and second <= .2 and miss == want and missb == want)
        res["sets"] += nat
        good = [r for r in nat if r["pass"]]              # loose: median top >= .1, second <= .2 top; the strict criterion asks for second = 0
        for r in [*good, *sorted(nat, key=lambda r: r["natural miss"][0])[:3]]:
            r["fewest tuned"] = zm.forces(r["orders k <= 8"], 1e3)[0]
        print(kind, len(nat), "natural miss", min(r["natural miss"][0] for r in nat), max(r["natural miss"][0] for r in nat),
              "fewest", sorted(r["fewest tuned"][0] for r in nat if r["fewest tuned"]),
              "one heavy family", [(r["seed"], len(r["vevs"]), round(r["natural miss"][0], 2), r["fewest tuned"] and r["fewest tuned"][:2], r["top, median of 12 draws (free, tied)"], round(r["largest second / top"], 3)) for r in good],
              "median top >= .1:", sum(min(r["top, median of 12 draws (free, tied)"]) >= .1 for r in nat), "strict:", sum(min(r["top, median of 12 draws (free, tied)"]) >= .1 and r["largest second / top"] < 1e-6 for r in nat), "bad patterns at k = 8", sum(r["massless"] != [want, want] for r in nat), "H_u not light", sum(r["light H_u k <= 8"] != [1, 1] for r in nat),
              "doublets", {str(r.get("hidden doublets")) for r in nat}, flush=True)
    with open(out, "w", encoding="utf8", newline="\n") as fo:
        json.dump(res, fo)
        fo.write("\n")


if __name__ == "__main__":
    main(*sys.argv[1:])

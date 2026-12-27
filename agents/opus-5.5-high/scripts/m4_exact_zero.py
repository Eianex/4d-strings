# ruff: noqa: E501
r"""The 32-vev set of C14C91A0588D (M4) with the calculated coefficients of data/m4_exact_coefficients.json put into F (task m4-exact).

solve    zeros of F and D from random starts, for several draws of what is not calculated, moved along the flat directions to the smallest largest vev; the best one is stored
bracket  F of 91.1 = 58.2 82.0 (1 + J): the size of J, and the least common size of its vevs for |J| = 1
matter   masses, Yukawas and forces (every mass as it comes out) at the stored zero
Run: python FILE solve LABELS.pkl FIELDS.pkl CACHE.json SEEDS STARTS OUT.json | bracket OUT.json | matter LABELS.pkl OUT.json RES.json DRAWS
"""

import json
import sys
from collections import Counter
from math import factorial
from pathlib import Path

import m1_m4_vacuum as mv
import mpmath as mp
import numpy as np

DATA = Path(__file__).resolve().parents[1] / "data"


def coefficients(key):
    """The file of calculated coefficients of a model: C14C91A0588D (M4) or 551D40AD725A (M1)."""
    return DATA / ("m4_exact_coefficients.json" if key.startswith("C14C") else "m4_exact_coefficients_M1.json")


class Exact(mv.Exact):
    """The exact cubic and quartic coefficients, and the calculated ones of degree 5 to 7."""

    def __init__(self, c, key):
        super().__init__(c, key)
        self.name = c.name
        rows = json.loads(coefficients(key).read_text())["rows"]
        self.new = {(r["F of"], *sorted(r["vevs"])): r["r"] for r in rows if r["r"] is not None}

    def __call__(self, f):
        if len(f) <= 4:
            return super().__call__(f)
        k = (self.name[f[0]], *sorted(self.name[j] for j in f[1:]))
        if k not in self.new:
            return None
        return (mv.GST * mv.LAM) ** (len(f) - 3) * self.new[k] * np.prod(self.s[list(f)]) / np.prod([factorial(z) for z in Counter(f).values()])


def problem(labels, names, seed, fields, cache, top=8):
    from generic_count_zeros import Rule

    rule, q = Rule(fields, cache), mv.Model(labels).c.q
    old, mv.Exact = mv.Exact, Exact
    p = mv.Zero(labels, names, top, seed, zero=lambda fl: 4 < len(fl) <= 8 and rule([tuple(q[j].tolist()) for j in fl]) == "zero")
    mv.Exact = old
    rule.save()
    return p


def series(p, y):
    w = np.abs(np.exp(p.e @ (y[: p.t.n] + 1j * y[p.t.n :])) * p.val)
    return {int(k): round(float(w[p.k == k].sum()), 4) for k in sorted(set(p.k.tolist()))}


def solve(labels, fields, cache, seeds, starts, out):
    names, n = json.loads((DATA / "m1_m4_vacuum_M4_32.json").read_text())["names"], 32
    pts, best = [], None
    for seed in map(int, seeds.split(",")):
        p = problem(labels, names, seed, fields, cache)
        z = p.solve(int(starts), 7, log=False, up=1.0)
        for _, y in z[:5]:
            y = p.small(y, steps=250)
            V, y = p.sharp(y)
            s = series(p, y)
            r = {"seed": seed, "V": mp.nstr(V, 4), "largest": float(np.exp(y[:n].max())), "median": float(np.exp(np.median(y[:n]))), "real flat": p.flat(y)[0], "sum of |terms of F| by degree": s, "vevs": [[float(y[i]), float(y[n + i])] for i in range(n)]}
            pts.append(r)
            if best is None or r["largest"] < best["points"][0]["largest"]:
                best = {"names": names, "points": [r], "check": mv.export(p, p.last)}
            print(seed, {k: v for k, v in r.items() if k != "vevs"}, flush=True)
        print("draw", seed, "zeros", len(z), "of", starts, "| terms", {f"{a} {b}": v for (a, b), v in sorted(p.stat.items())}, f"| misfit of the known coefficients to hidden invariants {p.worst:.1e}", flush=True)
    for r in pts:
        r.pop("vevs") if r is not best["points"][0] else None
    json.dump(best | {"every zero": [{k: v for k, v in r.items() if k != "vevs"} for r in pts]}, open(out, "w"))


def bracket(file):
    r = {(x["F of"], *sorted(x["vevs"])): x for x in json.loads((DATA / "m4_exact_coefficients.json").read_text())["rows"]}
    v = r["91.1", *sorted("17.1 52.0 58.2 72.0 82.0 88.1".split())]
    s = (mv.GST * mv.LAM) ** 4
    d = json.load(open(file))
    print("J = a (17.1 52 72 88.1) + b (51 52)^2 + ...; a =", round(v["r"] * s, 3), "+-", round(v["error"] * s, 3), "b =", round(s / 4, 2), "x r, r not calculated (four twist fields)")
    for q in (0, 0.25, 0.5, 1.0, 1.1225):
        print("  r =", q, "least common size of these vevs with |J| = 1 to this degree:", round((s * (abs(v["r"]) + q / 4)) ** -0.25, 3))
    for x in d["every zero"]:
        print("  zero: largest vev", round(x["largest"], 3), "V", x["V"])


def matter(labels, vac, out, draws):
    import a2cubed_28_joint as jt
    import m1_m4_physics as ph
    import wide2_chosen_checks as wc

    rec, res, fo = json.load(open(vac)), [], jt.Forces()
    ms = 1.12 * 1.217e18                                           # string units to GeV, as in goldstone_review_forces.py
    for s in range(int(draws)):
        p = ph.Physics(labels, rec, 0, 100 + s)
        o = ph.look(p, 6, 5)
        given = [("T" if k == "W" else k, max(m * ms, 1e3)) for k, v in o["masses"].items() for m in v["values"][: v["pairs"]] if not (k == "L" and m < 1e-10)]
        f = wc.forces_fit(fo, given, [], 1e3)
        y = max(o["yukawas"], key=lambda y: max(y["up"]))
        h = max(y["H_d"], key=lambda h: sum(x > 1e-12 for x in h["leptons"] + h["down"]))
        r = {"draw": s, "light": o["light"], "masses in GeV": {k: [float(f"{m * ms:.3g}") for m in v["values"]] for k, v in o["masses"].items()}, "up": y["up"], "down": h["down"], "leptons": h["leptons"],
             "miss of 1/alpha": round(f[0], 2), "1/alpha_st": f[1], "m_S": f[2]}
        res.append(r)
        print(r, flush=True)
    json.dump(res, open(out, "w"), indent=0)


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])

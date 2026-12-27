# ruff: noqa: E501
r"""A support of controlled_sets_scan.py as a point: all of D, F to a chosen degree, masses, Yukawas, lepton and baryon number terms, forces (task controlled-sets, part 3).

One number per hidden invariant, all of them drawn (modulus of the invariant vector 1, times (g_st Lambda)^(k-3), as in m1_m4_physics.py): there are no stored exact coefficients for these contents,
so sizes are orders of magnitude; on a flat support V = 0 uses none of them.
Run: python FILE LABELS.pkl SCAN.jsonl LINE DEGREE STARTS DRAWS MASS_VEVS OUT.json [YUKAWA_VEVS] [ZERO.json:DRAW]     ZERO: a file of controlled_sets_zero.py, whose zero is used instead of a new search
"""

import json
import sys
import time
from collections import Counter

import m1_m4_physics as ph
import m1_m4_vacuum as mv
import mpmath as mp
import numpy as np
from generic_count_lib import reduce
from scipy.optimize import Bounds, LinearConstraint, milp

GEV = 1.12 * 1.217e18                                              # string units to GeV


class NoTable:
    """No stored coefficient: everything is drawn."""

    def __init__(self, c, key):
        self.no, self.s, self.scale, self.top = [None] * len(c.q), np.ones(len(c.q)), Counter(), 0

    def __call__(self, f):
        return None


mv.Exact = NoTable
ph.Physics.states = lambda self: None


def first(m, on, f, most=60, seconds=30):
    """Least number of vevs of ON whose product fills W with the fields F, at any degree, from the charges and the lower bounds of the plane rotations; "never" is a proof, "?" undecided."""
    c = m.c
    mod = np.array(m.mod)
    k = np.flatnonzero(mod > 0)
    n = len(on)
    a = np.zeros((len(mod) + 3, n + len(k)))
    a[: len(mod), :n] = np.array(m.x[on]).T
    a[k, n + np.arange(len(k))] = mod[k]
    a[len(mod) :, :n] = c.r[on].T
    r = (m.t - m.x[list(f)].sum(0)).astype(float)
    top = -6 - c.r[list(f)].sum(0)
    s = milp(np.r_[np.ones(n), np.zeros(len(k))], constraints=LinearConstraint(a, np.r_[r, np.full(3, -np.inf)], np.r_[r, top]), integrality=np.ones(n + len(k)),
             bounds=Bounds(np.r_[np.zeros(n), np.full(len(k), -1e4)], np.r_[np.full(n, most), np.full(len(k), 1e4)]), options={"time_limit": seconds})
    return round(s.fun) if s.x is not None and s.status == 0 else "never" if s.status == 2 else "?"


def forces(masses, ms=3e3):
    """Miss of 1/alpha with the masses as they come (GeV by kind), one loop, no thresholds, superpartners at MS."""
    import a2cubed_28_joint as jt
    import wide2_chosen_checks as wc

    f = wc.forces_fit(jt.Forces(), [("T" if k == "W" else k, max(x, ms)) for k, v in masses.items() for x in v], [], ms)
    return {"miss": round(float(f[0]), 2), "1/alpha_st": f[1], "m_S": f[2]}


def main(labels, scan, line, degree, starts, draws, nm, out, ny=4, zero=None):
    rec = [json.loads(x) for x in open(scan)][int(line)]
    t0 = time.time()
    p = mv.Zero(labels, rec["on"], int(degree), 1, use=False)
    m, c = p.ct.m, p.t.c
    n = p.t.n
    b = m.lattice(p.t.on)
    res = {"key": rec["key"], "line": int(line), "on": rec["on"], "terms of F by degree": {str(k): v for k, v in Counter(p.k.tolist()).items()}, "equations": [c.name[j] for j in p.rows]}
    fed = [int(j) for j in p.ct.neu if reduce(b, m.x[j]) == reduce(b, m.t)]
    res["first vevs in F of every field of the class of W"] = {c.name[j]: first(m, p.t.on, [j]) for j in fed}
    print(res, f"{time.time() - t0:.0f} s", flush=True)
    y0 = np.r_[np.log(np.sqrt(np.maximum(rec["size"], 1e-6))), np.zeros(n)]
    if zero:
        import controlled_sets_zero as cz

        d = json.load(open(zero.rsplit(":", 1)[0]))["draws"][int(zero.rsplit(":", 1)[1])]
        d = ([z for z in [d, *d["then"]] if "vevs" in z] or [d])[-1]
        p = cz.Zero(labels, rec["on"], max(map(int, d["series"])), 1 + int(zero.rsplit(":", 1)[1]), use=False)
        y0 = np.array(d["vevs"]).T.ravel()
    zs = p.solve(int(starts), 7, log=False) if int(starts) else []
    y = p.newton(y0)
    zs = ([(float(np.exp(y[:n]).max()), y)] if y is not None else []) + zs
    print("zeros", len(zs), "of", int(starts) + 1, "largest vevs", [round(z[0], 3) for z in zs[:6]], flush=True)
    if not zs:
        json.dump(res, open(out, "w"), indent=0)
        return
    y = min(zs, key=lambda z: z[0])[1]
    y = y if zero else p.small(y)
    V, y = p.sharp(y)
    x = np.exp(y[:n])
    fl = p.flat(y)
    res |= {"V": mp.nstr(V, 5), "vevs": {c.name[j]: [float(y[i]), float(y[n + i])] for i, j in enumerate(p.t.on)}, "largest": float(x.max()), "median": float(np.median(x)), "real flat directions": fl[0], "generators broken": fl[3], "hidden generators and U(1)": int(2 * len(p.whole) // 2 + np.linalg.matrix_rank(p.ct.dq, tol=1e-7))}
    print("V", mp.nstr(V, 3), "largest", x.max(), "median", np.median(x), "flat", fl, "U(1) left", p.ct.leftover(p.on), "rank of neutral charges", np.linalg.matrix_rank(p.ct.dq, tol=1e-7), "roots", len(p.whole), flush=True)
    zero = dict(rec, names=rec["on"], points=[{"vevs": [[float(y[i]), float(y[n + i])] for i in range(n)]}])
    res["draws"] = []
    for s in range(int(draws)):
        q = ph.Physics(labels, zero, 0, 100 + s, use=False)
        o = ph.look(q, int(nm), int(ny))
        g = {k: [v * GEV for v in z["values"][: z["pairs"] - (k == "L")]] for k, z in o["masses"].items()}
        o["masses in GeV"] = {k: [float(f"{v:.2g}") for v in z] for k, z in g.items()}
        o["forces"] = forces(g)
        res["draws"].append(o)
        print("draw", s, o["masses in GeV"], {k: z["massless"] for k, z in o["masses"].items()}, o["forces"], "light", o["light"], flush=True)
        for z in o["yukawas"]:
            print("    H_u", z["H_u"], "up", z["up"], z["up by vevs"], *[("H_d", h["L"], "down", h["down"], "lep", h["leptons"]) for h in z["H_d"]], flush=True)
    for z in res["draws"][0]["couplings by classes, least number of vevs"] if res["draws"] else []:
        print("   ", z, flush=True)
    json.dump(res, open(out, "w"), indent=0, default=str)


if __name__ == "__main__":
    main(*sys.argv[1:])

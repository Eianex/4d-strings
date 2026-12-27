# ruff: noqa: E501
r"""The matter at a stored zero (m4_exact_controlled.py): masses, Yukawas with the H_d that makes mu a term of K, lepton number terms, forces with every mass as it comes out (task m4-exact).
The null space of the e block still holds the partners of the broken gauge bosons (two in the 25-vev set of M4), so "leptons" can show a Yukawa of one of them: the value by classes, "leptons" in the couplings, decides.
Run: python FILE LABELS.pkl ZERO.json OUT.json MASS_VEVS YUKAWA_VEVS DRAWS
"""

import json
import sys

import a2cubed_28_joint as jt
import m1_m4_physics as ph
import numpy as np
import wide2_chosen_checks as wc
from generic_count_lib import reduce

MS = 1.12 * 1.217e18                                               # string units to GeV, as in goldstone_review_forces.py


def main(labels, vac, out, nm, ny, draws):
    rec, res, fo = json.load(open(vac)), [], jt.Forces()
    for s in range(int(draws)):
        p = ph.Physics(labels, rec, 0, 100 + s)
        o, b, c, m = ph.look(p, int(nm), int(ny)), p.m.lattice(p.t.on), p.c, p.m
        cl = lambda n: np.array(reduce(b, m.x[c.name.index(n)]))  # noqa: B023, E731
        r = {"draw": s, "masses in GeV": {k: {"values": [float(f"{x * MS:.2g}") for x in v["values"][: v["pairs"]]], "rank by vevs": v["rank by vevs"], "without mass": v["massless"]} for k, v in o["masses"].items()}, "Higgs": []}
        zero = reduce(b, 0 * m.t)
        for y in o["yukawas"]:
            for h in y["H_d"]:
                q = reduce(b, cl(y["H_u"][0]) + cl(h["L"][0]))
                r["Higgs"].append({"H_u": y["H_u"], "H_d": h["L"], "mu": "K" if q == zero else "W" if q == reduce(b, m.t) else "2w" if q == reduce(b, 2 * m.t) else "other",
                                   "up": y["up"], "up by vevs": y["up by vevs"], "down": h["down"], "down by vevs": h["down by vevs"], "leptons": h["leptons"], "leptons by vevs": h["leptons by vevs"]})
        r["couplings, least number of vevs"] = o["couplings by classes, least number of vevs"]
        for ms in (1e3, 3e3):
            given = [("T" if k == "W" else k, max(x * MS, ms)) for k, v in o["masses"].items() for x in v["values"][: v["pairs"]] if not (k == "L" and x < 1e-10)]
            f = wc.forces_fit(fo, given, [], ms)
            r[f"forces, least mass {ms:.0f} GeV"] = {"miss of 1/alpha": round(f[0], 2), "1/alpha_st": f[1], "m_S": f[2]}
        res.append(r)
        print(json.dumps(r), flush=True)
    json.dump(res, open(out, "w"), indent=0)


if __name__ == "__main__":
    main(*sys.argv[1:])

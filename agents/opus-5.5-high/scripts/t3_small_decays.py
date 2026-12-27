# ruff: noqa: E501, E731
"""Lowest number of vevs in u^c d^c d^c and Q d^c L among the light fields at protected points of T3 (task t3-small).

t3_vacuum_physics.table counted udd and uude with the wrong root of SU(3) for the second antitriplet, so it always gave 0 (corrected on 2026-12-27).  Here the count is made again from the
charges: one term = light u^c, d^c, d^c with colours adding to zero, times n_i >= 0 powers of the vevs, times picture changes, exactly the charges of W; smallest sum of n_i by integer programming.
Classes only: an invariant tensor of the hidden group could still vanish on a given product.   Run: python FILE [OUT.json]
"""

import itertools
import json
import sys

import k_masses as km
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from t2_vacuum import Model
from t3_vacuum_physics import Physics


def fewest(m, S, v):
    """Fewest vevs that complete the charge vector v to a term of W; None if there is no term."""
    a = np.c_[np.array([m.v[i] for i in S]).T, np.array(m.R).T].astype(float)
    b = np.array(m.W, float) - np.array(v, float)
    s = milp(np.r_[np.ones(len(S)), np.zeros(len(m.R))], constraints=LinearConstraint(a, b, b), integrality=np.ones(a.shape[1]), bounds=Bounds(np.r_[np.zeros(len(S)), np.full(len(m.R), -200)], np.r_[np.full(len(S), 60), np.full(len(m.R), 200)]), options={"time_limit": 20})
    return None if s.x is None else int(round(s.fun))


def decays(ph, S):
    m, sub, lt = ph.m, ph.sub, ph.light(S)
    t = ph.table(S)
    tot = lambda *x: [sum(y) for y in zip(*x, strict=True)]
    udd = {tuple(tot(m.v[u], sub(m.v[a], ph.rb), sub(m.v[b], ph.th))) for u in lt["u"] for a, b in itertools.combinations(lt["d"], 2)}
    qdl = {tuple(tot(sub(m.v[q], ph.th), m.v[d], sub(m.v[x], ph.rw))) for q in lt["Q"] for d in lt["d"] for x in lt["L"]}
    out = {"udd": t["udd"], "uude": t["uude"], "QdL for each H_d": [c["QdL"] for c in t["H_d choices"]]}
    for k, x in (("udd", udd), ("Q d L or Q d H_d", qdl)):
        n = sorted(y for v in x if (y := fewest(m, S, v)) is not None)
        out["vevs in " + k] = n
    return out


if __name__ == "__main__":
    mo = Model(km.DATA / "t3_vacuum_table.json.gz")
    p = Physics(mo)
    v = json.loads((km.DATA / "t3_small_vacua.json").read_text())
    sets = {k: sorted(map(int, v[k]["point"])) for k in ("S1", "S2", "S3") if k in v}
    sets |= {k: r["S"] for k, r in json.loads((km.DATA / "t3_point_sets.json").read_text()).items()}
    sets |= {k: sorted(map(int, r["point"])) for k, r in json.loads((km.DATA / "t3_point_vacua.json").read_text()).items()}
    res = {}
    for name, s in sets.items():
        res[name] = decays(p, s)
        print(name, json.dumps(res[name]), flush=True)
    if len(sys.argv) > 1:
        open(sys.argv[1], "w").write(json.dumps(res, indent=1))

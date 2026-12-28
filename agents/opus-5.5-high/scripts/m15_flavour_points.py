# ruff: noqa: E501, E741
r"""Best points of the searches of m15-flavour in one file: sizes of the vevs, violation by demand and every quantity, imposed or not.

Run: python FILE TERMS.pkl OUT.json NAME=POINT.pkl=DEMANDS ...
"""

import json
import pickle
import sys

import m15_flavour as mf
import numpy as np


def main(terms, out, *points):
    d, rows = mf.Data(terms), []
    for p in points:
        name, path, demands = p.split("=")
        l = np.asarray(pickle.load(open(path, "rb"))[1])
        v = mf.value(d, l, demands.split(","), slack=5)
        o = mf.Program(d, l, ("D", "F", "order", "forces", "proton", "up", "down", "lepton", "ckm", "nu"), slack=5).out
        gap = {k: round(x - float(np.log(5)), 2) for k, x in o.pop("F: worst gap").items() if x > np.log(5) + 0.01}
        up, dn, le = o["up"], o["down"], o["lepton"]
        r = {"m_tau/m_b": le[0] / dn[0], "m_mu/m_tau": le[1] / le[0], "m_e/m_tau": le[2] / le[0], "m_u/m_c": up[2] / up[1], "m_d/m_s": dn[2] / dn[1], "V_us": o["CKM: us"], "V_ub": o["CKM: cb, ub, td"][1], "V_td": o["CKM: cb, ub, td"][2]}
        rows.append({"name": name, "demands": demands.split(","), "violation": v[0], "by demand": {k: round(x, 3) for k, x in v[2].items() if x > 1e-3}, "F: ln of the ratio of the two leading terms beyond ln 5": gap, "light families, mixings (reserved unless imposed)": r,
                     "values": o, "l": dict(zip(d.names, map(float, l), strict=True))})
        print(name, round(v[0], 3), rows[-1]["by demand"], gap, {k: f"{x:.1e}" for k, x in r.items()})
    json.dump({"task": "m15-flavour", "note": "sizes, not solutions of F = 0; l = ln|v| in units of M_s", "points": rows}, open(out, "w"), indent=0, default=float)


if __name__ == "__main__":
    main(*sys.argv[1:])

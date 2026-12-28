# ruff: noqa: E501, E741
r"""Final table of task origin-16: models with the wanted spectrum (cubic top, light u at the points), written to data/origin16.json.

Input: the 374 classes and the lists of origin16_masses.  One line per (class, k_Y): fields, D = 0, forces, and the least allowed order of
    Q_i u(points) H_u(points),  Q_i u(points) H_u(plane 3),  Q_i d H_d,  ubar u,  H_u H_d.      8 = not allowed up to order 7, null = no such field pair.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE CLASSES.json OUT.json MASSES.json ...
"""

import json
import sys
from fractions import Fraction

import numpy as np
import origin16_orders as O


def line(e, s):
    y = np.array([float(Fraction(v)) for v in s["Y"]])
    out, pr, mu = O.table(e, y)
    x = {"up, H at points": O.least(out, lambda a, b: a.startswith("u") and "point" in a and "point" in b)}
    x["up, H on plane 3"] = O.least(out, lambda a, b: a.startswith("u") and "point" in a and "plane 3" in b)
    x["down"] = O.least(out, lambda a, b: a.startswith("d"))
    x["ubar on planes, u at points"] = [min((o for (a, b), o in pr.items() if "point" in a and k in b), default=None) for k in ("plane 1", "plane 2", "plane 3")]
    x["H_u H_d for H_u on planes 1, 2, 3, at points"] = [min((o for (a, b), o in mu.items() if k in a), default=None) for k in ("plane 1", "plane 2", "plane 3", "point")]
    return x


if __name__ == "__main__":
    L = json.load(open(sys.argv[1]))
    keep, seen = [], set()
    for name in sys.argv[3:]:
        for s in json.load(open(name)):
            p = s["planes/3, points"]
            if not s["up3"] or not p["ub"][0] or p["u"][1] <= p["ub"][1] or (s["class"], s["k_Y"]) in seen or s["D"] != "fine":
                continue
            seen.add((s["class"], s["k_Y"]))
            f = (s.get("forces") or {}).get("3000.0")
            r = {k: s[k] for k in ("class", "k_Y", "Y", "D")} | {"v,a,b": L[s["class"]]["v,a,b"], "second": L[s["class"]]["second"], "copies: planes/3, points": p, "forces [L, x]": f and [round(z, 2) for z in f]}
            keep.append(r | line(L[s["class"]], s))
            print({k: v for k, v in keep[-1].items() if k not in ("Y", "v,a,b", "second")}, flush=True)
    text = ",\n".join(json.dumps(r) for r in sorted(keep, key=lambda r: (r["class"], float(Fraction(r["k_Y"])))))
    open(sys.argv[2], "w").write('{"classes with three plane Q": ' + json.dumps([[e["v,a,b"], e["second"]] for e in L], separators=(",", ":")) + ',\n"models": [\n' + text + "\n]}\n")

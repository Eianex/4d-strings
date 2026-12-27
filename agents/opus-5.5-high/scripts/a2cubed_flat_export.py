# ruff: noqa: E501
"""Write exact D-flat sets with the ids of the exported field list (a2cubed-flat).

Every set: exact |v|^2 (units |v|^2 q summed = -Tr q), rechecked here from the exported list alone with the
exact Gram matrix; at most one component of each hidden doublet, so the off-diagonal D-terms vanish.
Run: PYTHONPATH=agents/opus-5.5-high/scripts python FILE FIELDS EXPORT OUT NAME=SET.json ...
"""

import json
import sys
from fractions import Fraction as Fr
from pathlib import Path

import a2cubed_flat_lib as fl
import a2cubed_flat_masses as fm
import a2cubed_flat_search as fs

TOP = 120  # index of the H_u of the cubic top coupling (id 73) in content 28


def main(fields, export, out, *sets):
    f = fl.Fields(fields)
    old = json.load(open(export, encoding="utf8"))[f"content {f.d['row']}"]
    ids = {}
    for m in old["fields"]:
        for c, q in enumerate(m["components"]):
            key = tuple(m["sector"]), tuple(-t for t in m["6 r_B"][1:]), tuple(q)
            ids.setdefault(key, []).append((m["id"], c))
    mine = {}
    for i, a in enumerate(f.d["fields"]):
        key = tuple(a["g"]), tuple(a["R"]), tuple(a["q432"])
        mine[i] = ids[key].pop(0)
    charge = {(m["id"], c): q for m in old["fields"] for c, q in enumerate(m["components"])}
    tr = [sum(q[k] for q in charge.values()) for k in range(22)]
    p = Path(out)
    res = json.loads(p.read_text(encoding="utf8")) if p.exists() else {"sets": {}}
    res["note"] = (
        "D-flat sets of content 28: {'id.component': |v|^2} with id and component of a2cubed_check_fields.json; "
        "sum |v|^2 charge = - sum of all charges, exact, in all 22 coordinates. Physical size: multiply by "
        "M_s^2/(48 pi^2). index = position in the list of a2cubed_flat_fields.py."
    )
    low = fm.Masses(f, f.of["1"], 0, ()).low
    for s in sets:
        name, path = s.split("=")
        on = sorted(json.load(open(path)))
        pt = fs.exact_point(f, on)
        assert pt is not None
        for k in range(22):
            assert sum(v * charge[mine[i]][k] for i, v in pt.items()) == -tr[k]
        assert len({mine[i][0] for i in on}) == len(on), "two components of one doublet"
        rank, roots = fl.unbroken(f, on)
        res["sets"][name] = {
            "number of vevs": len(on),
            "unbroken (rank, roots)": [rank, roots],
            "index": on,
            "covector y: y.x >= 0 on the vevs, y.(x_H + x_L) > 0 for all L": fs.covector(
                f, on, TOP, [low[j] for j in f.of["L"]]
            ),
            "|v|^2": {f"{mine[i][0]}.{mine[i][1]}": str(Fr(pt[i])) for i in on},
        }
        print(name, len(on), rank, roots)
    p.write_text(json.dumps(res, indent=1) + "\n", encoding="utf8", newline="\n")


if __name__ == "__main__":
    main(*sys.argv[1:])

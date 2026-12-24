# ruff: noqa: E501
"""Input for a2cubed_16_18_dump.py from the D-flat sets of a2cubed_filters_joint.py: exact |v|^2, group kept and discrete anomalies.
Run: python FILE JOINT.json ROW CLASS OUT.json   (CLASS: beginning of the class name, e.g. "Z3 baryon")
"""

import json
import sys
from pathlib import Path

import a2cubed_filters as fl
import a2cubed_proton_sym as ps
import a2cubed_proton_vacuum as pv


def main(joint, row, cls, out):
    ch = json.loads(Path(joint).read_text())[row]["characters"]
    _, f, _, _ = next(fl.known([int(row)]))
    g = ps.Group(f)
    at = {tuple(z): i for i, z in enumerate(g.comp)}
    kept = []
    for x in ch:
        if x["class"].startswith(cls) and x["flat"] == "yes" and x["top"]:
            s = [g.s.index(at[tuple(z)]) for z in x["set"]]
            y = pv.exact(g, s)
            k = pv.kept(g, s)
            print(len(kept), x["chi"], "net", x["net N (phase that L H_u N needs)"], x["net singlets, any phase"], "top", x["top"], "vevs", len(s), "invariant fields", len(g.even(k)), "exact D = 0", y is not None,
                  "group kept", [int(n) for _, n in k], "anomalies", pv.anomalies(g, k), "roots left", pv.roots_left(g, s), flush=True)
            if y:
                kept.append({"options": [{"grade": x["class"]}], "gens": [[x["n"], x["chi"]]], "set": x["set"], "|v|^2": [str(v) for v in y]})
    Path(out).write_text(json.dumps({"3": {"kept": kept}}))


if __name__ == "__main__":
    main(*sys.argv[1:])

# ruff: noqa: E501
"""Class of mu for the sets of the lists of M1 and M4 (data/m1_m4_lists_*.json) whose F = 0 is solvable (task k-masses).
Run: python FILE LABELS OUT.json      LABELS: directory with the label files 551D40AD725A.pkl and C14C91A0588D.pkl
"""

import json
import sys
from collections import Counter
from pathlib import Path

import k_masses as km


def rows(d):
    """The solvable sets of a list, each once."""
    seen = set()
    for r in d["sets solvable"] + d.get("sets without uude, solvable to degree 10", []):
        if tuple(r["vevs"]) not in seen:
            seen.add(tuple(r["vevs"]))
            yield r


if __name__ == "__main__":
    out = {}
    for name, key in (("M4", "C14C91A0588D"), ("M1", "551D40AD725A")):
        res = []
        for r in rows(json.loads((km.DATA / f"m1_m4_lists_{name}.json").read_text())):
            v = km.label_model(Path(sys.argv[1]) / f"{key}.pkl", r["vevs"])
            p = v.pairs()
            y = [{k: z for k, z in o.items() if k != "classes"} for o in v.yukawas()]
            res.append({"vevs": r["vevs"], **{k: r.get(k) for k in ("solvable from", "flat", "excess", "Z2")}, "pairs": p, "best choices": y[:3], "best with mu from K": next((o for o in y if o["mu"] == "K"), None)})
        for x in res:
            q = x["pairs"]
            x["class of mu"] = "no Higgs pair massless in W" if "L" not in q else "K" if q["L"]["mass from K"] == q["L"]["massless in W"] else "2W" if q["L"]["class 2W"] else "other"
        out[name] = res
        print(name, len(res), Counter((x["class of mu"], x["solvable from"]) for x in res))
        good = [x for x in res if x["class of mu"] == "K" and all(z["massless in W"] == z["mass from K"] for z in x["pairs"].values()) and x["best with mu from K"]]
        good.sort(key=lambda x: (-(x["best with mu from K"]["up"][0] > 0), -sum(x["best with mu from K"][k][0] for k in ("up", "down", "lepton"))))
        for x in good[:12]:
            print("  ", len(x["vevs"]), "vevs, F from", x["solvable from"], {k: z["massless in W"] for k, z in x["pairs"].items()}, x["best with mu from K"])
    Path(sys.argv[2]).write_text(json.dumps(out))

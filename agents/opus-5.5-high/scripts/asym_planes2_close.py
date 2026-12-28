# ruff: noqa: E501, E741
r"""Both tests at once: pairs of origins that the quark data allow (charges, all neutral states on) and forces that can join at one loop  (task asym-planes-2, part 14)

Allowed pairs (asym_planes2_fit.py): one of the two quark types has the tensor K6 with the light quark at the points (Higgs in the planes, "TU 3", or in the same class, "TT 3"); the other one has C ("TT 1") or K6 ("UT 3", "TU 3", "TT 3").
Run: python FILE NEED.json FORCES.json OUT.json
"""
import json
import sys
from collections import Counter

if __name__ == "__main__":
    need, forces = json.load(open(sys.argv[1])), json.load(open(sys.argv[2]))["strings"]
    key = lambda r: (r["case"], r["kind"], r["kY"], json.dumps(r["w"]))   # noqa: E731
    join = {key(r): r["joined at 1/a"] for r in forces}
    six, other = ("TU 3", "TT 3"), ("TT 1", "UT 3", "TU 3", "TT 3")
    out = []
    for r in need:
        u, d = r["up"], r["down"]
        top1 = bool(u.get("TT 1")) and any(d.get(x) for x in six)
        top3 = any(u.get(x) for x in six) and any(d.get(x) for x in other) or any(d.get(x) for x in six) and any(u.get(x) for x in other)
        out.append({**{k: r[k] for k in ("case", "kind", "kY", "w", "confining", "plane triangle", "up", "down")}, "quarks, top with 1 vev": top1, "quarks, top with 3 vevs": top3 and not top1, "joined at 1/a": join[key(r)]})
    n = Counter((o["quarks, top with 1 vev"], o["quarks, top with 3 vevs"], o["joined at 1/a"] is not None) for o in out)
    print("with D = 0:", len(out), " (top 1 vev, top 3 vevs, forces):", dict(n))
    for f in ("quarks, top with 1 vev", "quarks, top with 3 vevs", "joined at 1/a"):
        print(f, sorted(Counter((o["case"], o["kind"], o["kY"]) for o in out if o[f]).items()))
    print("joined, their couplings:", Counter((o["case"], o["kind"], o["kY"], str({k: v for k, v in sorted(o["up"].items())}), str(dict(sorted(o["down"].items())))) for o in out if o["joined at 1/a"]))
    print("largest k_Y with neither", Counter(o["kY"] for o in out if o["kY"] < 3 and not o["quarks, top with 1 vev"] and not o["quarks, top with 3 vevs"]), Counter(o["kY"] for o in out if o["kY"] < 3))
    with open(sys.argv[3], "w") as fh:
        json.dump({"counts": {str(k): v for k, v in n.items()}, "strings": out}, fh)

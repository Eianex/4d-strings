# ruff: noqa: E501
"""guarded_build_sizes.py for one parity with the error at a factor 10 as the aim, longer chains and more sets  (task guarded-build, step 3)

Run: python FILE OUT.json WINDOW.json ROW PASS SEEDS TOP log10_m_S ...
"""
import json
import sys

import guarded_build_sizes as G

if __name__ == "__main__":
    a, old, res = sys.argv, G.ascend, []
    r = next(x for x in json.load(open(a[2])) if x["row"] == int(a[3]))
    p = r["passes"][int(a[4])]
    G.ascend = lambda *x: old(*x, free=10., steps=200)
    for ms in map(float, a[7:]):
        for o in G.study(r, p, ms, int(a[5]), int(a[6])):
            res.append({"row": r["row"], "V": r["V"], "pass": int(a[4]), "z": p["z"], "light H_u": p["light H_u"]} | o)
            print(ms, o["seed"], o["on"], o["error (free 1, 3, 10)"], o["top share, largest term of the top doublet"], flush=True)
            json.dump(res, open(a[1], "w"), separators=(",", ":"))

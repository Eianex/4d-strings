# ruff: noqa: E501
r"""Task tuned-higgs: the terms of one searched set, cut from the table of its class, in the form tuned_higgs_draws.py reads.
Run: python FILE TABLE.npz SETS.json NUMBER OUT.npz     (NUMBER = "best": the set of least cost)"""

import json
import sys

import numpy as np


def cut(table, sets, number, out):
    z = np.load(table)
    d = json.load(open(sets, encoding="utf8"))
    c = min(d, key=lambda s: s["cost"]) if number == "best" else d[int(number)]
    on = np.flatnonzero(np.isin(z["inv"], c["components"]))
    assert len(on) == len(c["components"])
    n = len(z["inv"])
    new = np.full(n + 1, -1)
    new[on], new[n] = np.arange(len(on)), len(on)
    data = {k: z[k] for k in ("chi", "kind", "tr")} | {"q": z["q"][on], "v2": np.array(c["48 pi^2 |v|^2"]), "eaten": z["eaten e pairs"]}
    for k in z.files:
        if k.endswith(" t"):
            o = k[:-2]
            t = new[z[k].astype(int)]
            ok = (t >= 0).all(1)
            data[k], data[o + " e"], data[o + " rows"] = t[ok], z[o + " e"][ok], z[o + " rows"]
            for a in range(len(z[o + " rows"])):
                data[f"{o} {a}"] = z[f"{o} {a}"]
    g = z["gaugino"].astype(int)
    g[:, 2] = new[g[:, 2]]
    data["gaugino"] = g[g[:, 2] >= 0]
    np.savez_compressed(out, **data)
    print(out, c["class"], "seed", c["seed"], "cost", c["cost"], len(on), "vevs", {k: v for k, v in c["parts"].items() if v})


if __name__ == "__main__":
    cut(*sys.argv[1:])

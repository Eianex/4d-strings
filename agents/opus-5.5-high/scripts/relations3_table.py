# ruff: noqa: E501
r"""Table of the screen of the 205 stored A2^3 contents (task relations-3): which condition fails first for each one.

Conditions, in order: every pair from W (none passes); at most two pairs from K; mu from K; none of QQQL, uude, udd, QdL, LHu in W; D = 0 by charges with every charge broken; as many free directions as F equations;
D = 0 with every hidden generator; the forces with free pair masses above 0.01 and above 1e-4 string units (one loop, least error of 1/alpha).
Run: python FILE CACHE.jsonl FOUND.jsonl FORCES.json HIDDEN.jsonl OUT.json
"""

import json
import sys
from collections import Counter, defaultdict

import numpy as np


def main(cache, found, forces, hidden, out):
    cs = {r["key"]: r for r in map(json.loads, open(cache))}
    fo = {(z["key"], json.dumps(z["from K"], sort_keys=True)): z for z in json.load(open(forces))}
    hi = {r["key"]: r for r in map(json.loads, open(hidden))}
    rows, stop = [], Counter()
    for f in map(json.loads, open(found)):
        q = np.array(cs[f["key"]]["q"], float)
        tab = [(json.loads(k), mu, op, d) for k, mu, op, d, _ in f["table"]]
        best = defaultdict(lambda: -99)
        for x in f["found"]:
            if x["D"] == "every charge broken" and x["mu from K"]:
                k = json.dumps(x["from K"], sort_keys=True)
                best[k] = max(best[k], len(x["vevs"]) - int(np.linalg.matrix_rank(q[x["vevs"]])) - len(x["class t"]))
        full = {json.dumps(k, sort_keys=True) for k in (z["from K"] for z in hi.get(f["key"], {"kept": []})["kept"] if z["D"] == "every charge broken" and z["free"] >= len(z["class t"]))}
        a = [z for z in tab if z[1] == "mu K"]
        b = [z for z in a if not z[2]]
        word = ("no class solution with two pairs from K" if not tab else "mu always in W" if not a else "a dangerous operator in W" if not b else "D = 0 by charges" if not best else
                "more F equations than directions" if max(best.values()) < 0 else "D = 0 with hidden steps" if not full else "passes")
        stop[word] += 1
        rows.append({"key": f["key"], "list": f["list"], "stops at": word, "patterns": {k: {"free - F": v, "D with hidden steps": k in full if v >= 0 else None, "miss above 0.01, 1e-4": [fo[f["key"], k]["miss above 0.01"][0], fo[f["key"], k]["miss above 1e-4"][0]] if (f["key"], k) in fo else None} for k, v in sorted(best.items(), key=lambda z: -z[1])}})
    rows.sort(key=lambda z: (z["stops at"] != "passes", -max([v["free - F"] for v in z["patterns"].values()], default=-99)))
    json.dump({"contents": len(rows), "stop": dict(stop), "rows": rows}, open(out, "w"), indent=0)
    print(dict(stop))
    for z in rows:
        if z["stops at"] == "passes":
            print(z["key"], {k: v for k, v in z["patterns"].items() if v["D with hidden steps"]})


if __name__ == "__main__":
    main(*sys.argv[1:])

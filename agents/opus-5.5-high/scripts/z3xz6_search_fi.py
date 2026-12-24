"""Filter 3 of task z3xz6-search: the hits of z3xz6_search_y.py are rebuilt with the other program
(z3xz6_check_spectrum.py), which gives their (torsion, lift) labels, and the Fayet-Iliopoulos
term is
tested with exact fractions (z3xz6_sib_flat.py) for every hypercharge with k_Y = 10/3.
Output lines have the format of z3xz6_rank.py plus the result of the test.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE HITS.jsonl OUT.jsonl
"""

import json
import sys
import time
from collections import Counter

import numpy as np
import z3xz6_search_y as sy
import z3xz6_sib_flat as sf
import z3xz6_sib_spectra as sp


def find(r):
    """(torsion, lift, record) of the variant with the fingerprint of the index."""
    got = []
    for lift in range(3):
        for t in range(3):
            d = sp.record(sp.model(r, t, lift))
            if not d["vectors"]:
                continue
            x = sf.Exact(d)
            if d["N"] == 1 and sy.fingerprint(x) == r["fp"]:
                got.append((t, lift, d, x))
                return got[0]
    return None


def main(hits, out):
    stat, t0 = Counter(), time.time()
    for k, line in enumerate(open(hits, encoding="utf8")):
        r = json.loads(line)
        if not any(y["free"] or abs(y["kY"] - 10 / 3) < 1e-4 for y in r["Y"]):
            stat["k_Y < 10/3 only"] += 1
            continue
        g = find(r)
        if g is None:
            stat["NOT FOUND by the second program"] += 1
            print("not found", r["case"], r["class"], r["lift"], r["kappa"], flush=True)
            continue
        t, lift, d, x = g
        stat["spectra equal in both programs"] += 1
        co = [np.array(c) for c in r["co"]]
        pts = []
        for s in r["Y"]:
            y, dirs = np.array(s["y"]), np.array(s["dirs"]).reshape(-1, 18)
            if len(dirs):
                pts += sf.vertices(x, y, dirs, np.abs(x.q @ np.column_stack(co)).max(1) < 1e-5)
            else:
                pts.append(y)
        seen = set()
        for y in pts:
            key = tuple(np.round(y * 1e4 + 0.123).astype(int))
            if key in seen or abs(2 * y @ y - 10 / 3) > 1e-4:
                continue
            seen.add(key)
            res = sf.test(x, y, co)
            stat[res["result"]] += 1
            row = {
                "name": f"{r['case']}c{r['class']}t{t}l{lift}h{k}y{len(seen)}",
                "case": r["case"],
                "class": r["class"],
                "torsion": t,
                "lift": lift,
                "index lift, kappa": [r["lift"], r["kappa"]],
                "group": r["group"],
                "frame": r["frame"],
                "fp": r["fp"],
                "216 h": r["216 h"],
                "216 s": r["216 s"],
                "co": r["co"],
                "neutral vectors": d["neutral vectors"],
                "neutral matter": d["neutral matter"],
                "vectors": len(d["vectors"]),
                "unit": res.get("charge unit"),
                "Y": res.get("Y", y.tolist()),
                "FI": {a: b for a, b in res.items() if a not in ("Y", "charge unit")},
            }
            with open(out, "a", encoding="utf8") as f:
                f.write(json.dumps(row) + "\n")
            print(
                row["name"],
                row["group"],
                row["unit"],
                "neutral vectors",
                row["neutral vectors"],
                {a: b for a, b in row["FI"].items() if a != "farkas"},
                flush=True,
            )
    print(dict(stat), round(time.time() - t0), "s")


if __name__ == "__main__":
    main(*sys.argv[1:])

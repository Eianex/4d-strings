# ruff: noqa: E501
"""The ceiling of every parity class that survives parity_ceiling_close.py scan and keeps a cubic top (parity-ceiling, second part).

One line per content. For each class, all even fields on: extra pairs without mass and the rank of up (with the H_u of the cubic top), down and leptons with at most 6 vevs, with at most
8 where no class passes with 6; least order of mu for that H_u; degree of W from which no rational weight forces W = 0. Bounds valid for every vacuum with that parity.
At most MOST classes for each content, evenly spread; `ranks` and `pairs` of a class not run to eight vevs are those of six.
Run: python FILE TMP SCAN.jsonl OUT.jsonl KEY [MOST]
"""

import contextlib
import io
import json
import sys
import time
from pathlib import Path

import a2cubed_check_models as cm
import a2cubed_rank_fields as rf
import lean_m11_parity as lp
import parity_ceiling_close as pc


def short(r):
    t = max(r["tops"], key=lambda t: (sum(t[k]["light rank"] for k in ("up", "down (any H_d)", "lepton (any H_d)")), t["mu of this H_u, least order"] or 99))
    miss = {k: v["without mass"] for k, v in r["masses"].items() if v["without mass"]}
    return {"vevs up to": r["vevs up to"], "pairs without mass": miss, "last mass": max((v["orders"][-1] for v in r["masses"].values() if v["orders"]), default=0),
            "best top": t["Q, u, H_u"], "ranks": [t[k]["light rank"] for k in ("up", "down (any H_d)", "lepton (any H_d)")], "mu from": t["mu of this H_u, least order"],
            "mu from, latest of all tops": max((x["mu of this H_u, least order"] or 99) for x in r["tops"])}  # fmt: skip


def main(tmp, scan, out, key, most="8"):
    t0 = time.time()
    row = next(r for r in map(json.loads, Path(scan).read_text(encoding="utf8").splitlines()) if r["key"] == key)
    cl = [c for c in row["classes"] if c.get("verdict") == "D = 0" and c["cubic tops"] and min(c["vectors"][1:]) == c["vectors"][0]]
    if not cl:
        return
    total, n = len(cl), int(most)
    cl = [cl[i] for i in sorted({round(k * (total - 1) / max(1, n - 1)) for k in range(n)})] if total > n else cl  # evenly spread, no choice by result
    pc.defs(tmp, key)
    work = Path(tmp + ".classes")
    work.write_text(json.dumps({"key": key, "classes": [{"class": c["class"], "chi": c["chi"], "invariant charged": c["even fields"], "characters": c["characters"]} for c in cl]}), encoding="utf8")

    def run(k, deg, which):
        rf.FULL, rf.EVEN, rf.ODD = rf.sums()  # the tables of a longer run do not fit the next model
        with contextlib.redirect_stdout(io.StringIO()):
            lp.orders(tmp, work, k, deg, ",".join(map(str, which)))
        return json.loads(work.read_text(encoding="utf8"))["classes"]

    got = run(6, 6, range(len(cl)))
    res = [{k: c[k] for k in ("class", "characters", "invariant charged")} | short(c["result"]) | {"no weight from degree": next((int(d) for d, v in c["result"]["F: weight"].items() if v["terms on"] and not v["weight exists"]), None)} for c in got]
    again = [i for i, r in enumerate(res) if r["pairs without mass"] or min(r["ranks"]) < 3 or r["mu from"] is None]
    again = again[:4] if len(again) == len(res) else []  # eight vevs only if no class passes with six, and four classes at most
    if again:
        for i, c in enumerate(run(8, 0, again)):
            if i in again:
                res[i] |= short(c["result"])
    with open(out, "a", encoding="utf8") as fo:
        fo.write(json.dumps({"key": key, "classes that qualify": total, "classes": res}) + "\n")
    good = [r for r in res if not r["pairs without mass"] and min(r["ranks"]) == 3]
    print(key, "classes", len(res), "of", total, "all pairs and ranks 3, 3, 3:", len(good), "latest mu among them", max((r["mu from"] or 99 for r in good), default=None), f"{time.time() - t0:.0f} s {cm.memory():.0f} MB", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])

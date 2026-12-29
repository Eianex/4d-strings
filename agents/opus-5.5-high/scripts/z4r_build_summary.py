# ruff: noqa: E501, E741
r"""Collects the class tests of z4r_build_classes.py and adds where the quark doublets come from (planes of the untwisted sector, twisted sectors)  (task z4r-build)

Run: python FILE OUT.json CLASSES.json ...
"""
import json
import sys
from collections import Counter

import z4r_build_phases as zp


def origin(fl):
    """{'Q': {place: net copies}} for Q, u, d, e, L-type and H_u-type doublets; place = plane 1, 2, 3 of the untwisted sector or T1..T5."""
    out = {}
    for n, k in (("Q", (0, 1, -1, 1)), ("u", (0, -1, 0, -4)), ("e", (0, 0, 0, 6)), ("d", (0, -1, 0, 2)), ("L or H_d", (0, 0, -1, -3)), ("H_u", (0, 0, -1, 3))):
        c = Counter()
        for f in fl.f:
            if f.lab in (k, (k[0], -k[1], k[2], -k[3])):
                r = tuple(int(t) for t in f.r)
                c[f"plane {r.index(6) + 1}" if f.n[0] == 0 else f"T{f.n[0]}"] += 1 if f.lab == k else -1 if n not in ("L or H_d", "H_u") else 0
        out[n] = dict(c)
    return out


def main(path, *src):
    zp.lats()
    rows, seen = [], {}
    for p in src:
        for r in json.load(open(p)):
            key = (r["case"], r["algebra"], tuple(r["levels"]), r["kY"], tuple(r["h"]), tuple(round(y, 5) for y in r["Y"]))
            n = str(r["half turns"])
            state = "tested" if r["tests"] else "half turn moves the frame" if n == "0" else "not decided"
            t = r["tests"][0] if r["tests"] else {}
            fl = zp.load({"case": r["case"], "h": r["h"]}, r["c"], r["w"], r["Y"])
            rec = {"case": r["case"], "144 h": r["h"], "algebra": r["algebra"], "levels": r["levels"], "k_Y": r["kY"], "Y": r["Y"], "state": state, "half turn": t.get("kind"),
                   "cubics": sum(x["cubic"] for x in r["tests"]), "violations": sum(x["violations"] for x in r["tests"]), "clean elements": sum(x.get("good") or 0 for x in r["tests"]),
                   "families alike, (d, doublet) pairs left": (t.get("loose") or {}).get("all"), "origin": origin(fl)}
            if key in seen and rows[seen[key]]["state"] != "not decided":
                continue
            if key in seen:
                rows[seen[key]] = rec
            else:
                seen[key] = len(rows)
                rows.append(rec)

    def three(r):
        return r["origin"]["Q"] == {"plane 1": 1, "plane 2": 1, "plane 3": 1}
    out = {"count": dict(Counter(r["state"] for r in rows)), "clean": sum(r["clean elements"] > 0 for r in rows), "cubics": sum(r["cubics"] for r in rows), "violations": sum(r["violations"] for r in rows),
           "Q one per plane": sum(map(three, rows)), "families alike": sum(bool(r["families alike, (d, doublet) pairs left"]) for r in rows), "rows": rows}
    json.dump(out, open(path, "w"), separators=(",", ":"))
    print({k: v for k, v in out.items() if k != "rows"})
    print(Counter(str(sorted(r["origin"]["Q"].items())) for r in rows).most_common(20))
    for r in rows:
        if r["families alike, (d, doublet) pairs left"]:
            print(r["algebra"], r["k_Y"], r["families alike, (d, doublet) pairs left"], r["origin"])


if __name__ == "__main__":
    main(*sys.argv[1:])

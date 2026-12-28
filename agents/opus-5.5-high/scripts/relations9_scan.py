# ruff: noqa: E501, E741
"""Summary of the searches of pointed vacua (task relations-9): lines of relations9_general.py and relations9_vertex.py put in one small table.

Per content (one character): heavy pairs, the best set that STANDS (F solvable for generic coefficients, no neutral product, every charge broken,
all three tested again outside the annealing) with the pairs it leaves without mass, and whether a set with every mass was found and by how much its F fail.
Annealing: a set that is not found is not excluded.
Run: python FILE GENERAL.jsonl[,MORE.jsonl] VERTEX.jsonl      (data/relations9_scan.json)
"""
import json
import sys
from pathlib import Path


def lines(names):
    return [json.loads(l) for n in names.split(",") for l in open(n)]


def main(general, vertex):
    rows = []
    for o in lines(general):
        good = [v for v in o["stand"] if v["F solvable"]]
        best = min(good, key=lambda v: sum(m[3] - m[2] for m in v["masses short"]), default=None)
        e = o["least excess of F, all masses"]
        rows.append({"key": o["key"], "x": o["x"], "light": o["light"], "U(1)s": o["U(1)s"], "hidden nonabelian steps": o["hidden steps"], "heavy pairs": o["heavy pairs"],
                     "best that stands: pairs without mass": best and sum(m[3] - m[2] for m in best["masses short"]), "short (kind, class, massive, needed)": best and best["masses short"],
                     "set": best and best["set"], "every mass found, equations in excess": None if e == 999 else e})
    vert = [{"key": o["key"], "x": o["x"], "light": o["light"], "heavy pairs": o["heavy pairs"],
             "F flat vertex, least pairs without mass": min((u["v"] for u in o["F flat, least missing (all, J)"] if u["u"] == 0), default=None)} for o in lines(vertex)]
    out = {"note": __doc__, "general sets": rows, "independent charges": vert}
    Path(__file__).parents[1].joinpath("data/relations9_scan.json").write_text(json.dumps(out) + "\n")
    s = [r["best that stands: pairs without mass"] for r in rows]
    print(len(rows), "lines,", len({r["key"] for r in rows}), "contents; stand", sum(v is not None for v in s), "zero missing", s.count(0), "| vertices", len(vert), sum(v["F flat vertex, least pairs without mass"] is not None for v in vert))
    for r in sorted(rows, key=lambda r: (r["best that stands: pairs without mass"] is None, r["best that stands: pairs without mass"] or 0)):
        print(r["key"], r["light"], r["heavy pairs"], r["best that stands: pairs without mass"], r["short (kind, class, massive, needed)"], "excess", r["every mass found, equations in excess"])


if __name__ == "__main__":
    main(*sys.argv[1:])

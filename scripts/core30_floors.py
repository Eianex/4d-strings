"""Run the exact k_Y floors of core-30 (R600-) and store the optimal flats.

Usage: python scripts/core30_floors.py [--exact] [--quant none|leptons|all] [--lattice CAP]
       [--points E7,c48,c48:2:6,D4E7E8:2:3:vac,...]
Writes tests/data/core30_floors.json (point, orientation, families, quantisation, floor,
index, flat S as (multiplet, value) pairs, nodes). Runs one point at a time (nice it: E7 with
quantisation takes tens of minutes)."""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

from strings4d import core_thirty as c

OUT = Path(__file__).resolve().parents[1] / "tests" / "data" / "core30_floors.json"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--points", default="E7,c48,su4-Z6I,c52,c33")
    ap.add_argument("--fams", default="1,2,3")
    ap.add_argument("--quant", default="none")
    ap.add_argument("--exact", action="store_true")
    ap.add_argument("--lattice", type=float, default=0,
                    help="quantised floors by lattice enumeration below this cap")
    a = ap.parse_args()
    old = json.loads(OUT.read_text()) if OUT.exists() else []
    res = {(r["point"], r["families"], r["quant"], r["exact_search"]): r for r in old}
    for name in a.points.split(","):
        if name == "E7":
            pt = c.e7_point()
        elif name.startswith("D4E7E8"):     # D4E7E8:colour:weak[:vac]
            parts = name.split(":")
            pt = c.tri_point(vacuum=parts[-1] == "vac", colour=int(parts[1]),
                             weak=(int(parts[2]), 0))
        elif ":" in name:     # other embedding: name:su4 factor:su2_L factor
            nm, f4, f2 = name.split(":")
            pt = c.ct_point(nm, su4=int(f4), su2l=int(f2))
        else:
            pt = c.ct_point(name)
        for p in (pt, c.conjugate(pt)):
            for f in (int(x) for x in a.fams.split(",")):
                for q in a.quant.split(","):
                    qq = None if q == "none" else q
                    t = time.time()
                    if a.lattice and qq:
                        r = c.quant_floor(p, f, qq, cap=a.lattice)
                        r["nodes"] = r["lattice_points"]
                    else:
                        r = c.floor(p, f, qq, exact=a.exact)
                    rec = {"point": p.name, "families": f, "quant": qq,
                           "exact_search": a.exact, "nodes": r["nodes"],
                           "seconds": round(time.time() - t, 1),
                           "floor": None if r.get("exact") is None else str(r["exact"]),
                           "index": r.get("index"), "attained": r.get("attained"),
                           "S": None if r["S"] is None else [[i, str(y)] for i, y in r["S"]]}
                    if a.lattice and qq:
                        rec["cap"] = a.lattice
                    print(json.dumps(rec), flush=True)
                    res[(p.name, f, qq, a.exact)] = rec
                    OUT.write_text(json.dumps(list(res.values()), indent=1) + "\n")


if __name__ == "__main__":
    main()

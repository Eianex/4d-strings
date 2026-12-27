"""Test 5 and final table of local-larger-groups: one-loop forces with the programs and limits of
z3xz6_sib_forces.py (three free masses at most), on the content left after the breaking.
Also the count of free masses below M_s in all: tuned types plus types forced to be light.
Run: PYTHONPATH=CHECK_SCRIPTS python FILE DEEP,DEEP POINT,POINT OUT
"""

import json
import sys
from fractions import Fraction as Fr

import z3xz6_sib_forces as sf


def main(deep, point, out):
    pts = {}
    for p in filter(None, point.split(",")):
        for t in open(p, encoding="utf8"):
            r = json.loads(t)
            pts[r["row"], *r["model"][1:]] = r
    rows = []
    for p in deep.split(","):
        for t in open(p, encoding="utf8"):
            r = json.loads(t)
            if "error" in r:
                print(r)
                continue
            g, why = pts.get((r["row"], *r["model"][1:]), {}), None
            r["kY"] = float(Fr(r["kY"]).limit_denominator(36))
            if r["D-flat"] == "yes":
                r["vacuum"] = "root-free set"
            if (
                g.get("general point")
                and g["at the least"]["of it with SM charge (8 = gluons and W)"] == 8
            ):
                c = g["general point"]
                if r["D-flat"] != "yes" or len(c["fractional without full rank"]) < len(
                    r["fractional without full rank"]
                ):
                    r |= {k: c[k] for k in ("ranks", "top", "fractional without full rank")}
                    r["vacuum"] = "general point"
            if "vacuum" not in r:
                why = "2: " + (
                    "|D|^2 > 0" if g.get("least |D|^2/2", [0])[0] > 1e-9 else "undecided"
                )
            if g.get("at the least") and r.get("vacuum") == "general point":
                r["stabiliser"] = g["at the least"]
            if why is None and r["fractional without full rank"]:
                why = "3: no full rank for " + ", ".join(r["fractional without full rank"])
            if why is None and not any(int(k) <= 1 for k in r["top"]["entries by k"]):
                why = "4: no top"
            if why is None:
                r["forces"] = f = sf.forces(r)
                if "least tuned" not in f:
                    why = f"5: miss {f['tuned'][3]['miss']} with 3 tuned masses"
                else:
                    r["free masses"] = f["least tuned"] + len(f["light"])
            r["fails"] = why
            rows.append(r)
            f = r.get("forces", {})
            print(r["row"], r["model"], round(r["kY"], 3), r.get("vacuum"), "extras", r["extras"],
                  "| fails", why, "| light", f.get("light"), "| tuned", f.get("least tuned"),
                  "| top", r.get("top", {}).get("entries by k"),
                  [(n, v["miss"], v["1/alpha_st"], v["masses GeV"],
                    v["subsets within 0.5"], v["of"])
                   for n, v in f.get("tuned", {}).items()][-1:], flush=True)  # fmt: skip
    with open(out, "w", encoding="utf8", newline="\n") as h:
        for r in rows:
            h.write(json.dumps(r) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])

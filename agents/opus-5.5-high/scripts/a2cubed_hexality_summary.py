# ruff: noqa: E501
"""One line per content from the files of a2cubed_hexality_scan.py, _more.py (steps 124) and (step 3) (task hexality).

"flat" = D = 0 with the Fayet-Iliopoulos term and every U(1) but hypercharge broken: Cartan generators only, so "flat" is necessary and
"not flat" is a proof. Run: python FILE SCAN.jsonl CLASSES.jsonl LIFTS.jsonl|- OUT.json
"""

import json
import sys
from collections import Counter

FLAT, POSS = "D = 0, only the Standard Model (Cartan)", "D = 0 possible"
SHORT = {"matter parity": "Z2 matter parity", "order 3, baryon triality": "Z3 baryon triality", "order 3, B + L - 2Y": "Z3 B + L - 2Y",
         "order 3, lepton triality": "Z3 lepton triality", "order 3, R3 (udd forbidden, QQQL allowed)": "Z3 R3"}


def read(path):
    return {json.loads(x)["row"]: json.loads(x) for x in open(path, encoding="utf8")}


def main(scan, classes, lifts, out):
    a, b, c = read(scan), read(classes), {} if lifts == "-" else read(lifts)
    rows, why = {}, Counter()
    for r in sorted(a):
        cl = b[r]["family-independent symmetries that allow every extra mass"]
        z = {v: {"exists": cl[k]["characters"], "flat": cl[k][FLAT]} for k, v in SHORT.items() if k in cl}
        h = a[r]["hexality"]
        assert not any(f["D"] == "possible" and f["U1 left"] == 0 for k in ("hexality", "R") for f in a[r][k]["found"])
        assert b[r]["without proof"] == 0 and not (r in c and c[r]["products of lifts"]["best"])
        par, bt = z.get("Z2 matter parity"), z.get("Z3 baryon triality")
        reason = ("charges: neither matter parity nor baryon triality" if not par and not bt else "charges: no baryon triality" if not bt else "charges: no matter parity" if not par else
                  "charges: both exist, no product leaves three equal families and every extra mass" if not h["good charges"] else "D = 0: a U(1) felt by the families stays unbroken")
        why[reason] += 1
        rows[r] = {"hexality": False, "reason": reason, "order-6 R symmetry": False, "Standard Model a factor": a[r]["factor"], "symmetries": z}
    d = {"meaning": "exists: number of characters (up to conjugation) with three equal families and every extra mass allowed; flat: those with D = 0 and all other U(1) broken "
                    "(Cartan only; roots and one component per hidden multiplet not checked)", "reasons": dict(why), "rows": rows}
    with open(out, "w", encoding="utf8", newline="\n") as h:
        h.write(json.dumps(d, indent=1) + "\n")
    print(json.dumps(d["reasons"], indent=1))
    for r in ("Z2 matter parity", "Z3 baryon triality", "Z3 B + L - 2Y", "Z3 lepton triality", "Z3 R3"):
        print(r, "exists:", len([k for k, v in rows.items() if r in v["symmetries"]]), "flat:", [k for k, v in rows.items() if v["symmetries"].get(r, {"flat": 0})["flat"]])


if __name__ == "__main__":
    main(*sys.argv[1:])

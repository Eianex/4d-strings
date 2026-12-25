# ruff: noqa: E501
"""Ranked list of the distinct contents tested by a2cubed_wide_filters.py (task a2cubed-wide).

Two models are one content when the extra pairs, the gauge group with levels, the numbers of singlets and components, the cubic
top and every hidden group with its b agree. This is a label: two models with one label may still differ in finer couplings.
Order fixed in the report before computing: F3 + F4 + F5 passed, clean hidden groups (at most 2), P; then the key.
force sum: sum over the extra pairs with weights (2, 3, -3) for (colour, weak, Y); rule of a2cubed-rank (712eb02b): with levels
(2, 2, 10/3) at one loop, unequal masses of the pairs can only help if some type has a positive weight.
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE OUT.json FILTERED.jsonl ...
"""

import json
import sys
from fractions import Fraction as Fr
from pathlib import Path

import a2cubed_lattices as al

DIM = {0: 1, 1: 2, 2: 3, 3: 4}


def weight(k):
    """2 b3 + 3 b2 - 3 bY of one pair (of one real multiplet if k is its own conjugate), as 2 T."""
    a, b, t, y = k
    d3 = (a + 1) * (b + 1) * (a + b + 2) // 2
    t3 = Fr(d3 * (a * a + b * b + a * b + 3 * a + 3 * b), 24)
    t2 = Fr(t * (t + 1) * (t + 2), 12)
    n = 1 if (b, a, t, -y) == k else 2
    return n * (2 * t3 * (t + 1) + 3 * t2 * d3 - 3 * Fr(y * y, 36) * d3 * (t + 1))


def label(r):
    return json.dumps([r["case"], r["extra pairs"], r["definition"]["group"], r["rank"], r["chiral multiplet components"],
                       r["Standard Model singlet charges"], r["roots with SM charge beyond the SM"], r["F4"],
                       sorted(json.dumps(x, sort_keys=True) for x in ({k: g[k] for k in ("factor (rank, roots, level)", "b all", "b best", "passes")} for g in r["F5"]))],
                      sort_keys=True)  # fmt: skip


def main(out, *files):
    rows = [json.loads(x) for f in files for x in open(f, encoding="utf8")]
    lost = [r["key"] for r in rows if not r["reproduced"]]
    rows = [r for r in rows if r["reproduced"]]
    lost = sorted(set(lost) - {r["key"] for r in rows})
    for r in rows:
        f = [r["P"] <= 18, *(bool(r[k + " passes"]) for k in ("F3", "F4", "F5"))]
        r["f"] = f
        r["score"] = (not f[0], -sum(f[1:]), -r["clean hidden groups"], r["P"], r["key"])
    seen, res = {}, []
    for r in sorted(rows, key=lambda r: r["score"]):
        k = label(r)
        if k in seen:
            seen[k]["models with this label"] += 1
            continue
        d = r["definition"]
        kinds = {eval(x): n for x, n in r["extra pairs"].items()}  # tuples written by the filter script
        w = {k: weight(k) for k in kinds}
        seen[k] = e = {
            "rank": len(res) + 1, "key": r["key"], "P": r["P"], "passes [P<=18, F3, F4, F5]": r["f"],
            "clean hidden groups": r["clean hidden groups"], "extra pairs (l1, l2, 2T, 6Y)": r["extra pairs"],
            "gauge group [roots/level/short roots]": d["group"], "total rank": r["rank"],
            "SM a separate factor": r["roots with SM charge beyond the SM"] == 0,
            "roots with SM charge beyond the SM": r["roots with SM charge beyond the SM"],
            "force sum": {str(k): str(v) for k, v in w.items()},
            "force rule leaves it open": any(v > 0 for v in w.values()),
            "cubic top by charges": r["F4"], "D-flat (F3)": r["F3"], "hidden groups (F5)": r["F5"], "two together": r.get("two together", []),
            "models with this label": 1,
            "case": str(r["case"]), "432 h": d["h"], "432 s": d["s"], "kappa": d["kappa"],
            "engine (order of planes, torsion)": [r["order"], r["torsion"]], "432 frame a, b, w, F": d["frame"],
        }  # fmt: skip
        res.append(e)
    lats = list(al.cases().values())
    cases = {}
    for c in sorted({e["case"] for e in res}, key=int):
        x = lats[int(c)]
        cases[c] = {"blocks": x.kinds, "code": x.code.tolist(), "perm": list(map(int, x.perm)), "sign": list(map(int, x.sign))}
    doc = {
        "conventions": "as agents/opus-5.5-high/data/a2cubed_definitions.json: simple-root coordinates of the blocks, integers over 432; "
        "engine labels are those of a2cubed_check_models.models (order, torsion, lift 0). Status: numerical.",
        "coverage": "models with lower bound of P <= 18 found by a2cubed_wide_index.cs in the cases listed; samples, except where the report says complete",
        "not reproduced by the second engine, left out": lost, "cases": cases, "models": res,
    }  # fmt: skip
    txt = json.dumps(doc, indent=0)
    Path(out).write_text(txt + "\n", encoding="utf8", newline="\n")
    print(len(rows), "models,", len(res), "labels, P <= 18:", sum(e["P"] <= 18 for e in res), "| all filters:", sum(all(e["passes [P<=18, F3, F4, F5]"]) for e in res),
          "| and force rule open:", sum(all(e["passes [P<=18, F3, F4, F5]"]) and e["force rule leaves it open"] for e in res), "| lost", len(lost), "|", len(txt) // 1000, "kB")  # fmt: skip


if __name__ == "__main__":
    assert [weight(k) for k in ((1, 0, 0, 2), (0, 0, 1, -3), (1, 0, 0, -4), (0, 0, 0, 6), (0, 1, 1, 1), (1, 1, 0, 0), (0, 0, 2, 0), (2, 0, 0, -2))] == [0, 0, -6, -6, 12, 6, 6, 6]
    main(*sys.argv[1:])

# ruff: noqa: E501
"""The 45 new models of task other-torsions ordered by exact properties, and what the torsion changes (whole numbers only; nothing drawn).

Undetermined quantities of a model, before any vacuum is chosen:
  pairs    vector-like pairs whose mass the exact point does not give (cubic W may give some once fields are displaced);
  D-flat   complex dimension of the space of vevs allowed by D = 0 alone: components neutral under the Standard Model minus the dimension of the rest of the gauge group.
           An upper bound of the flat directions with everything broken: F = 0 is not used, because above cubic order it needs unknown coefficients.
Run, in the repository:  python FILE SECTORS.jsonl DEFS.json OUT.json     (reads data/other_torsions_table.json, _spectra.jsonl, _filters.json)
"""

import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / "data"
S = ("Q", "u", "d", "L", "e")


def lines(p):
    return [json.loads(x) for x in open(p, encoding="utf8")]


def main(sectors, defs, out):
    tab = json.loads((DATA / "other_torsions_table.json").read_text(encoding="utf8"))
    fil = json.loads((DATA / "other_torsions_filters.json").read_text(encoding="utf8"))
    spec = {r["key"]: r for r in lines(DATA / "other_torsions_spectra.jsonl")}
    sec = {r["key"]: r for r in lines(sectors)}
    torsion = defaultdict(dict)
    for k, r in sec.items():
        torsion[k.rsplit(":", 1)[0]][int(k.rsplit(":", 1)[1])] = r
    torsion = {k: v for k, v in torsion.items() if len(v) == 3}
    print("definitions", len(torsion), "published net three", sum(set(r["net"].values()) in ({3}, {-3}) for r in sec.values() if r["published"]))
    print("fields without charge", Counter(r["fields without any charge"] for r in sec.values()), "N", Counter(r["N"] for r in sec.values()),
          "gauge group dimension equal in the three torsions", sum(len({r["dimension of the gauge group"] for r in v.values()}) == 1 for v in torsion.values()))
    same, total = Counter(), Counter()
    for v in torsion.values():
        for g in {g for r in v.values() for g in r["net by sector"]}:
            total[g] += 1
            same[g] += len({str(sorted(v[t]["net by sector"].get(g, {}).items())) for t in range(3)}) == 1
    print("sectors whose net content does not depend on the torsion:", [g for g in total if same[g] == total[g]], "| others, equal in:", {g: f"{same[g]}/{total[g]}" for g in sorted(total) if same[g] < total[g]})
    print("three-family torsions per definition", Counter(sum(set(r["net"].values()) in ({3}, {-3}) and len(r["net"]) == 5 for r in v.values()) for v in torsion.values()))
    for case in sorted({r["case"] for r in sec.values()}, key=int):
        ks = [k for k, v in torsion.items() if v[0]["case"] == case]
        print("  case", case, "definitions", len(ks), "other torsions with three", sum(k == s.rsplit(":", 1)[0] and spec[s]["three"] for k in ks for s in spec), flush=True)
    case_of = {m["key"]: str(m["case"]) for m in json.loads(Path(defs).read_text(encoding="utf8"))["models"]}
    old = json.loads((DATA / "a2cubed_filters_all.json").read_text(encoding="utf8")) | json.loads((DATA / "wide2_filters.json").read_text(encoding="utf8"))
    ref = {}
    for r in sec.values():
        k = r["key"].split(":")[0]
        if r["published"] and k in old:
            free = r["components neutral under the Standard Model"] - (r["dimension of the gauge group"] - 12)
            ref[k] = [old[k]["Standard Model a factor"], old[k]["forces"]["P"] + free]
    clean = sorted(v[1] for v in ref.values() if v[0])
    print("published torsions, Standard Model a factor:", len(clean), "undetermined from", clean[0], "to", clean[-1], "median", clean[len(clean) // 2], "| M1 551D40AD725A", ref.get("551D40AD725A"), "M2 0D0A9B9832EE", ref.get("0D0A9B9832EE"), "28", ref.get("28"), "M4", ref.get("C14C91A0588D"))
    rows = []
    for z in tab:
        if z["equal to"]:
            continue
        k, f = z["key"], fil[z["key"]]
        rep = spec[k]["report"]
        s = sec.get(k) or {}
        dim = sum(rep["vectors by sector"].values())
        neutral = spec[k]["content"]["(0, 0, 0, 0)"]
        sym = [n for n, x in f["symmetries"].items() if any(q.startswith("D = 0") and ", top" in q for q in x)]
        rows.append({"key": k, "case": case_of[k.split(":")[0]], "|t|^2": rep["anomalies"]["|t|^2"], "k_Y / k_2": round(rep["levels"][2] / rep["levels"][1], 4), "Standard Model a factor": z["Standard Model a factor"],
                     "roots with Standard Model charge besides its own": rep["roots with some Standard Model charge"] - 8, "gauge dimension": dim, "rank": rep["rank"], "pairs": z["pairs"], "neutral components": neutral, "D-flat": neutral - (dim - 12),
                     "undetermined": z["pairs"] + neutral - (dim - 12), "y_t / g": z["y_t / g"], "exact symmetry with D = 0 and top": sym, "net by sector of Q": {g: n["Q"] for g, n in s["net by sector"].items() if "Q" in n} if s else None})
    rows.sort(key=lambda r: (r["|t|^2"] > 0, not r["Standard Model a factor"], not (r["y_t / g"] and r["exact symmetry with D = 0 and top"]), r["undetermined"], r["key"]))
    for r in rows:
        print(*(v for v in r.values()), sep=" | ")
    Path(out).write_text("[\n" + ",\n".join(json.dumps(r) for r in rows) + "\n]\n", encoding="utf8")


if __name__ == "__main__":
    main(*sys.argv[1:])

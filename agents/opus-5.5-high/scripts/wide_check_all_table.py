# ruff: noqa: E501
r"""wide-check-all: final table (one entry per content), points and counts from the raw records.

Run: python FILE ALL.jsonl TWO.jsonl DEFINITION.json WIDE.json WIDE2.json FILTERS_ALL.json OUT_TABLE.json OUT_POINTS.json
"""

import json
import sys
from collections import Counter
from pathlib import Path

ROLE = {"Q": (0, 1, 1, 1), "u": (1, 0, 0, -4), "H": (0, 0, 1, 3)}


def main(raw, two, defs, wide, wide2, filt, out, pts):
    rd = lambda p: json.loads(Path(p).read_text(encoding="utf8"))  # noqa: E731
    lines = lambda p: [json.loads(x) for x in Path(p).read_text(encoding="utf8").splitlines()]  # noqa: E731
    W, W2, F = {m["key"]: m for m in rd(wide)["models"]}, {m["key"]: m for m in rd(wide2)["models"]}, rd(filt)
    dfn, step4 = {m["key"]: m for m in rd(defs)["models"]}, {r["key"]: r for r in lines(two)}
    table, points, cnt = [], {}, Counter()
    for r in lines(raw):
        k, p, c = r["key"], r["published point"], r["cubic Q u H_u"]
        old = r["list"] == "a2cubed_wide.json"
        exact, charges = c["coupled H_u (theta, phi sector; rank; entries)"], c["without right-momentum rules"]
        lab = [tuple(x) for x in r["group"]["their labels"]]
        gau = [lab.count(t) + lab.count((t[1], t[0], t[2], -t[3])) for t in ROLE.values()]
        rep = {x: v for x, v in r["replacement"].items() if x != "point"}
        pt = r["replacement"].get("point")
        if k in step4:
            rep = {x: v for x, v in step4[k].items() if x not in ("key", "point", "Tr q . Tr q")}
            pt = step4[k].get("point")
        if rep["result"] == "not needed":
            pt = "the published point"
        else:
            points[k] = {"how": rep["result"], "vevs": pt}
        bad_root = not p["a choice of fields with every root part of D zero exists"]
        diff = min(r["differences by my (order:torsion)"].values())
        ok = diff == 0 and all(r["own tests"].values()) and all(v for x, v in r["as published"].items() if x not in ("cubic", "Q, u, H_u")) and dfn[k]["all pass"]
        note = []
        if old:
            q = W[k]["cubic top by charges"]
            if q["Q, u, H_u"] != c["numbers Q, u, H_u"]:
                assert [x - y for x, y in zip(q["Q, u, H_u"], c["numbers Q, u, H_u"], strict=True)] == [g // 2 for g in gau], k
                note.append("published number of H_u counts a gaugino")
            assert sorted(q["coupled H_u (sector, rank, entries)"]) == charges, k
        else:
            assert {x: v for x, v in W2[k]["H_u by rank"].items() if x != "0"} == {x: v for x, v in Counter(str(z[1]) for z in charges).items()}, k
        ranks = lambda t: sorted((z[1] for z in t), reverse=True)  # noqa: E731
        if ranks(exact) != ranks(charges):
            note.append("right momentum forbids published cubic couplings")
        one = sum(z[1] == 1 for z in exact)
        if not one:
            note.append("no H_u of cubic rank 1")
        e = {"key": k, "list": r["list"], "case": r["case"], "spectrum": "holds" if ok else "FALLS", "states": r["states"], "states that differ": diff, "differences by my (order:torsion)": r["differences by my (order:torsion)"],
             "own tests": r["own tests"], "definition conditions (exact, no engine)": dfn[k]["all pass"], "group": r["group"]["factors"], "rank": r["group"]["rank"], "levels": r["group"]["levels (colour, weak, Y)"], "SM a separate factor": r["group"]["SM a separate factor"],
             "extra roots with SM charge": r["group"]["roots with SM charge beyond the SM"], "extra pairs": r["matter"]["extra pairs"], "numbers Q, u, H_u": c["numbers Q, u, H_u"], "coupled H_u [sector, rank, entries], all rules": exact, "same, charges and H-momentum only (as published)": charges,
             "published point": {"vevs": p["vevs"], "Cartan D = 0": p["Cartan: sum |v|^2 q + Tr q = 0, exact"], "hidden root D = 0": not bad_root, "failing root cannot be cancelled by phases": (p.get("root parts") or {}).get("a root with a sum that no phases cancel"), "left (Cartan, roots), by weights": [p["Cartan left"], p["roots left"]], "good: every D = 0 and only the SM left": rep["result"] == "not needed"},
             "point with D = 0 for every generator and only the SM left": rep, "notes": note}
        if old:
            f = F[k]
            e["a2cubed-filters-91"] = {"H_u of rank 1": f["yukawas"]["H_u of rank 1"], "symmetries with D = 0": sorted(x for x, v in f["symmetries"].items() if "D = 0" in v)}
            cnt["filters: same number of rank-1 H_u"] += f["yukawas"]["H_u of rank 1"] == one
            if f["yukawas"]["H_u of rank 1"] != one:
                print("differs from filters", k, f["yukawas"]["H_u of rank 1"], one, exact)
            if e["a2cubed-filters-91"]["symmetries with D = 0"]:
                cnt["filters flat, mine " + rep["result"]] += 1
        table.append(e)
        t = "85 " if old else "25 "
        for x in ("spectrum " + e["spectrum"], "SM separate" if e["SM a separate factor"] else "SM not separate", "point: " + rep["result"], "published point: root D " + ("fails" if bad_root else "zero"), *("note: " + n for n in note)):
            cnt[t + x] += 1
        assert p["Cartan: sum |v|^2 q + Tr q = 0, exact"]
    doc = {"note": "Second engine (lr_check_engine.py) against the author's (a2cubed_check_engine.py), published torsion only. Not vacua: F = 0 not looked at. Points are in wide_check_all_points.json.", "counts": dict(sorted(cnt.items())), "contents": table}
    Path(out).write_text(json.dumps(doc, separators=(",", ":")).replace('{"key"', '\n{"key"') + "\n", encoding="utf8", newline="\n")
    head = {"note": "D = 0 for all generators (Fayet-Iliopoulos term with sum |v|^2 q = -Tr q, repository sign), only SU(3) x SU(2) x U(1)_Y left. Charges over 432, simple-root coordinates of the blocks. Step 1: one component per multiplet. Step 4: several components, no two joined by a root. Contents whose published F3 point is already good are not repeated.", "points": points}
    Path(pts).write_text(json.dumps(head, separators=(",", ":")).replace('"how"', '\n"how"') + "\n", encoding="utf8", newline="\n")
    for x in doc["counts"].items():
        print(*x)
    for n in ("no H_u of cubic rank 1", "right momentum forbids published cubic couplings", "published number of H_u counts a gaugino"):
        print(n, [e["key"] for e in table if n in e["notes"]])


if __name__ == "__main__":
    main(*sys.argv[1:])

# ruff: noqa: E501
"""Published list of wide-2: the models that pass F1 to F5 with their definitions, and the V list. Run: python FILE OUT.json KNOWN.json [-EARLIER.json...] FILTERED.jsonl...      -EARLIER.json: a published list, its models are left out
"""

import json
import sys

DEF = {
    "h, s": "shift of nu and of omega on the left lattice L, times 432, in the coordinates of a2cubed_check_left.Left (as in data/a2cubed_wide.json)",
    "frame": "a, b (simple roots of the colour SU(3)), w (root of SU(2)), F with 6Y = 6 F.q - 4 a.q - 2 b.q - 3 w.q for a left momentum q; times 432",
    "order, torsion": "arguments of a2cubed_check_engine.Model through a2cubed_wide_filters.Study",
    "P": "extra vector-like pairs left after the Standard Model is alone: pairs of the spectrum, without one Higgs pair, minus those eaten by the extra vectors",
    "pairs left": "Dynkin labels of SU(3), of SU(2), 6Y : number",
    "m": "least number of chosen masses (wide2_force.py): a lower bound, not a solution found",
    "kind": "S: the Standard Model is a separate factor; G: inside a larger group that a D-flat set of vevs breaks to it; V: G with a vector of the charges of e, u or (3, 2, 5/6)",
    "H_u by rank": "cubic Q u H_u by state of H_u: sectors, charges, H-momentum and right momentum (the last one added after 875d2707)",
    "exact flat set": "|v|^2 of the hidden singlets, D = 0 of the Cartan part only; for all hidden generators see wide_check_all_points.json (local-wide-check-all) or wide2-filters",
    "clean": "non-abelian hidden factors that the flat set leaves and that can condense, as F5 of a2cubed_wide_filters.py",
}


def main(out, known, *files):
    rows, seen, tested = [], set(), 0
    for f in [f[1:] for f in files if f[0] == "-"]:
        seen |= {m["key"] for m in json.load(open(f, encoding="utf8"))["models"]}
    for f in [f for f in files if f[0] != "-"]:
        for x in open(f, encoding="utf8"):
            r = json.loads(x)
            tested += 1
            if r["key"] in seen or r.get("passes") != [True] * 4:
                continue
            seen.add(r["key"])
            d = r["definition"]
            rows.append({"key": r["key"], "case": r["case"], "kind": "S" if r["separate"] else "V" if r["V"] else "G", "P": r["P left"], "m": r["m"], "clean": r["clean hidden groups"], "pairs left": r["pairs left"],
                         "extra vectors": r["extra vectors"], "helpers": r["helper"], "H_u by rank": r["F4"]["H_u by rank"], "gauge group": d["group"], "432 h": d["h"], "432 s": d["s"], "432 frame a, b, w, F": d["frame"], "order": r["order"], "torsion": r["torsion"], "exact flat set": r["F3"].get("exact point")})  # fmt: skip
    old = [(r["P left"], r["m"]) for r in json.load(open(known, encoding="utf8")) if r.get("m") is not None and r["cubic top with right momentum"]]
    for r in rows:
        r["better than the 91"] = not any(p <= r["P"] and m <= r["m"] for p, m in old)
    rows.sort(key=lambda r: (r["kind"] == "V", r["m"] if r["kind"] != "V" else 0, r["P"], r["kind"], -r["clean"], r["key"]))
    note = "Starting points, not vacua: F = 0, the proton and the size of the couplings are not tested."
    with open(out, "w", encoding="utf8", newline="\n") as f:
        head = json.dumps({"note": note, "definitions": DEF, "models tested exactly": tested}, indent=1)
        f.write(head[:-2] + ',\n "models": [\n  ' + ",\n  ".join(json.dumps(r) for r in rows) + "\n ]\n}\n")
    for r in rows:
        print(r["key"], r["case"], r["kind"], r["P"], r["m"], r["clean"], "+" if r["better than the 91"] else " ", r["pairs left"], "|", r["extra vectors"], "|", r["H_u by rank"])
    print(len(rows), "contents", len({(r["case"], r["pairs left"], r["extra vectors"]) for r in rows}), "tested", tested)


if __name__ == "__main__":
    main(*sys.argv[1:])

"""Count the four threatened derivatives after either single-field change."""

import json
from pathlib import Path

import a2cubed_51_check_rules as rules
import a2cubed_alist_ceiling as ceiling

root = Path(__file__).resolve().parents[1]
ids = json.loads((root / "force_terms.json").read_text())["ids"]
key = "B565D9970A05"
point = json.loads((rules.DATA / "b565_vacua.json").read_text())[
    key + " class 23, seed 1, degree 8"
]
active = [ids[i] for i, z in enumerate(point["v"]) if complex(*z)]
assert rules.RULE_I == "exact" and len(active) == 48
finder = rules.Finder(ceiling.pr.Vac(key).ru, active, 5)
out = {}
for i in [11, 44, 13, 55]:
    for degree in range(3, 12):
        terms = finder.terms([ids[i]], degree - 1)
        for cut in [53, 54]:
            live = [sorted(ids.index(k) for k in row) for row in terms if ids[cut] not in row]
            out.setdefault(str(cut), {}).setdefault(str(i), {})[degree] = live
(root / "source_cuts.json").write_text(json.dumps(out, indent=1) + "\n")

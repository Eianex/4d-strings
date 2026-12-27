"""Enumerate only the F15 equation on the original B565 support."""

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
rows = {}
for degree in range(3, 12):
    terms = finder.terms([ids[15]], degree - 1)
    rows[degree] = [sorted(ids.index(i) for i in t) for t in terms]
    print(degree, len(terms), rows[degree][:2], flush=True)
(root / "force_source.json").write_text(json.dumps(rows, indent=2) + "\n")

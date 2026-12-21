"""R987: recheck of the core-57 SM readings with the basis-free embedding of core-63.

core_fiftyseven.sm_embeddings fixes the sign of the weak root relative to the colour signs and
only flips the overall sign, so it misses the readings with the opposite relative sign of the
weak part of Y (another lattice A4, another hypercharge). This script recomputes every SM
reading of the 138 core-57 models (tests/data/core57_scan.json) and of the 16 three-family
SU(5)_1 near misses plus their 250 completions (tests/data/core57_energy.json) with
core_sixtythree.sm_embeddings_gen. Usage: python scripts/core63_recheck57.py OUTFILE.
Author: opus-5.5-high (2026-12-17), #130.
"""

from __future__ import annotations

import json
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src")]

from strings4d import core_fiftyseven as c57  # noqa: E402
from strings4d import core_sixtythree as c63  # noqa: E402


def readings(rec) -> list[dict]:
    m = c57.model_of(rec)
    T = c57.anomalous_T(m)
    out = []
    for e in c63.sm_embeddings_gen(m):
        fn = c57.family_number(c57.net_index(c57.sm_counts(m, e)))
        out.append({"gut": c63.gut_status_gen(m, e), "q": fn["q"], "fam": fn["fam"],
                    "y_dot_T": str(c63._dot(e.y, T)), "exotic": fn["exotic"]})
    return out


def main() -> None:
    scan = json.loads((ROOT / "tests" / "data" / "core57_scan.json").read_text())["models"]
    en = json.loads((ROOT / "tests" / "data" / "core57_energy.json").read_text())
    sets = {"sixa": scan, "fam3": en["fam3"], "completions": en["completions"]}
    res = {}
    for name, rows in sets.items():
        old = Counter()
        new = Counter()
        best = []
        for r in rows:
            rd = readings(r)
            old["readings"] += len(r["sm"])
            new["readings"] += len(rd)
            old["max_q"] = max(old["max_q"], max([abs(x["q"]) for x in r["sm"]] + [0]))
            new["max_q"] = max(new["max_q"], max([abs(x["q"]) for x in rd] + [0]))
            for x in rd:
                if x["fam"]:
                    new[f"fam{abs(x['fam'])}"] += 1
                    best.append({"W": r["W"], "W5": r["W5"], "W6": r["W6"], **x})
        res[name] = {"models": len(rows), "old": dict(old), "new": dict(new), "exact": best}
        print(name, res[name]["old"], res[name]["new"], flush=True)
    Path(sys.argv[1]).write_text(json.dumps(res, indent=1) + "\n")


if __name__ == "__main__":
    main()

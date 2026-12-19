"""Census of the spacetime planes K = A1 + <6> in the Weyl census (front-b-29, R1490-R1491).

Author: opus-5.5-high (2026-12-18). Note: notes/front-b-29.md. Issue #606.

For every Niemeier lattice with roots except N(A5^4 D4) and every 6A-shaped Weyl element
(front_b29.products), compute N^w exactly and every primitive plane A1 + <6> in it, with
D_L, the glue index i, D_1 = 12 D_L / i and whether the 1/6 sector can be level matched
(front_b29.level_matched). Writes tests/data/front_b29_a1_six.json. About 30-60 min, one worker.

    python scripts/front_b29_a1_six_census.py
"""
from __future__ import annotations

import json
import sys
import time
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
SUMMARY = ROOT / "tests" / "data" / "front_b29_a1_six.json"


def main() -> None:
    from strings4d import front_b29 as f
    from strings4d.niemeier_glue import GLUE
    out = {"lattices": {}, "d1_three": [], "level_matched_examples": []}
    for name in GLUE:
        if name == "A5^4D4":
            continue
        t = time.time()
        rows = f.a1_six_census(name)
        c = Counter()
        for row in rows:
            dl = row.product.d_l
            if not row.planes:
                c["no plane"] += 1
            for p in row.planes:
                d1 = f.d1_on_a1_six(dl, p.i)
                c[f"D_L={dl} i={p.i} D1={d1} lm={p.level_matched}"] += 1
                ex = {"lattice": name, "labels": list(row.product.labels), "d_l": dl,
                      "i": p.i, "d1": str(d1), "level_matched": p.level_matched,
                      "r": list(p.r), "s": list(p.s)}
                if d1 == 3:
                    out["d1_three"].append(ex)
                if p.level_matched and len(out["level_matched_examples"]) < 200:
                    out["level_matched_examples"].append(ex)
        out["lattices"][name] = {"products": len(rows), "planes": dict(sorted(c.items()))}
        print(name, len(rows), dict(c), f"{time.time() - t:.0f}s", flush=True)
    out["summary"] = {
        "d1_three_planes": len(out["d1_three"]),
        "d1_three_level_matched": sum(e["level_matched"] for e in out["d1_three"]),
    }
    SUMMARY.parent.mkdir(parents=True, exist_ok=True)
    SUMMARY.write_text(json.dumps(out, separators=(",", ":")))
    print(out["summary"])


if __name__ == "__main__":
    main()

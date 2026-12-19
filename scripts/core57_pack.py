"""Pack local/core57/core57.jsonl (scripts/core57_scan.py) into tests/data/core57_scan.json.

Usage: python scripts/core57_pack.py DIR [--energy]. Author: opus-5.5-high (2026-12-17), #130.
--energy packs the R924 comparison (core57_energy_now6.jsonl + core57_energy_fam3w6.jsonl) into
tests/data/core57_energy.json: summaries, the three-family SU(5)_1 models and their completions.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src")]

from strings4d import core_fiftyseven as c57  # noqa: E402


def pack_energy(d: Path) -> None:
    rows = [c57.compact(r) for r in c57.load_jsonl(d / "core57_energy_now6.jsonl")]
    comp = [c57.compact(r) for r in c57.load_jsonl(d / "core57_energy_fam3w6.jsonl")]
    stats = json.loads((d / "core57_energy_now6_stats.json").read_text())
    fam3 = sorted((r for r in rows if any(x["fam"] == 3 for x in r["gut1"])),
                  key=lambda r: (r["W"], r["W5"], r["W6"]))
    for r in fam3 + comp:
        r["local_6a"] = c57.local_6a_count(c57.model_of(r))
    out = {"stats": stats, "summary": c57.summary(rows), "fam3": fam3,
           "completions_summary": c57.summary(comp),
           "completions": sorted(comp, key=lambda r: (r["W"], r["W5"], r["W6"]))}
    path = c57.ROOT / "tests" / "data" / "core57_energy.json"
    path.write_text(json.dumps(out, separators=(",", ":")) + "\n")
    print(out["summary"], out["completions_summary"], path.stat().st_size)


def main():
    d = Path(sys.argv[1])
    if "--energy" in sys.argv:
        pack_energy(d)
        return
    rows = sorted((c57.compact(r) for r in c57.load_jsonl(d / "core57.jsonl")),
                  key=lambda r: (r["W"], r["W5"], r["W6"]))
    stats = json.loads((d / "core57_stats.json").read_text())
    out = {"vstar": [str(x) for x in c57.VSTAR], "stats": stats,
           "summary": c57.summary(rows), "models": rows}
    c57.DATA.write_text(json.dumps(out, separators=(",", ":")) + "\n")
    print(out["summary"], c57.DATA.stat().st_size)


if __name__ == "__main__":
    main()

"""Pack the core63 scan into tests/data/core63_scan.json.

Usage: python scripts/core63_pack.py OUTDIR. Author: opus-5.5-high (2026-12-17), #130.
Per class: scan statistics, the number of evaluated models (core63_<i>.jsonl and
core63_<i>_part*.jsonl, every survivor), their summary, and every model with an exact SM family
number or an SU(5)_1 block with >= 3 families (first 40 per class).
Also the flipped SU(5) search (core63_flipped*.jsonl) and the core-57 recheck (recheck57.json).
"""

from __future__ import annotations

import ast
import json
import sys
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src")]

from strings4d import core_sixtythree as c63  # noqa: E402


def rows_of(d: Path, i: int) -> list[dict]:
    out, seen = [], set()
    for p in [d / f"core63_{i}.jsonl", *sorted(d.glob(f"core63_{i}_part*.jsonl"))]:
        if not p.exists():
            continue
        for line in p.read_text().splitlines():
            if not line.strip():
                continue
            r = json.loads(line)
            k = json.dumps([r["W"], r["W5"], r["W6"]])
            if k not in seen:
                seen.add(k)
                out.append(r)
    return out


def main() -> None:
    d = Path(sys.argv[1])
    stats = {}
    for i in range(5):
        name = f"core63_{i}_stats.json"
        if (d / name).exists():
            stats.setdefault(str(i), {}).update(json.loads((d / name).read_text()))
    for line in (d / "scan.log").read_text().splitlines():
        i, rest = line.split(" ", 1)
        st = ast.literal_eval(rest[rest.index("{"):])
        stats.setdefault(i, {}).update(st)
    out = {"stats": stats, "classes": [], "models": []}
    for i, cls in enumerate(c63.sixa_p1_classes()):
        rows = rows_of(d, i)
        info = {"i": i, "kac": [list(k) for k in cls["kac"]],
                "V": [str(x) for x in cls["V"]], "exact": cls["exact"],
                "E": [str(cls["E"][k]) for k in (1, 2, 3)],
                "survivors": stats[str(i)]["survivors"], "evaluated": len(rows),
                "summary": c63.summary(rows)}
        out["classes"].append(info)
        keep = [r for r in rows if any(x["fam"] for x in r["sm"])
                or any(x["fam"] >= 3 for x in r["gut1"])]
        out["models"] += keep[:40]
    flips = []
    for p in sorted(d.glob("core63_flipped*.jsonl")):
        flips += [json.loads(x) for x in p.read_text().splitlines() if x.strip()]
    c = Counter()
    kys = Counter()
    for r in flips:
        for x in r["candidates"]:
            c[f'{x["fam"]}:{bool(x["exotic"])}'] += 1
            if Fr(126, 100) <= Fr(x["k_Y"]) <= Fr(17, 10):
                kys[x["k_Y"]] += 1
    out["flipped"] = {"models": len(flips), "with_candidates": sum(1 for r in flips
                                                                     if r["candidates"]),
                      "candidates_by_fam_exotic": dict(c), "k_Y_in_budget": dict(kys),
                      "clean_three_family": sum(1 for r in flips for x in r["candidates"]
                                                if x["fam"] in (3, -3) and not x["exotic"])}
    out["recheck57"] = {k: {kk: v[kk] for kk in ("models", "old", "new")}
                        for k, v in json.loads((d / "recheck57.json").read_text()).items()}
    (ROOT / "tests" / "data" / "core63_scan.json").write_text(json.dumps(out, indent=0) + "\n")
    print(json.dumps({k: v for k, v in out.items() if k != "models"}, indent=1)[:4000])


if __name__ == "__main__":
    main()

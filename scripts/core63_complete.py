"""R984: evaluate every scan survivor of a class not yet in OUTDIR/core63_<i>.jsonl (append).

Usage: python scripts/core63_complete.py OUTDIR CLASS [PART NPARTS]
(writes core63_<i>_part<PART>.jsonl when split; merge by hand).
Author: opus-5.5-high (2026-12-17), #130.
"""

from __future__ import annotations

import json
import sys
from fractions import Fraction as Fr
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src")]

from strings4d import core_sixtythree as c63  # noqa: E402


def main() -> None:
    out, i = Path(sys.argv[1]), int(sys.argv[2])
    part, nparts = (int(sys.argv[3]), int(sys.argv[4])) if len(sys.argv) > 4 else (0, 1)
    V = c63.sixa_p1_classes()[i]["V"]
    st: dict = {}
    hits = c63.scan_class(V, stats=st)
    p = out / f"core63_{i}.jsonl"
    done = set()
    for line in p.read_text().splitlines():
        if line.strip():
            r = json.loads(line)
            done.add(tuple(tuple(Fr(x) for x in r[k]) for k in ("W", "W5", "W6")))
    todo = [h for h in hits if tuple(h) not in done][part::nparts]
    print(i, "survivors", len(hits), "done", len(done), "todo", len(todo), flush=True)
    target = p if nparts == 1 else out / f"core63_{i}_part{part}.jsonl"
    with open(target, "a") as f:
        for W, W5, W6 in todo:
            rec = c63.evaluate(V, W, W5, W6)
            rec["class"] = i
            f.write(json.dumps(rec) + "\n")
    st["survivors"] = len(hits)
    (out / f"core63_{i}_stats.json").write_text(json.dumps(st, indent=1) + "\n")
    print(i, st, flush=True)


if __name__ == "__main__":
    main()

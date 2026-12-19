"""core-49 (R840-R842): reports of the 160 three-family variants (core49_variants.json).

Usage: python scripts/core49_rank.py OUT.jsonl [WORKERS]   (resumable; at most 2 workers)
Author: opus-5.5-high (2026-12-17), #130.
"""

from __future__ import annotations

import json
import multiprocessing as mp
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src")]

from strings4d import core_fortynine as c  # noqa: E402


def work(job):
    i, rec = job
    rep = c.variant_report(rec)
    return {"index": i, **rep}


def main():
    out = Path(sys.argv[1])
    workers = min(int(sys.argv[2]) if len(sys.argv) > 2 else 2, 2)
    out.parent.mkdir(parents=True, exist_ok=True)
    done = set()
    if out.exists():
        done = {json.loads(x)["index"] for x in out.read_text().splitlines() if x.strip()}
    todo = [(i, r) for i, r in enumerate(c.load_variants()) if i not in done]
    print(f"{len(todo)} variants to report", flush=True)
    with mp.Pool(workers) as pool, out.open("a") as fh:
        for rep in pool.imap_unordered(work, todo):
            fh.write(json.dumps(rep, default=str) + "\n")
            fh.flush()


if __name__ == "__main__":
    main()

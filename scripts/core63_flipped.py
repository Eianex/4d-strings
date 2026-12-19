"""R986: flipped SU(5) x U(1)_X search on every scan model with a three-family SU(5)_1 block.

Usage: python scripts/core63_flipped.py OUTDIR [--workers 2] [--classes 0 1 2 3 4] [--tag x]
Reads OUTDIR/core63_<i>.jsonl, writes OUTDIR/core63_flipped<tag>.jsonl. opus-5.5-high, #130.
"""

from __future__ import annotations

import argparse
import json
import sys
from fractions import Fraction as Fr
from multiprocessing import Pool
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src")]

from strings4d import core_sixtythree as c63  # noqa: E402


def work(rec):
    V, W, W5, W6 = (tuple(Fr(x) for x in rec[k]) for k in ("V", "W", "W5", "W6"))
    cands = c63.flipped_search(V, W, W5, W6)
    return {"class": rec["class"], "V": rec["V"], "W": rec["W"], "W5": rec["W5"],
            "W6": rec["W6"], "group": rec["group"], "candidates": cands}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--classes", type=int, nargs="*", default=[0, 1, 2, 3, 4])
    ap.add_argument("--tag", default="")
    a = ap.parse_args()
    recs = []
    for i in a.classes:
        for line in (Path(a.out) / f"core63_{i}.jsonl").read_text().splitlines():
            r = json.loads(line)
            if any(x["fam"] == 3 for x in r["gut1"]):
                recs.append(r)
    print(len(recs), "models with a three-family SU(5)_1 block", flush=True)
    with Pool(a.workers) as pool, open(Path(a.out) / f"core63_flipped{a.tag}.jsonl", "w") as f:
        for res in pool.imap(work, recs, chunksize=4):
            f.write(json.dumps(res) + "\n")


if __name__ == "__main__":
    main()

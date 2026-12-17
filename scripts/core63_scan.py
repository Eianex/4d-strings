"""R984-R985: Wilson-line scan on the E8 x E8 Z6-II classes that are 6A frames with P1.

Usage: python scripts/core63_scan.py OUTDIR [--workers 2] [--point su3^3]
Writes OUTDIR/core63_<i>.jsonl (one record per surviving model, core_sixtythree.evaluate) and
OUTDIR/core63_stats.json. Author: opus-5.5-high (2026-12-17), #130.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from multiprocessing import Pool
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src")]

from strings4d import core_sixtythree as c63  # noqa: E402


def run(job):
    i, out, point = job
    cls = c63.sixa_p1_classes()[i]
    V = cls["V"]
    t = time.time()
    st: dict = {}
    hits = c63.scan_class(V, point=point, stats=st)
    st["survivors"] = len(hits)
    with open(Path(out) / f"core63_{i}.jsonl", "w") as f:
        for W, W5, W6 in hits:
            rec = c63.evaluate(V, W, W5, W6)
            rec["class"] = i
            f.write(json.dumps(rec) + "\n")
    st["seconds"] = round(time.time() - t, 1)
    print(i, cls["kac"], st, flush=True)
    return i, st


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--point", default="su3^3")
    a = ap.parse_args()
    Path(a.out).mkdir(parents=True, exist_ok=True)
    n = len(c63.sixa_p1_classes())
    with Pool(a.workers) as pool:
        res = pool.map(run, [(i, a.out, a.point) for i in range(n)], chunksize=1)
    stats = {str(i): st for i, st in res}
    (Path(a.out) / "core63_stats.json").write_text(json.dumps(stats, indent=1) + "\n")


if __name__ == "__main__":
    main()

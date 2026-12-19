"""R982: Kac classes reached by every order-|6 lift of every W(E8) class of order | 6.

Usage: python scripts/core63_lifts.py [--samples N] [--workers 2]
Writes tests/data/core63_lifts.json. Author: opus-5.5-high (2026-12-17), #130. ~3-5 min.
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


def work(job):
    word, p = job
    r = c63.lift_kac_classes(word, p)
    return {"word": list(word), "power": p, "eig": list(r["eig"]), "has_lift": r["has_lift"],
            "n_b": r["n_b"], "kac": sorted(list(k) for k in r["kac"])}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--samples", type=int, default=3000)
    ap.add_argument("--workers", type=int, default=2)
    a = ap.parse_args()
    t = time.time()
    reps = c63.weyl_class_reps(samples=a.samples)
    jobs = [(w, p) for r in reps for (w, p) in r["reps"]]
    print(len(reps), "classes,", len(jobs), "representatives", round(time.time() - t, 1), "s")
    with Pool(a.workers) as pool:
        res = pool.map(work, jobs)
    out = {"samples": a.samples, "classes": []}
    i = 0
    for r in reps:
        rows = res[i:i + len(r["reps"])]
        i += len(r["reps"])
        out["classes"].append({"eig": list(r["eig"]), "roots": [list(x) for x in r["roots"]],
                               "shape": repr(r["shape"]), "reps": rows})
    (ROOT / "tests" / "data" / "core63_lifts.json").write_text(json.dumps(out, indent=1) + "\n")
    print("done", round(time.time() - t, 1), "s")


if __name__ == "__main__":
    main()

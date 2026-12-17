"""R1015: the S-dual test R960* (core_sixtysix.sdual_test) on every V* model of the core-61 scan.

Usage: python scripts/core66_scan.py CORE61_JSONL OUT_DIR [WORKERS]
       python scripts/core66_scan.py --frames OUT_DIR [WORKERS]
Reads the core-61 model list (core61.jsonl from scripts/core61_scan.py), runs sdual_test on
every model that passes the global test R960, and on those that pass R960* also the
common-type test of R1011 and the trace-level frame search in W(R_A)
(core_sixtysix.trace_frame_candidates). Writes OUT_DIR/core66.jsonl and OUT_DIR/core66_stats.json.

Author: opus-5.5-high (2026-12-17), #130.
"""

from __future__ import annotations

import json
import multiprocessing as mp
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src")]

from strings4d import core_sixtysix as c66  # noqa: E402


def work(rec: dict) -> dict:
    m = c66.model_of_key(rec["key"])
    s = c66.sdual_test(m, 2, rec["G"])
    out = {"key": rec["key"], "local_6a": rec.get("local_6a"), "N0": s["N0"],
           "detK": str(s["detK"]), "sdual": s["ok"], "a1": rec["G"][1]}
    if s["ok"]:
        out["common"] = c66.common_type_test(m)["common"] > 0
        out["trace_frames"] = len(c66.trace_frame_candidates(m, 3))
    return out


def frames(rec: dict) -> dict:
    m = c66.model_of_key(rec["key"])
    c = c66.trace_frame_candidates(m, 3)
    return {"key": rec["key"], "local_6a": rec["local_6a"], "common": rec.get("common"),
            "trace_frames": [x["shape"] for x in c]}


def run_frames(out_dir: Path, workers: int) -> None:
    """--frames: the generic-frame trace search on every R960* model (core66_frames.jsonl)."""
    rows = [json.loads(line) for line in (out_dir / "core66.jsonl").open() if line.strip()]
    rows = [r for r in rows if r["sdual"]]
    with mp.Pool(workers) as pool:
        res = pool.map(frames, rows, chunksize=4)
    with (out_dir / "core66_frames.jsonl").open("w") as fh:
        for r in res:
            fh.write(json.dumps(r) + "\n")
    tab = Counter((r["local_6a"], bool(r["common"]), bool(r["trace_frames"])) for r in res)
    print(json.dumps({str(k): v for k, v in sorted(tab.items())}, indent=1))


def main() -> None:
    if "--frames" in sys.argv:
        args = [a for a in sys.argv[1:] if a != "--frames"]
        run_frames(Path(args[0]), int(args[1]) if len(args) > 1 else 2)
        return
    src, out_dir = Path(sys.argv[1]), Path(sys.argv[2])
    workers = int(sys.argv[3]) if len(sys.argv) > 3 else 2
    out_dir.mkdir(parents=True, exist_ok=True)
    rows = [json.loads(line) for line in src.open() if line.strip()]
    rows = [r for r in rows if r["global"]]
    res = []
    with mp.Pool(workers) as pool, (out_dir / "core66.jsonl").open("w") as fh:
        for r in pool.imap_unordered(work, rows, chunksize=8):
            fh.write(json.dumps(r) + "\n")
            res.append(r)
    stats = {"models": len(res),
             "sdual_pass": sum(r["sdual"] for r in res),
             "by_local": {str(k): [sum(1 for r in res if r["local_6a"] == k),
                                   sum(1 for r in res if r["local_6a"] == k and r["sdual"])]
                          for k in range(13)},
             "common_of_pass": sum(1 for r in res if r.get("common")),
             "common_local": dict(Counter(r["local_6a"] for r in res if r.get("common"))),
             "trace_frame_of_pass": sum(1 for r in res if r.get("trace_frames")),
             "trace_frame_local": dict(Counter(r["local_6a"] for r in res
                                               if r.get("trace_frames"))),
             "N0": dict(Counter(r["N0"] for r in res)),
             "N0_pass": dict(Counter(r["N0"] for r in res if r["sdual"]))}
    (out_dir / "core66_stats.json").write_text(json.dumps(stats, indent=1))
    print(json.dumps(stats, indent=1))


if __name__ == "__main__":
    main()

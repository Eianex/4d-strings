"""R1031-R1033: 6A frames at the mixing points (core_sixtyeight.model_frames) for the V* models
that pass R960 and R960* (tests/data/core66.json, key `sdual_pass_keys`).

Usage: python scripts/core68_scan.py OUT_DIR [WORKERS] [--open-only] [--limit N]
       python scripts/core68_scan.py --nowl OUT_DIR [WORKERS]
       python scripts/core68_scan.py --family OUT_DIR [WORKERS]
       python scripts/core68_scan.py --collect OUT_DIR    (writes tests/data/core68.json)
Writes OUT_DIR/core68.jsonl (one line per model, appended; models already present are
skipped, so the run can be resumed) or OUT_DIR/core68_nowl.jsonl (the Wilson-line-free classes
of R1012: every labelled point, not only the mixing ones). A model that exceeds TIMEOUT seconds
is written with verdict "timeout".

Author: opus-5.5-high (2026-12-17), #130.
"""

from __future__ import annotations

import json
import multiprocessing as mp
import signal
import sys
import time
from collections import Counter
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src")]

from strings4d import core_fiftyseven as c57  # noqa: E402
from strings4d import core_sixtyeight as c68  # noqa: E402
from strings4d import core_sixtysix as c66  # noqa: E402

TIMEOUT = 1800


class _Timeout(Exception):
    pass


def _alarm(signum, frame):
    raise _Timeout


def work(key: str) -> dict:
    signal.signal(signal.SIGALRM, _alarm)
    signal.alarm(TIMEOUT)
    t = time.time()
    m = c66.model_of_key(key)
    out = {"key": key, "local_6a": c57.local_6a_count(m)}
    try:
        out.update(c68.model_frames(m))
    except _Timeout:
        out["verdict"] = "timeout"
    finally:
        signal.alarm(0)
    out["seconds"] = round(time.time() - t, 1)
    return out


def work_nowl(V: list[str]) -> dict:
    m = c66.model([Fraction(x) for x in V])
    g = c68.Gauge(m)
    rows = []
    for p2 in c68.plane2_options(g):
        for p3 in c68.plane3_options(g):
            pt = c68.Point(g, p2, p3)
            r = c68.point_test(pt)
            rows.append({"point": c68.point_label(pt), "mixed": pt.mixed(), "kind": r["kind"],
                         "status": r["status"], "why": r.get("why"),
                         "pieces": r["frame"][0] if r["frame"] else None})
    return {"V": V, "points": rows}


def work_family(key: str) -> dict:
    m = c66.model_of_key(key)
    fa = c68.family_audit(m)
    return {"key": key, "local_6a": c57.local_6a_count(m), "max_net": fa["max_net"],
            "max_gross": fa["max_gross"], "gross_ge3_net_lt3": fa["gross_ge3_net_lt3"],
            "embeddings": fa["embeddings"]}


def collect(out_dir: Path) -> None:
    frames = [json.loads(x) for x in (out_dir / "core68.jsonl").read_text().splitlines() if x]
    fam = json.loads((out_dir / "core68_family.json").read_text())
    nowl = [json.loads(x) for x in (out_dir / "core68_nowl.jsonl").read_text().splitlines()
            if x]
    verdicts = Counter((r["local_6a"] == 12, r["verdict"]) for r in frames)
    why = Counter()
    for r in frames:
        if r["verdict"] == "undecided":
            why[tuple(sorted({p["why"] for p in r["points"] if p["status"] == "open"}))] += 1
    summary = {"models": len(frames),
               "verdicts": {f"{'12/12' if a else 'open'}:{b}": n
                            for (a, b), n in sorted(verdicts.items())},
               "undecided_reasons": {"+".join(k): n for k, n in sorted(why.items())},
               "gross_ge3": sum(1 for r in fam if r["max_gross"] >= 3)}
    slim = []
    for r in frames:
        cnt = Counter(f"{p['plane1']}:{'mixed' if p['mixed'] else 'product'}:{p['kind']}:"
                      f"{p['status']}:{p['why']}" for p in r["points"] if p["point"] != "generic")
        slim.append({"key": r["key"], "local_6a": r["local_6a"], "verdict": r["verdict"],
                     "generic": [[p["plane1"], p["status"], p["pieces"]] for p in r["points"]
                                 if p["point"] == "generic"], "points": dict(cnt)})
    fam_slim = [{k: r[k] for k in ("key", "local_6a", "max_net", "max_gross")} |
                {"emb": [[e["n32"], e["n3b2"]] for e in r["embeddings"]]} for r in fam]
    nowl_slim = [{"V": r["V"], "points": dict(Counter(
        f"{'mixed' if p['mixed'] else 'product'}:{p['kind']}:{p['status']}:{p['why']}"
        for p in r["points"]))} for r in nowl]
    out = {"summary": summary, "frames": slim, "family": fam_slim, "nowl": nowl_slim}
    (ROOT / "tests" / "data" / "core68.json").write_text(json.dumps(out, separators=(",", ":"),
                                                                    default=str) + "\n")
    print(json.dumps(summary, indent=1))


def main() -> None:
    args = sys.argv[1:]
    if "--collect" in args:
        collect(Path([a for a in args if not a.startswith("--")][0]))
        return
    nowl = "--nowl" in args
    family = "--family" in args
    open_only = "--open-only" in args
    limit = None
    if "--limit" in args:
        limit = int(args[args.index("--limit") + 1])
        del args[args.index("--limit"):args.index("--limit") + 2]
    args = [a for a in args if not a.startswith("--")]
    out_dir = Path(args[0])
    workers = int(args[1]) if len(args) > 1 else 2
    out_dir.mkdir(parents=True, exist_ok=True)
    data = json.loads((ROOT / "tests" / "data" / "core66.json").read_text())
    if family:
        with mp.Pool(workers) as pool:
            rows = pool.map(work_family, data["sdual_pass_keys"])
        (out_dir / "core68_family.json").write_text(json.dumps(rows, default=str))
        return
    if nowl:
        vstar = ["0"] * 7 + ["1/6"] + ["1/3"] * 7 + ["1/2"]
        jobs = [vstar] + data["nowl_r960"]
        with mp.Pool(workers) as pool, (out_dir / "core68_nowl.jsonl").open("w") as f:
            for rec in pool.imap(work_nowl, jobs):
                f.write(json.dumps(rec) + "\n")
                f.flush()
        return
    path = out_dir / "core68.jsonl"
    done = set()
    if path.exists():
        done = {json.loads(line)["key"] for line in path.read_text().splitlines() if line}
    keys = [k for k in data["sdual_pass_keys"] if k not in done]
    if open_only:
        keys = [k for k in keys if c57.local_6a_count(c66.model_of_key(k)) != 12]
    if limit:
        keys = keys[:limit]
    with mp.Pool(workers, maxtasksperchild=8) as pool, path.open("a") as f:
        for n, rec in enumerate(pool.imap_unordered(work, keys), 1):
            f.write(json.dumps(rec, default=str) + "\n")
            f.flush()
            print(n, len(keys), rec["verdict"], rec["seconds"], flush=True)


if __name__ == "__main__":
    main()

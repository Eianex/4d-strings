"""R825: Spin(32)/Z2 Z6-II variants of the AFIU model (notes/core-47.md).

Usage: python scripts/core47_scan.py STAGE OUT.jsonl [WORKERS] [SECONDS]
  STAGE = shifts | w3 | w2s | w3w2 | w3w2b | w2sw2
    shifts: every symmetric shift V of core_fortyseven.shift_family_* (no Wilson lines);
    w3:     order-3 Wilson line W (plane 2), w = 1/3 on the 10 diagonal coordinates, rest in
            {-2/3, -1/3, 0, 1/3, 2/3} (multisets per V-class), for every shift with a diagonal;
    w2s:    spinorial order-2 Wilson line W5 (plane 3), w = 1/4 on the diagonal coordinates,
            rest in {-3/4, -1/4, 1/4, 3/4};
    w3w2:   anomaly-free w3 models with n15 = 0 (one per class) with two independent integer
            order-2 lines W5, W6 (blocks {0, 1/2}, rest {-1/2, 0, 1/2, 1}; each line modular on
            its own, pairs in a seeded random order: a bounded sample);
    w3w2b:  the same on further members of each w3 class (2nd to 4th);
    w2sw2:  w2s models (spinorial W5) with one integer order-2 line W6.
Resumable: models already in OUT are skipped. At most WORKERS (default 2) processes.

Author: opus-5.5-high (2026-12-17), #130.
"""

from __future__ import annotations

import itertools
import json
import multiprocessing as mp
import sys
import time
from collections import Counter
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src")]

from strings4d import core_fortyseven as c  # noqa: E402

F = Fraction


def shifts():
    out = []
    for fam in (c.shift_family_integer(), c.shift_family_half()):
        out.extend(fam)
    return out


def diag_shifts():
    """Shifts with at least one diagonal direction (vev pair present); Wilson lines cannot
    create the untwisted vev pair, so only these are dressed."""
    keep = []
    for V, bl in shifts():
        m = c.Model(V)
        if m.modular()["ok"]:
            for d in c.diag_candidates(m, bl):
                # second block with the diagonal's relative signs, so that the Wilson line
                # w * (s, t) leaves the vev weights s e_a - t e_b invariant
                keep.append((V, [bl[0], (bl[1][0], d.t + tuple(bl[1][1][5:]))]))
        c.clear_caches()
    return keep


def jobs(stage: str, out_path: Path):
    if stage == "shifts":
        for V, bl in shifts():
            yield (V, c.ZERO16, c.ZERO16, c.ZERO16, bl)
        return
    base = diag_shifts()
    if stage == "w3":
        vals = [F(-2, 3), F(-1, 3), F(0), F(1, 3), F(2, 3)]
        for V, bl in base:
            for W in c.wilson_options(V, bl, 3, vals, [F(1, 3)]):
                yield (V, W, c.ZERO16, c.ZERO16, bl)
    elif stage == "w2s":
        vals = [F(-3, 4), F(-1, 4), F(1, 4), F(3, 4)]
        for V, bl in base:
            for W5 in c.wilson_options(V, bl, 2, vals, [F(1, 4)]):
                yield (V, c.ZERO16, W5, c.ZERO16, bl)
    elif stage in ("w3w2", "w3w2b", "w2sw2"):
        # bases: anomaly-free models of the previous stage with n15 = 0, PER_CLASS per
        # (V, group, fam, n5) class; then integer order-2 lines on top (blocks {0, 1/2}, rest
        # {-1/2, 0, 1/2, 1}; each line modular on its own), which split the four plane-3 fixed
        # points (needed for an odd family number); seeded random order: a bounded sample.
        #   w3w2:  w3 bases (1 per class), two lines W5, W6;
        #   w3w2b: w3 bases (classes' 2nd-4th members), two lines W5, W6;
        #   w2sw2: w2s bases (spinorial W5, up to 4 per class), one integer line W6.
        import random
        src = out_path.with_name("w2s.jsonl" if stage == "w2sw2" else "w3.jsonl")
        rows = [json.loads(x) for x in src.read_text().splitlines() if x.strip()]
        lo, hi = {"w3w2": (0, 1), "w3w2b": (1, 4), "w2sw2": (0, 4)}[stage]
        bases, seen_cls = [], Counter()
        for r in rows:
            if not r.get("anomaly_free") or not any(d["n15"] == 0 for d in r.get("diags", [])):
                continue
            d = r["diags"][0]
            cls = (tuple(r["V"]), r["group"], d["fam"], d["n5"])
            seen_cls[cls] += 1
            if lo < seen_cls[cls] <= hi:
                bases.append(r)
        pairs = []
        vals = [F(-1, 2), F(0), F(1, 2), F(1)]
        for r in bases:
            V = tuple(F(x) for x in r["V"])
            W = tuple(F(x) for x in r["W"])
            W5 = tuple(F(x) for x in r["W5"])
            bl = [(tuple(b[0]), tuple(b[1])) for b in r["blocks"]]
            if stage == "w2sw2":
                for w6 in c.wilson_options(V, bl, 2, vals, [F(0), F(1, 2)]):
                    if any(w6) and c.Model(V, W, c.ZERO16, w6).modular()["ok"]:
                        pairs.append((V, W, W5, w6, bl))
                continue
            singles = [w for w in c.wilson_options(V, bl, 2, vals, [F(0), F(1, 2)])
                       if any(w) and c.Model(V, W, w).modular()["ok"]]
            for w5, w6 in itertools.combinations(singles, 2):
                pairs.append((V, W, w5, w6, bl))
        random.Random(47).shuffle(pairs)
        yield from pairs
    else:
        raise SystemExit(f"unknown stage {stage}")


def key_of(V, W, W5, W6) -> str:
    return json.dumps([[str(x) for x in v] for v in (V, W, W5, W6)])


def work(job):
    V, W, W5, W6, bl = job
    m = c.Model(V, W, W5, W6)
    if not m.modular()["ok"]:
        return {"key": key_of(V, W, W5, W6), "modular": False}
    t = time.time()
    rec = c.evaluate(m, bl)
    rec["blocks"] = [[list(b[0]), list(b[1])] for b in bl]
    rec["key"] = key_of(V, W, W5, W6)
    rec["seconds"] = round(time.time() - t, 2)
    c.clear_caches()
    return rec


def main():
    stage, out = sys.argv[1], Path(sys.argv[2])
    workers = int(sys.argv[3]) if len(sys.argv) > 3 else 2
    budget = float(sys.argv[4]) if len(sys.argv) > 4 else 3600.0
    out.parent.mkdir(parents=True, exist_ok=True)
    done = set()
    if out.exists():
        done = {json.loads(x)["key"] for x in out.read_text().splitlines() if x.strip()}
    todo = []
    seen = set()
    for j in jobs(stage, out):
        k = key_of(*j[:4])
        if k in done or k in seen:
            continue
        seen.add(k)
        m = c.Model(*j[:4])
        if not m.modular()["ok"]:
            continue                       # not written: cheap to recompute
        todo.append(j)
    print(f"{stage}: {len(todo)} modular-invariant models to evaluate", flush=True)
    t0 = time.time()
    n = ncand = 0
    with mp.Pool(workers) as pool, out.open("a") as fh:
        for rec in pool.imap_unordered(work, todo, chunksize=4):
            fh.write(json.dumps(rec) + "\n")
            fh.flush()
            n += 1
            if c.is_candidate(rec):
                ncand += 1
            if time.time() - t0 > budget:
                print("budget reached", flush=True)
                pool.terminate()
                break
    print(f"{stage}: evaluated {n}, candidates {ncand}, {time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()

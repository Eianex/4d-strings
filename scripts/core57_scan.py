"""R920-R922: exhaustive Wilson-line scan on the 6A class V* = (0^7, 1/6, (1/3)^7, 1/2) of the
Spin(32)/Z2 Z6-II orbifold (notes/core-57.md).

Usage: python scripts/core57_scan.py DIR [WORKERS] [SECONDS] [--count] [--energy-only] [--no-w6]
Enumerates every order-3 line W (plane 2) and every pair of order-2 lines W5, W6 (plane 3),
integer and spinorial, up to permutations of equal columns (core_fiftyseven.line_options), keeps
the models passing modular invariance + the 6A frame test on all 12 local theta twists + the
energy bound with P1 (core_fiftyseven.prefilter), and evaluates them (core_fiftyseven.evaluate)
with WORKERS processes into DIR/core57.jsonl (resumable). --energy-only drops the frame test
(R911 energy bound only; comparison run, DIR/core57_energy.jsonl); --no-w6 stops at one order-2
line (the bounded comparison of R924, DIR/core57_energy_now6.jsonl); --fam3-w6 completes its
three-family SU(5)_1 models by a second order-2 line (DIR/core57_energy_fam3w6.jsonl). --count
only counts.

Author: opus-5.5-high (2026-12-17), #130.
"""

from __future__ import annotations

import json
import multiprocessing as mp
import sys
import time
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src")]

from strings4d import core_fiftyseven as c57  # noqa: E402
from strings4d import core_fortyseven as c47  # noqa: E402

Z = c57.ZERO16


def passes(m, energy_only: bool) -> str | None:
    if not energy_only:
        return c57.prefilter(m)
    if not c57.fast_modular(m.V, m.W, m.W5, m.W6) or not m.modular()["ok"]:
        return "modular"
    return None if c57.energy_ok(m) else "energy"


def models(energy_only: bool = False, stats: Counter | None = None,
           no_w6: bool = False) -> list[tuple]:
    """Every (W, W5, W6) passing the filters, deduplicated (key strings)."""
    V = c57.VSTAR
    stats = stats if stats is not None else Counter()
    out, seen = [], set()

    def add(t):
        k = c57.key_of(*t)
        if k not in seen:
            seen.add(k)
            out.append(t)

    for W in c57.line_options(V, [], "w3"):
        f = passes(c47.Model(V, W), energy_only)
        stats[("W", f)] += 1
        if f:
            continue
        add((W, Z, Z))
        for k5 in ("w2", "w2s"):
            for w5 in c57.line_options(V, [W], k5):
                if not any(w5):
                    continue
                f = passes(c47.Model(V, W, w5), energy_only)
                stats[("W5", k5, f)] += 1
                if f:
                    continue
                add((W, w5, Z))
                if no_w6:
                    continue
                for k6 in ("w2", "w2s"):
                    for w6 in c57.line_options(V, [W, w5], k6):
                        if not any(w6) or w6 == w5:
                            continue
                        f = passes(c47.Model(V, W, w5, w6), energy_only)
                        stats[("W6", k6, f)] += 1
                        if not f:
                            add((W, w5, w6))
    return out


def fam3_completions(d: Path, energy_only: bool = True) -> list[tuple]:
    """R924 follow-up: every model of DIR/core57_energy_now6.jsonl with a three-family level-1
    SU(5) block, completed by every second order-2 line W6 passing the filters (can W6 break the
    SU(5) geometrically while keeping three families?)."""
    V = c57.VSTAR
    out, seen = [], set()
    for r in c57.load_jsonl(d / "core57_energy_now6.jsonl"):
        if not any(x["fam"] == 3 for x in r["gut1"]):
            continue
        W, w5, _ = c57.lines_of(r)
        for k6 in ("w2", "w2s"):
            for w6 in c57.line_options(V, [W, w5], k6):
                if not any(w6) or w6 == w5:
                    continue
                if passes(c47.Model(V, W, w5, w6), energy_only):
                    continue
                k = c57.key_of(W, w5, w6)
                if k not in seen:
                    seen.add(k)
                    out.append((W, w5, w6))
    return out


def work(t):
    m = c47.Model(c57.VSTAR, *t)
    t0 = time.time()
    rec = c57.evaluate(m)
    rec["key"] = c57.key_of(*t)
    rec["seconds"] = round(time.time() - t0, 2)
    c47.clear_caches()
    return rec


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    d = Path(args[0])
    workers = int(args[1]) if len(args) > 1 else 2
    budget = float(args[2]) if len(args) > 2 else 3 * 3600.0
    energy_only = "--energy-only" in sys.argv
    no_w6 = "--no-w6" in sys.argv
    d.mkdir(parents=True, exist_ok=True)
    out = d / (("core57_energy" if energy_only else "core57") + ("_now6" if no_w6 else "")
               + ".jsonl")
    stats: Counter = Counter()
    t0 = time.time()
    if "--fam3-w6" in sys.argv:
        out = d / "core57_energy_fam3w6.jsonl"
        todo_all = fam3_completions(d)
    else:
        todo_all = models(energy_only, stats, no_w6)
    print(f"enumeration {time.time() - t0:.0f} s: {len(todo_all)} models; "
          f"{dict((str(k), v) for k, v in stats.items())}", flush=True)
    (d / (out.stem + "_stats.json")).write_text(json.dumps(
        {"models": len(todo_all), "stats": {str(k): v for k, v in stats.items()}}, indent=1))
    if "--count" in sys.argv:
        return
    done = {r["key"] for r in c57.load_jsonl(out)} if out.exists() else set()
    todo = [t for t in todo_all if c57.key_of(*t) not in done]
    print(f"{len(todo)} to evaluate", flush=True)
    n = n3 = 0
    t0 = time.time()
    with mp.Pool(workers) as pool, out.open("a") as fh:
        for rec in pool.imap_unordered(work, todo, chunksize=2):
            fh.write(json.dumps(rec) + "\n")
            fh.flush()
            n += 1
            n3 += c57.is_three_family(rec)
            if time.time() - t0 > budget:
                print("budget reached", flush=True)
                pool.terminate()
                break
    print(f"evaluated {n}, three-family {n3}, {time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()

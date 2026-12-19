"""R851-R853: exhaustive (within the core-47 Wilson-line ansatz) Spin(32)/Z2 Z6-II scan for
three-family diagonal SU(5)_2 models (notes/core-50.md).

Usage: python scripts/core50_scan.py STAGE DIR [WORKERS] [SECONDS] [--count]
  STAGE = shifts | w3 | w2s | w2sw2full | w2s2s | w3w2full | w3w2s | w3w2s2s
    shifts:    every shift class with two unitary blocks of size >= 5 (core_fifty.diagonal_bases),
               no Wilson line;
    w3:        order-3 W (w = 1/3 on the diagonal, rest in {-2/3, ..., 2/3}), every base;
    w2s:       spinorial W5 (w = 1/4 on the diagonal, rest in {+-1/4, +-3/4}), every base;
    w2sw2full: every anomaly-free w2s model with n15 = 0, plus every integer order-2 line W6
               (diagonal {0, 1/2}, rest {-1/2, 0, 1/2, 1}) -- no per-class cap, no sampling;
    w2s2s:     every such w2s model plus a second spinorial line W6 (2 W5.W6 even);
    w3w2full:  every anomaly-free w3 model with n15 = 0 plus every unordered pair of integer
               lines (W5, W6);
    w3w2s:     every such w3 model plus a spinorial W5 and an integer W6;
    w3w2s2s:   every such w3 model plus two spinorial lines (GL(2, Z2) cross-check of w3w2s).
Each stage writes DIR/STAGE.jsonl, resumable (done keys are skipped). --count only counts.
A "g_" prefix (g_w3, g_w2s, g_w2sw2full, ...) runs the same stage on core_fifty.general_bases
(SO-class blocks or two blocks inside one class, separated by the Wilson lines).

Author: opus-5.5-high (2026-12-17), #130.
"""

from __future__ import annotations

import itertools
import json
import multiprocessing as mp
import sys
import time
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src")]

from strings4d import core_fifty as c50  # noqa: E402
from strings4d import core_fortyseven as c  # noqa: E402

F = Fraction
Z = c.ZERO16
INT_VALS = [F(-1, 2), F(0), F(1, 2), F(1)]
SPIN_VALS = [F(-3, 4), F(-1, 4), F(1, 4), F(3, 4)]
W3_VALS = [F(-2, 3), F(-1, 3), F(0), F(1, 3), F(2, 3)]


GENERAL = False      # set by a "g_" stage prefix: core_fifty.general_bases (R853)


def bases(with_empty: bool = False):
    """(V, blocks) with the second block's signs set by each diagonal that has its vev pair;
    Wilson lines cannot create the untwisted vev pair, so bases without one are only kept
    (with_empty) for the no-Wilson-line stage."""
    keep = []
    for V, bl in (c50.general_bases() if GENERAL else c50.diagonal_bases()):
        ds = c.diag_candidates(c.Model(V), bl)
        for d in ds:
            keep.append((V, [bl[0], (bl[1][0], d.t + tuple(bl[1][1][5:]))]))
        if not ds and with_empty:
            keep.append((V, bl))
        c.clear_caches()
    return keep


def good_rows(path: Path) -> list:
    out = []
    for r in c50.load_jsonl(path):
        if r.get("anomaly_free") and any(d["n15"] == 0 for d in r.get("diags", [])):
            out.append(r)
    return out


def unpack(r):
    V, W, W5, W6 = (tuple(F(x) for x in r[k]) for k in ("V", "W", "W5", "W6"))
    bl = [(tuple(b[0]), tuple(b[1])) for b in r["blocks"]]
    return V, W, W5, W6, bl


def jobs(stage: str, d: Path):
    if stage == "shifts":
        for V, bl in bases(with_empty=True):
            yield (V, Z, Z, Z, bl)
        return
    if stage in ("w3", "w2s"):
        for V, bl in bases():
            if stage == "w3":
                for W in c.wilson_options(V, bl, 3, W3_VALS, [F(1, 3)]):
                    yield (V, W, Z, Z, bl)
            else:
                for W5 in c.wilson_options(V, bl, 2, SPIN_VALS, [F(1, 4)]):
                    yield (V, Z, W5, Z, bl)
        return
    if stage in ("w2sw2full", "w2s2s"):
        for r in good_rows(d / (PREFIX + "w2s.jsonl")):
            V, W, W5, _, bl = unpack(r)
            if stage == "w2sw2full":
                opts = c.wilson_options(V, bl, 2, INT_VALS, [F(0), F(1, 2)])
            else:
                opts = c.wilson_options(V, bl, 2, SPIN_VALS, [F(1, 4)])
            for w6 in opts:
                if any(w6) and w6 != W5:
                    yield (V, W, W5, w6, bl)
        return
    if stage in ("w3w2full", "w3w2s", "w3w2s2s"):
        for r in good_rows(d / (PREFIX + "w3.jsonl")):
            V, W, _, _, bl = unpack(r)
            ints = [w for w in c.wilson_options(V, bl, 2, INT_VALS, [F(0), F(1, 2)])
                    if any(w) and c.Model(V, W, w).modular()["ok"]]
            if stage == "w3w2full":
                for w5, w6 in itertools.combinations(ints, 2):
                    yield (V, W, w5, w6, bl)
            else:
                spins = [w for w in c.wilson_options(V, bl, 2, SPIN_VALS, [F(1, 4)])
                         if c.Model(V, W, w).modular()["ok"]]
                if stage == "w3w2s":
                    for w5 in spins:
                        for w6 in ints:
                            yield (V, W, w5, w6, bl)
                else:
                    for w5, w6 in itertools.combinations(spins, 2):
                        yield (V, W, w5, w6, bl)
        return
    raise SystemExit(f"unknown stage {stage}")


def key_of(V, W, W5, W6) -> str:
    return json.dumps([[str(x) for x in v] for v in (V, W, W5, W6)])


def work(job):
    V, W, W5, W6, bl = job
    m = c.Model(V, W, W5, W6)
    t = time.time()
    rec = c.evaluate(m, bl)
    rec["blocks"] = [[list(b[0]), list(b[1])] for b in bl]
    rec["key"] = key_of(V, W, W5, W6)
    rec["seconds"] = round(time.time() - t, 2)
    c.clear_caches()
    return rec


PREFIX = ""


def main():
    global GENERAL, PREFIX
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    full, d = args[0], Path(args[1])
    stage = full
    if full.startswith("g_"):
        GENERAL, PREFIX, stage = True, "g_", full[2:]
    workers = int(args[2]) if len(args) > 2 else 2
    budget = float(args[3]) if len(args) > 3 else 3600.0
    d.mkdir(parents=True, exist_ok=True)
    out = d / f"{full}.jsonl"
    done = {r["key"] for r in c50.load_jsonl(out)} if out.exists() else set()
    todo, seen, n_all = [], set(), 0
    for j in jobs(stage, d):
        k = key_of(*j[:4])
        if k in seen:
            continue
        seen.add(k)
        if not c.Model(*j[:4]).modular()["ok"]:
            continue
        n_all += 1
        if k not in done:
            todo.append(j)
    print(f"{full}: {n_all} modular-invariant models, {len(todo)} to evaluate", flush=True)
    if "--count" in sys.argv:
        return
    t0 = time.time()
    n = ncand = 0
    with mp.Pool(workers) as pool, out.open("a") as fh:
        for rec in pool.imap_unordered(work, todo, chunksize=4):
            fh.write(json.dumps(rec) + "\n")
            fh.flush()
            n += 1
            ncand += c.is_candidate(rec)
            if time.time() - t0 > budget:
                print("budget reached", flush=True)
                pool.terminate()
                break
    print(f"{full}: evaluated {n}, three-family {ncand}, {time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()

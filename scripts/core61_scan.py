"""R963: the V* Wilson-line scan of core-57 redone with the frame-free (global) 6A test.

Usage: python scripts/core61_scan.py DIR [WORKERS] [--count | --ysearch | --level2 | --pack]
Stage 1: every order-3 line W and order-2 line W5 (integer and spinorial) on V*, up to
permutations of equal columns, passing modular invariance and the R911 energy bound with P1
(core-57 enumeration, no per-fixed-point 6A filter). Stage 2: every second order-2 line W6
(fast integer enumeration, `w6_options`, identical to core_fiftyseven.line_options followed by
fast_modular). Stage 3: the global 6A test of core_sixtyone (Narain trace G = even rank-6 theta
series) on every model passing the energy bound; for every model passing it, the
hypercharge-independent family bound core_sixtyone.q_index_bound (net (3, 2) index over every
level-1 SU(3) x SU(2)), and the full core-57 evaluation when that bound is >= 3. Output
DIR/core61.jsonl (resumable) and DIR/core61_stats.json. --ysearch: core_sixtyone.hypercharge_search
(every Y commuting with the unbroken group, 12 Y in D16+, k_Y <= 1.7, R730 window included) on
every global-pass model with bound >= 3 (DIR/core61_y.jsonl). --level2: diagonal SU(5)_2 test
of core-47 on every global-pass model with two SU(5)-capable blocks (DIR/core61_l2.jsonl).
--pack: tests/data/core61.json.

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

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src")]

from strings4d import core_fiftyseven as c57  # noqa: E402
from strings4d import core_fortyseven as c47  # noqa: E402
from strings4d import core_sixtyone as c61  # noqa: E402

Fr = Fraction
V = c57.VSTAR
Z = c57.ZERO16


def u12(x) -> list[int]:
    return [int(Fr(t) * 12) for t in x]


def w6_options(W, w5, kind: str):
    """Order-2 lines b (kind 'w2' or 'w2s') with every lift, as in core_fiftyseven.line_options,
    filtered by the modular conditions involving b (core_fiftyseven.fast_modular); vectorised."""
    vals = (0, 6) if kind == "w2" else (3, 9)
    groups = c57.column_groups(c57.columns(V, [W, w5]))
    v, w, a = u12(V), u12(W), u12(w5)
    # running arrays: dv, dw, da, bb, n_odd (number of entries 6 resp. 9), x0 (value at coord 0)
    st = np.zeros((1, 6), np.int64)
    choice = [np.zeros((1, 0), np.int64)]
    rows = []
    for g in groups:
        combos = list(itertools.combinations_with_replacement(vals, len(g)))
        c = np.array([[sum(v[i] * x for i, x in zip(g, cb, strict=True)),
                       sum(w[i] * x for i, x in zip(g, cb, strict=True)),
                       sum(a[i] * x for i, x in zip(g, cb, strict=True)),
                       sum(x * x for x in cb), sum(x == vals[1] for x in cb),
                       (cb[0] if g[0] == 0 else 0)] for cb in combos], np.int64)
        st = (st[:, None, :] + c[None, :, :]).reshape(-1, 6)
        rows.append(len(combos))
    idx = np.indices(rows).reshape(len(rows), -1).T if rows else np.zeros((1, 0), int)
    del choice
    out = []
    lattice_ok = st[:, 4] % 2 == 0
    for lift in (0, 1):
        dv = st[:, 0] + 12 * v[0] * lift
        dw = st[:, 1] + 12 * w[0] * lift
        da = st[:, 2] + 12 * a[0] * lift
        bb = st[:, 3] + (24 * st[:, 5] + 144) * lift
        ok = (lattice_ok & (2 * dv % 288 == 0) & (2 * bb % 288 == 0) & (dw % 288 == 0)
              & (2 * da % 288 == 0))
        for r in np.nonzero(ok)[0]:
            x = [Fr(0)] * 16
            for g, k in zip(groups, idx[r], strict=True):
                cb = list(itertools.combinations_with_replacement(vals, len(g)))[k]
                for i, t in zip(g, cb, strict=True):
                    x[i] = Fr(t, 12)
            if lift:
                x[0] += 1
            out.append(tuple(x))
    return out


def stage1(stats: Counter) -> list[tuple]:
    out = []
    for W in c57.line_options(V, [], "w3"):
        m = c47.Model(V, W)
        if not c57.fast_modular(V, W, Z, Z) or not m.modular()["ok"]:
            continue
        if not c57.energy_ok(m):
            continue
        stats["W"] += 1
        out.append((W, Z))
        for k5 in ("w2", "w2s"):
            for w5 in c57.line_options(V, [W], k5):
                if not any(w5) or not c57.fast_modular(V, W, w5, Z):
                    continue
                m = c47.Model(V, W, w5)
                if not m.modular()["ok"] or not c57.energy_ok(m):
                    continue
                stats["W5"] += 1
                out.append((W, w5))
    return out


def stage2(item):
    """All (W, w5, w6) passing modularity + energy for one (W, w5) (w6 = 0 included)."""
    W, w5 = item
    res = [(W, w5, Z)]
    if not any(w5):
        return res, Counter()
    st: Counter = Counter()
    for k6 in ("w2", "w2s"):
        for w6 in w6_options(W, w5, k6):
            if not any(w6) or w6 == w5:
                continue
            st["modular_fast"] += 1
            m = c47.Model(V, W, w5, w6)
            if not m.modular()["ok"]:
                continue
            st["modular"] += 1
            if not c57.energy_ok(m):
                continue
            st["energy"] += 1
            res.append((W, w5, w6))
    c47.clear_caches()
    return res, st


def stage3(t):
    m = c47.Model(V, *t)
    g = c61.global_6a_test(m)
    rec = {"key": c57.key_of(*t), "G": g["G"], "global": g["pass"]}
    if g["pass"]:
        q = c61.q_index_bound(m)
        rec["q_bound"] = q["max_q"]
        rec["group"] = c57.group_label(m)
        rec["anomaly_free"] = c47.anomalies_ok(m)
        rec["local_6a"] = c57.local_6a_count(m)
        if q["max_q"] >= 3:            # only then can any hypercharge give three families
            rec.update(c57.compact(c57.evaluate(m)))
    c47.clear_caches()
    return rec


def ysearch(rec):
    t = tuple(tuple(Fr(x) for x in v) for v in json.loads(rec["key"]))
    m = c47.Model(V, *t)
    t0 = time.time()
    r = c61.hypercharge_search(m)
    c47.clear_caches()
    return {"key": rec["key"], "group": rec["group"], "embeddings": r["embeddings"],
            "tested": r["tested"], "q_survivors": r["q_survivors"], "hits": r["hits"],
            "seconds": round(time.time() - t0, 1)}


def _two_su5(group: str) -> bool:
    n = 0
    for f in group.split("+"):
        if f[0] in "AD" and f[1:].isdigit():
            r = int(f[1:])
            n += (f[0] == "A" and r >= 4) or (f[0] == "D" and r >= 5)
    return n >= 2


def level2(rec):
    t = tuple(tuple(Fr(x) for x in v) for v in json.loads(rec["key"]))
    m = c47.Model(V, *t)
    out = {"key": rec["key"], "group": rec["group"], "l2": c57.level2_candidates(m)}
    c47.clear_caches()
    return out


def run_level2(d: Path, workers: int) -> None:
    """Level-2 diagonal SU(5)_2 (core-47 bifundamental test) on every global-pass model with two
    SU(5)-capable blocks (DIR/core61_l2.jsonl)."""
    rows = [r for r in c57.load_jsonl(d / "core61.jsonl") if r["global"]
            and _two_su5(r["group"])]
    print(f"level2: {len(rows)} models", flush=True)
    with mp.Pool(workers) as pool, (d / "core61_l2.jsonl").open("w") as fh:
        for rec in pool.imap_unordered(level2, rows):
            fh.write(json.dumps(rec) + "\n")


def run_ysearch(d: Path, workers: int) -> None:
    rows = [r for r in c57.load_jsonl(d / "core61.jsonl") if r.get("q_bound", 0) >= 3]
    out = d / "core61_y.jsonl"
    done = {r["key"] for r in c57.load_jsonl(out)} if out.exists() else set()
    todo = [r for r in rows if r["key"] not in done]
    print(f"ysearch: {len(todo)} models", flush=True)
    with mp.Pool(workers) as pool, out.open("a") as fh:
        for rec in pool.imap_unordered(ysearch, todo):
            fh.write(json.dumps(rec) + "\n")
            fh.flush()
            print(rec["group"], rec["tested"], rec["q_survivors"], len(rec["hits"]),
                  rec["seconds"], flush=True)


def pack(d: Path) -> None:
    rows = c57.load_jsonl(d / "core61.jsonl")
    ys = c57.load_jsonl(d / "core61_y.jsonl")
    l2 = c57.load_jsonl(d / "core61_l2.jsonl")
    stats = json.loads((d / "core61_stats.json").read_text())
    gp = [r for r in rows if r["global"]]
    q = Counter(r["q_bound"] for r in gp)
    a1 = Counter(r["G"][1] for r in rows if r["G"] is not None)
    keep = ("key", "G", "group", "q_bound", "local_6a", "anomaly_free")
    summary = {
        "models": len(rows), "global_fail": len(rows) - len(gp), "global_pass": len(gp),
        "a1": {str(k): v for k, v in sorted(a1.items())},
        "q_bound": {str(k): v for k, v in sorted(q.items())},
        "groups_q3": dict(Counter(r["group"] for r in gp if r["q_bound"] >= 3)),
        "local_6a_of_pass": {str(k): v for k, v in sorted(Counter(r["local_6a"]
                                                                   for r in gp).items())},
        "sm_su5_three_family": sum(1 for r in gp if c57.is_three_family(r)),
        "ysearch_models": len(ys), "ysearch_tested": sum(r["tested"] for r in ys),
        # candidates passing every vectorised necessary test (net Q index and all moments)
        "ysearch_filter_survivors": sum(r["q_survivors"] for r in ys),
        "ysearch_hits": sum(len(r["hits"]) for r in ys),
        "level2_models": len(l2), "level2_candidates": sum(len(r["l2"]) for r in l2),
        "level2_three_family": sum(1 for r in l2 if any(
            abs(x["fam"]) == 3 and x["n15"] == 0 and not x["other"] for x in r["l2"])),
        "three_family": sum(1 for r in gp if c57.is_three_family(r))
        + sum(1 for r in ys if r["hits"]) + sum(1 for r in l2 if any(
            abs(x["fam"]) == 3 and x["n15"] == 0 and not x["other"] for x in r["l2"])),
        "max_q_bound": max(q) if q else 0, "enumeration": stats,
    }
    data = {"summary": summary,
            "global_pass_q3": [{k: r.get(k) for k in keep} for r in gp if r["q_bound"] >= 3],
            "global_pass_sample": [{k: r.get(k) for k in keep} for r in gp[:40]],
            "ysearch": [{k: r[k] for k in ("key", "group", "tested", "q_survivors", "hits")}
                        for r in ys]}
    p = c61.DATA
    p.write_text(json.dumps(data, indent=0))
    print(json.dumps(summary, indent=1))


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    d = Path(args[0])
    workers = int(args[1]) if len(args) > 1 else 2
    d.mkdir(parents=True, exist_ok=True)
    if "--ysearch" in sys.argv:
        return run_ysearch(d, workers)
    if "--level2" in sys.argv:
        return run_level2(d, workers)
    if "--pack" in sys.argv:
        return pack(d)
    stats: Counter = Counter()
    t0 = time.time()
    p2 = d / "core61_models.json"
    if p2.exists():
        allm = [tuple(tuple(Fr(x) for x in v) for v in t) for t in json.loads(p2.read_text())]
        stats.update(json.loads((d / "core61_stats.json").read_text()))
    else:
        s1 = stage1(stats)
        print(f"stage 1 {time.time() - t0:.0f} s: {len(s1)} (W, W5); {dict(stats)}", flush=True)
        allm, seen = [], set()
        with mp.Pool(workers) as pool:
            for res, st in pool.imap_unordered(stage2, s1, chunksize=4):
                stats.update(st)
                for t in res:
                    k = c57.key_of(*t)
                    if k not in seen:
                        seen.add(k)
                        allm.append(t)
        stats["models"] = len(allm)
        p2.write_text(json.dumps([[[str(x) for x in v] for v in t] for t in allm]))
        (d / "core61_stats.json").write_text(json.dumps(dict(stats), indent=1))
        print(f"stage 2 {time.time() - t0:.0f} s: {len(allm)} models; {dict(stats)}", flush=True)
    if "--count" in sys.argv:
        return
    out = d / "core61.jsonl"
    done = {r["key"] for r in c57.load_jsonl(out)} if out.exists() else set()
    todo = [t for t in allm if c57.key_of(*t) not in done]
    print(f"{len(todo)} to test", flush=True)
    n = npass = 0
    with mp.Pool(workers) as pool, out.open("a") as fh:
        for rec in pool.imap_unordered(stage3, todo, chunksize=8):
            fh.write(json.dumps(rec) + "\n")
            n += 1
            npass += rec["global"]
            if n % 2000 == 0:
                fh.flush()
                print(f"{n}/{len(todo)} global-pass {npass} {time.time() - t0:.0f} s", flush=True)
    print(f"done {n}, global-pass {npass}, {time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()

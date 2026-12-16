"""R473: certify (or refine) the plane-2 cut of R400 (#483).

Usage: python scripts/astra_line18_cut.py b3 SCANDIR OUTDIR [SECONDS] [SHARD] [NSHARDS]
       python scripts/astra_line18_cut.py danger SCANDIR OUTDIR [SECONDS]
       python scripts/astra_line18_cut.py delta SCANDIR OUTDIR [SECONDS] [EXTRA]
       python scripts/astra_line18_cut.py report SCANDIR OUTDIR
       python scripts/astra_line18_cut.py rule SCANDIR OUTDIR

R400 dropped the 14 634 unprotected SU(3)^3 points whose plane-2 b'_3 - b'_2 is < 0 (R401: -8,
-16, -24 or -32) without counting their families, on the argument that y > 0 would need a
plane-3 Delta_3 - Delta_2 above 2.06704 x 8 = 16.54. dot (#483) pointed out that this was a
heuristic: the plane-3 ratio (Delta_3 - Delta_2) / b' is not bounded by one constant.

* b3: plane-3 b' of the copy-1 factors (astra_line17_scan.plane_betas_k, k = 2) for every
  plane-3 class (s1, a mod 3) of the dropped points, in a fixed random order (a bounded run is
  a uniform sample). Every copy-1 (SU(3), SU(2)) pair of every dropped point is covered
  (no family count: conservative).
* delta: the rigid plane-3 thresholds (weak, colour) of one representative pair per distinct
  (copy-1 pair, plane-3 b' of weak and colour) pattern, and EXTRA more random representatives
  of the patterns with b'_3 - b'_2 > 0 (to test that Delta only depends on the pattern).
* report: for each pattern the best y = [2.06704 db2_max + (Delta_3 - Delta_2)] / 4 pi over the
  points of its classes, db2_max = the least negative plane-2 value among them.
Author: opus-5.5-high (2026-12-16), astra's line (#130). Note: notes/astra-line18.md.
"""

from __future__ import annotations

import json
import math
import random
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "tests"), str(ROOT / "scripts")]

import astra_line17_hyper as H  # noqa: E402
import astra_line17_scan as A  # noqa: E402

X2 = H.X2
DB2 = {"evenAD": -8, "evenAE": -24, "oddAA": -16, "oddDE": -32}


def db2_of(p) -> int | None:
    """R401 plane-2 b'_3 - b'_2 of every pair of a point (None: the open classes, db2 = 0)."""
    odd = "odd" if any(x % 2 for x in p[0]) else "even"
    return DB2.get(odd + "".join(sorted(H.g3_type(p[1]) + H.g3_type(p[2]))))


def dropped_classes(scandir: Path) -> dict:
    """{(s1, a mod 3): {"rep": (s1, p), "db2": set of plane-2 values, "n": points}}."""
    out: dict = {}
    for s1, p, a in A.points(scandir / "points.json"):
        d = db2_of(p)
        if d is None:
            continue
        key = (s1, tuple(x % 3 for x in a))
        e = out.setdefault(key, {"rep": (s1, p), "db2": set(), "n": 0, "pts": []})
        e["db2"].add(d)
        e["n"] += 1
        if d == -8 and len(e["pts"]) < 50:
            e["pts"].append((s1, p))
    return out


def stage_b3(scandir: Path, outdir: Path, budget: float, shard: int, nshards: int) -> int:
    mo = A._model()
    cls = dropped_classes(scandir)
    order = sorted(cls)
    random.Random(20261216).shuffle(order)
    todo = A.shard_of(order, shard, nshards)
    path = outdir / f"b3_{shard}.jsonl"
    done = {(tuple(r["s1"]), tuple(r["amod"])) for r in A.load_jsonl(path)}
    t0, n = time.time(), 0
    from strings4d.hidden_shift_scan import shift_coordinates
    with path.open("a") as fh:
        for key in todo:
            if key in done:
                continue
            if time.time() - t0 > budget:
                break
            s1, p = cls[key]["rep"]
            ts, facs = A.setup_point(s1, p)
            a = shift_coordinates(mo, ts)
            bp = A.plane_betas_k(mo[0], a, facs, 2)
            fh.write(json.dumps({"s1": list(s1), "amod": list(key[1]),
                                 "p": [list(x) for x in p],
                                 "db2": sorted(cls[key]["db2"]),
                                 "bp1": A.copy1_values(facs, bp)}) + "\n")
            fh.flush()
            n += 1
    return n


def copy1_pairs1(facs) -> list[tuple[int, int, int, int]]:
    """(colour, weak) copy-1 pairs as (global c, global w, copy-1 c, copy-1 w)."""
    import astra_line16_plane3 as P
    return [(c, w, A.copy1_index(facs, c), A.copy1_index(facs, w))
            for c, w, _, _ in P.copy1_pairs(facs)]


def patterns(scandir: Path, outdir: Path) -> dict:
    """{(lc, lw, bp_w, bp_c): {"classes": [...], "db2": max db2}} over the computed classes."""
    cls = dropped_classes(scandir)
    pats: dict = {}
    for f in sorted(outdir.glob("b3_*.jsonl")):
        for r in A.load_jsonl(f):
            key = (tuple(r["s1"]), tuple(r["amod"]))
            s1, p = cls[key]["rep"]
            _, facs = A.setup_point(s1, p)
            for c, w, lc, lw in copy1_pairs1(facs):
                k = (lc, lw, r["bp1"][lw], r["bp1"][lc])
                e = pats.setdefault(k, {"classes": [], "db2": -99})
                e["classes"].append([list(key[0]), list(key[1]), [list(x) for x in p], c, w])
                e["db2"] = max(e["db2"], max(r["db2"]))
    return pats


def stage_delta(scandir: Path, outdir: Path, budget: float, extra: int) -> int:
    pats = patterns(scandir, outdir)
    path = outdir / "delta.jsonl"
    done = {json.dumps(r["cls"]) for r in A.load_jsonl(path)}
    jobs = []
    for k in sorted(pats):
        cl = pats[k]["classes"]
        jobs.append((k, cl[0]))
    rng = random.Random(20261216)
    for k in sorted(pats):
        if k[3] - k[2] > 0:
            cl = pats[k]["classes"]
            jobs += [(k, x) for x in rng.sample(cl[1:], min(extra, len(cl) - 1))]
    jobs.sort(key=lambda j: -(j[0][3] - j[0][2]))           # most dangerous patterns first
    t0, n = time.time(), 0
    with path.open("a") as fh:
        for k, (s1, amod, p, c, w) in jobs:
            if json.dumps([s1, amod, p, c, w]) in done:
                continue
            if time.time() - t0 > budget:
                break
            d3 = H.plane3_delta(s1, p, c, w)
            fh.write(json.dumps({"pattern": list(k), "cls": [s1, amod, p, c, w],
                                 "delta3": [round(x, 5) for x in d3],
                                 "diff": round(d3[1] - d3[0], 5)}) + "\n")
            fh.flush()
            n += 1
    return n


def g2_type(s) -> str:
    """<g^2> algebra of an E6 copy at Kac point s ('dim/rank' labels: 35/5 = SU(6) x U(1),
    78/6 = E6, i.e. g^2 acts trivially)."""
    import astra_line15_scan as S15
    s = tuple(s)
    if s not in _G2:
        _G2[s] = "+".join(sorted(S15._label(c) for c in S15.copy1_components(s, 2)))
    return _G2[s]


_G2: dict = {}


def dangerous(p) -> bool:
    """R473 rule: plane-3 b' = 33 for two copy-1 factors iff copy 0 is 0 mod 3 and g^2 acts
    trivially on copies 2 and 3 (both E6)."""
    return (all(x % 3 == 0 for x in p[0]) and g2_type(p[1]) == "78/6"
            and g2_type(p[2]) == "78/6")


def stage_danger(scandir: Path, outdir: Path, budget: float) -> int:
    """Net (3, 2) families of every failing copy-1 pair at the dropped points of the dangerous
    plane-3 type with db2 >= -24 (the ones that y > 0 does not exclude), as in the R400 nets
    stage; plane-3 b' of each new class."""
    import astra_line15_scan as S15
    import astra_line16_plane3 as P
    from astra_line14_pairs import pair_counts

    from strings4d.hidden_neutral_scan import (
        UntwistedData,
        chiral_weights_fast,
        net_spectrum_fast,
        weight_matrix,
    )
    mo = A._model()
    m, b1, g1, _ = mo
    tabs = {s: P.phase_table(s) for s in S15.KAC}
    unt, wm = UntwistedData(mo), weight_matrix(g1, b1)
    path = outdir / "danger.jsonl"
    done = {json.dumps([r["s1"], r["p"]]) for r in A.load_jsonl(path)}
    b3 = {(tuple(r["s1"]), tuple(r["amod"])): r["bp1"]
          for f in outdir.glob("b3_*.jsonl") for r in A.load_jsonl(f)}
    t0, n = time.time(), 0
    with path.open("a") as fh:
        for s1, p, a in A.points(scandir / "points.json"):
            d = db2_of(p)
            if d is None or d < -24 or not dangerous(p):
                continue
            key = json.dumps([list(s1), [list(x) for x in p]])
            if key in done:
                continue
            if time.time() - t0 > budget:
                break
            _, facs = A.setup_point(s1, p)
            ck = (s1, tuple(x % 3 for x in a))
            if ck not in b3:
                b3[ck] = A.copy1_values(facs, A.plane_betas_k(m, a, facs, 2))
                with (outdir / "b3_danger.jsonl").open("a") as fb:
                    fb.write(json.dumps({"s1": list(s1), "amod": list(ck[1]),
                                         "p": [list(x) for x in p], "db2": [d],
                                         "bp1": b3[ck]}) + "\n")
            fp = [(c, w) for c, w, ok in A.failing_pairs(s1, p, facs, tabs) if not ok]
            rec = {"s1": list(s1), "p": [list(x) for x in p], "db2": d, "bp3": b3[ck],
                   "amod3": list(ck[1]), "pairs": []}
            if fp:
                w = chiral_weights_fast(net_spectrum_fast(mo, a, unt), wm)
                sub = sorted({i for cw in fp for i in cw})
                pc = {(sub[c], sub[s]): nn
                      for c, s, nn, _ in pair_counts(w, [facs[i] for i in sub])}
                for c, wk in fp:
                    lc, lw = A.copy1_index(facs, c), A.copy1_index(facs, wk)
                    rec["pairs"].append([c, wk, pc.get((c, wk)), b3[ck][lc] - b3[ck][lw]])
            fh.write(json.dumps(rec) + "\n")
            fh.flush()
            n += 1
    return n


def predicted_b3(p) -> tuple:
    """R473 rule (sorted plane-3 b' of the three copy-1 factors) from the <g^2> types of
    copies 2 and 3 and copy 0 mod 3."""
    t = tuple(sorted((g2_type(p[1]), g2_type(p[2]))))
    if t == ("35/5", "35/5"):
        return (3.0, 9.0, 9.0)
    if t == ("35/5", "78/6"):
        return (5.0, 6.0, 6.0)
    if t == ("78/6", "78/6"):
        return (6.0, 33.0, 33.0) if all(x % 3 == 0 for x in p[0]) else (3.0, 6.0, 6.0)
    return ()


def rule_check(scandir: Path, outdir: Path) -> dict:
    """The R473 rule on every computed plane-3 class: the open classes of R400 and the
    dropped ones computed here."""
    rows = A.load_jsonl(scandir / "plane3_0.jsonl")
    rows += [r for f in sorted(outdir.glob("b3_*.jsonl")) for r in A.load_jsonl(f)]
    seen, ok, bad = set(), 0, []
    for r in rows:
        key = (tuple(r["s1"]), tuple(r["amod"]))
        if key in seen:
            continue
        seen.add(key)
        if tuple(sorted(r["bp1"])) == predicted_b3(r["p"]):
            ok += 1
        else:
            bad.append(r)
    return {"classes": len(seen), "agree": ok, "exceptions": bad[:5]}


def report(scandir: Path, outdir: Path) -> dict:
    pats = patterns(scandir, outdir)
    dl: dict = {}
    for r in A.load_jsonl(outdir / "delta.jsonl"):
        dl.setdefault(tuple(r["pattern"]), []).append(r["diff"])
    rows = []
    for k, e in sorted(pats.items(), key=lambda kv: -(kv[0][3] - kv[0][2])):
        diffs = dl.get(k, [])
        best = max(diffs) if diffs else None
        rows.append({"pattern": list(k), "db3": k[3] - k[2], "classes": len(e["classes"]),
                     "db2_max": e["db2"], "deltas": diffs,
                     "y_max": None if best is None else
                     round((X2 * e["db2"] + best) / (4 * math.pi), 4)})
    cls = dropped_classes(scandir)
    done = sum(len(A.load_jsonl(f)) for f in outdir.glob("b3_*.jsonl"))
    return {"dropped_classes": len(cls), "b3_done": done, "patterns": rows}


def main():
    stage, scandir, outdir = sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3])
    outdir.mkdir(parents=True, exist_ok=True)
    a = sys.argv[4:]
    if stage == "b3":
        print(stage_b3(scandir, outdir, float(a[0]) if a else 600,
                       int(a[1]) if len(a) > 1 else 0, int(a[2]) if len(a) > 2 else 1))
    elif stage == "delta":
        print(stage_delta(scandir, outdir, float(a[0]) if a else 600,
                          int(a[1]) if len(a) > 1 else 2))
    elif stage == "danger":
        print(stage_danger(scandir, outdir, float(a[0]) if a else 600))
    elif stage == "report":
        print(json.dumps(report(scandir, outdir), indent=1))
    elif stage == "rule":
        print(json.dumps(rule_check(scandir, outdir), indent=1))


if __name__ == "__main__":
    main()

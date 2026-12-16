"""R401-R404: rigid y of the three-family unprotected pairs, hypercharge and running of the
y > 0 ones.

Usage: python scripts/astra_line17_hyper.py ydelta OUTDIR [SECONDS] [SHARD] [NSHARDS]
       python scripts/astra_line17_hyper.py hyper OUTDIR [SECONDS] [LIMIT] [SHARD] [NSHARDS]
       python scripts/astra_line17_hyper.py full OUTDIR [SECONDS]
       python scripts/astra_line17_hyper.py summary OUTDIR DATA.json

Reads the stages of scripts/astra_line17_scan.py in OUTDIR.

* ydelta: for every three-family failing pair with plane-2 b'_3 - b'_2 >= -8 and plane-3
  b'_3 - b'_2 > 0, the rigid plane-3 threshold of (weak, colour) (strings4d.plane_threshold,
  truncation LMAX), once per class (s1, a mod 3, pair); y = [X2 (b'_3 - b'_2)^(2) +
  (Delta_3 - Delta_2)^(3)] / 4 pi with X2 = 2.06704 (plane 2 has the universal form
  Delta_a = X2 b'_a + U, R352/R401).
* hyper: for every pair with y > 0, the staged hypercharge search of R327 (SU(3)_c x SU(2)_w
  and every other factor unbroken, then each single factor broken), k_Y of every solution.
* full: for every determined solution: rigid plane-2 and plane-3 thresholds of
  (Y / sqrt(k_Y), SU(2), SU(3)), x and y, the R330 k_min, and the running
  (strings4d.ky_running: MSSM and SM-only, one and two loops).
Author: opus-5.5-high (2026-12-16), astra's line (#130). Note: notes/astra-line17.md.
"""

from __future__ import annotations

import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "tests"), str(ROOT / "scripts")]

import astra_line17_scan as A  # noqa: E402

X2 = 2.06704          # 2 (-log(|eta(rho)|^4 Im rho)), R352
LMAX = 2.0
ZERO = [Fraction(0)] * 24


def candidates(out: Path) -> list[dict]:
    """Three-family failing pairs with db2 >= -8 and db3 > 0 (plane-3 b' from the plane3
    stage), with the classes."""
    t3 = A.plane_table(out, 2)
    pts = {(s1, p): a for s1, p, a in A.points(out / "points.json")}
    cache_path = out / "pair1.json"
    cache = json.loads(cache_path.read_text()) if cache_path.exists() else {}
    res = []
    for s1, p, c, w, n, db2 in A.three_family_failing(out):
        a = pts[(s1, p)]
        bp3 = t3.get((s1, tuple(x % 3 for x in a)))
        if bp3 is None:
            continue
        key = json.dumps([list(s1), [list(x) for x in p], c, w])
        if key not in cache:
            _, facs = A.setup_point(s1, p)
            cache[key] = [A.copy1_index(facs, c), A.copy1_index(facs, w)]
        lc, lw = cache[key]
        res.append({"s1": list(s1), "p": [list(x) for x in p], "pair": [c, w], "net": n,
                    "db2": db2, "db3": round(bp3[lc] - bp3[lw], 6),
                    "bp3": [bp3[lw], bp3[lc]], "a3": [x % 3 for x in a],
                    "pair1": [lc, lw]})
    cache_path.write_text(json.dumps(cache))
    return res


def plane3_delta(s1, p, c, w, lmax: float = LMAX) -> list[float]:
    """Rigid plane-3 (weak, colour) thresholds, Kaplunovsky convention."""
    import astra_line16_thresholds as TH

    import strings4d.plane_threshold as PT
    mo = A._model()
    ts, facs = A.setup_point(tuple(s1), tuple(tuple(x) for x in p))
    from strings4d.hidden_shift_scan import shift_coordinates
    a = shift_coordinates(mo, ts)
    bp = A.plane_betas_k(mo[0], a, facs, 2)
    forms = TH.forms_of(facs, ZERO, c, w)[1:]
    r = PT.plane_threshold(mo[0], a, 2, forms, [4.0, 4.0], [float(bp[w]), float(bp[c])],
                           lmax=lmax)
    return [float(x) for x in r["delta_kap"]]


def stage_ydelta(out: Path, budget: float, shard: int, nshards: int) -> int:
    cands = [r for r in candidates(out) if r["db2"] >= A.BOUND2 and r["db3"] > 0
             and X2 * r["db2"] + 4.0 * r["db3"] > 0]
    classes: dict = {}
    for r in cands:
        key = json.dumps([r["s1"], r["a3"], r["pair1"]])
        classes.setdefault(key, r)
    import random
    order = sorted(classes)
    random.Random(20261216).shuffle(order)            # a bounded run is a uniform sample
    todo = A.shard_of(order, shard, nshards)
    path = out / f"ydelta_{shard}.jsonl"
    done = {json.dumps([r["s1"], r["a3"], r["pair1"]]) for r in A.load_jsonl(path)}
    t0, n = time.time(), 0
    with path.open("a") as fh:
        for key in todo:
            if key in done:
                continue
            if time.time() - t0 > budget:
                break
            r = classes[key]
            d3 = plane3_delta(r["s1"], r["p"], *r["pair"])
            rec = dict(r, delta3=[round(x, 5) for x in d3])
            rec["y"] = round((X2 * r["db2"] + d3[1] - d3[0]) / (4 * math.pi), 4)
            fh.write(json.dumps(rec) + "\n")
            fh.flush()
            n += 1
    return n


def y_table(out: Path) -> dict:
    tab = {}
    for f in sorted(out.glob("ydelta_*.jsonl")):
        for r in A.load_jsonl(f):
            tab[json.dumps([r["s1"], r["a3"], r["pair1"]])] = r
    return tab


def positive_pairs(out: Path) -> list[dict]:
    """Every candidate pair (all points, not one per class) with y > 0. y is the rigid value of
    its class when computed ("y_from": "class"); otherwise the common value of all computed
    classes with the same (b'_3 - b'_2) on both planes, if they all agree ("y_from": "db")."""
    tab = y_table(out)
    common: dict = {}
    for t in tab.values():
        common.setdefault((t["db2"], t["db3"]), set()).add(tuple(t["delta3"]))
    res = []
    for r in candidates(out):
        t = tab.get(json.dumps([r["s1"], r["a3"], r["pair1"]]))
        if t is not None:
            d3, src = t["delta3"], "class"
        elif len(common.get((r["db2"], r["db3"]), ())) == 1:
            d3, src = list(next(iter(common[(r["db2"], r["db3"])]))), "db"
        else:
            continue
        y = round((X2 * r["db2"] + d3[1] - d3[0]) / (4 * math.pi), 4)
        if y > 0:
            res.append(dict(r, delta3=d3, y=y, y_from=src))
    return res


_UNT: list = []


def hyper_search(s1, p, c, w, net, limit: int = 20000) -> dict:
    """R327 staged search: all other factors kept, then each single factor broken."""
    import astra_line14_stage2 as S2
    from astra_line14_stage2 import hypercharges

    from strings4d.hidden_neutral_scan import (
        UntwistedData,
        chiral_weights_fast,
        net_spectrum_fast,
        weight_matrix,
    )
    from strings4d.hidden_shift_scan import shift_coordinates
    from strings4d.three_family_point import anomalous_vector, dot
    mo = A._model()
    A.install_caches()
    if not _UNT:
        _UNT.append((UntwistedData(mo), weight_matrix(mo[2], mo[1])))
    unt, wm = _UNT[0]
    if not getattr(S2, "_l17_cached", False):       # one anomalous vector per spectrum
        memo: dict = {}

        def cached_anom(total, b1, g1):
            if id(total) not in memo:
                memo.clear()
                memo[id(total)] = (total, anomalous_vector(total, b1, g1))
            return memo[id(total)][1]
        S2.anomalous_vector = cached_anom
        S2._l17_cached = True
    ts, facs = A.setup_point(tuple(s1), tuple(tuple(x) for x in p))
    total = net_spectrum_fast(mo, shift_coordinates(mo, ts), unt)
    wts = chiral_weights_fast(total, wm)
    kept = [i for i in range(len(facs)) if i not in (c, w)]
    c3 = (1, 0) if net > 0 else (0, 1)
    rec = {"s1": list(s1), "p": [list(x) for x in p], "pair": [c, w], "net": net,
           "facs": [[f.copy, len(f.pos), f.rank] for f in facs], "single": {}, "sols": []}
    st, sols = hypercharges(total, facs, wts, c, w, kept, c3, limit, subspaces=True)
    rec["status"] = st
    found = [(y, det, None) for y, det in sols]
    for b in kept:
        st1, s1s = hypercharges(total, facs, wts, c, w, [i for i in kept if i != b], c3, limit,
                                subspaces=True)
        rec["single"][str(b)] = [st1, len(s1s)]
        found += [(y, det, b) for y, det in s1s]
    seen = set()
    for y, det, broken in found:
        key = tuple(str(t) for t in y)
        if key in seen:
            continue
        seen.add(key)
        rec["sols"].append({"ky": str(2 * dot(y, y)), "determined": det, "broken": broken,
                            "y": [str(t) for t in y]})
    return rec


def stage_hyper(out: Path, budget: float, limit: int, shard: int = 0, nshards: int = 1) -> int:
    import random
    pos = positive_pairs(out)
    pos.sort(key=lambda r: json.dumps([r["s1"], r["p"], r["pair"]]))
    random.Random(20261216).shuffle(pos)              # a bounded run is a uniform sample
    pos = A.shard_of(pos, shard, nshards)
    path = out / f"hyper_{shard}.jsonl"
    done = {json.dumps([r["s1"], r["p"], r["pair"]]) for f in out.glob("hyper_*.jsonl")
            for r in A.load_jsonl(f)}
    t0, n = time.time(), 0
    with path.open("a") as fh:
        for r in pos:
            key = json.dumps([r["s1"], r["p"], r["pair"]])
            if key in done:
                continue
            if time.time() - t0 > budget:
                break
            t1 = time.time()
            rec = hyper_search(r["s1"], r["p"], *r["pair"], r["net"], limit)
            rec["y_pair"] = r["y"]
            rec["y_from"] = r["y_from"]
            rec["db"] = [r["db2"], r["db3"]]
            rec["seconds"] = round(time.time() - t1, 1)
            fh.write(json.dumps(rec) + "\n")
            fh.flush()
            n += 1
    return n


def full_solution(s1, p, c, w, sol: dict, lmax: float = LMAX) -> dict:
    """Rigid thresholds of (Y / sqrt(k_Y), weak, colour) on both planes, x, y, running."""
    import astra_line16_thresholds as TH

    import strings4d.ky_running as K
    import strings4d.plane_threshold as PT
    from strings4d.hidden_shift_scan import shift_coordinates
    from strings4d.three_family_point import Factor
    mo = A._model()
    ts, facs = A.setup_point(tuple(s1), tuple(tuple(x) for x in p))
    a = shift_coordinates(mo, ts)
    y = [Fraction(t) for t in sol["y"]]
    ky = Fraction(sol["ky"])

    class UnitY(Factor):
        def __init__(self):     # noqa: D107
            import strings4d.three_family_point as TFP
            self.pos = [TFP.SCALE * 2 * np.array([float(t) for t in y]) / math.sqrt(float(ky))]
    ext = list(facs) + [UnitY()]
    forms = TH.forms_of(facs, y, c, w)
    out = {"ky": str(ky)}
    tot = np.zeros(3)
    for name, k in (("plane2", 3), ("plane3", 2)):
        bpa = A.plane_betas_k(mo[0], a, ext, k)
        bp = [float(bpa[len(facs)]), float(bpa[w]), float(bpa[c])]
        r = PT.plane_threshold(mo[0], a, k, forms, [float(ky), 4.0, 4.0], bp, lmax=lmax)
        out[name] = {"bprime": [round(x, 6) for x in bp],
                     "delta_kap": [round(float(x), 5) for x in r["delta_kap"]]}
        tot += r["delta_kap"]
    out["delta_total"] = [round(float(x), 5) for x in tot]
    out["x"] = round(float((tot[1] - tot[0]) / (4 * np.pi)), 4)
    out["y"] = round(float((tot[2] - tot[1]) / (4 * np.pi)), 4)
    out["running"] = K.both(float(ky), tuple(float(t) for t in tot))
    out["running_no_thresholds"] = K.both(float(ky))
    return out


def stage_full(out: Path, budget: float) -> int:
    import astra_line15_scan as S15
    from astra_line15_kmin import analyse
    A.install_caches()
    path = out / "full.jsonl"
    done = {json.dumps([r["s1"], r["p"], r["pair"], r["sol"]["y"]])
            for r in A.load_jsonl(path)}
    t0, n = time.time(), 0
    recs = [r for f in sorted(out.glob("hyper_*.jsonl")) for r in A.load_jsonl(f)]
    with path.open("a") as fh:
        recs = sorted(recs, key=lambda r: min((Fraction(t["ky"]) for t in r["sols"]
                                               if t["determined"]), default=99))
        for r in recs:
            first: dict = {}                    # one solution per distinct k_Y of a pair
            for sol in r["sols"]:
                if sol["determined"]:
                    first.setdefault(sol["ky"], sol)
            for sol in sorted(first.values(), key=lambda t: Fraction(t["ky"])):
                key = json.dumps([r["s1"], r["p"], r["pair"], sol["y"]])
                if key in done:
                    continue
                if time.time() - t0 > budget:
                    return n
                res = full_solution(r["s1"], r["p"], *r["pair"], sol)
                c, w = r["pair"]
                kept = [i for i in range(len(r["facs"])) if i not in (c, w, sol["broken"])]
                ts = S15.total_shift1(tuple(r["s1"]), *[tuple(x) for x in r["p"]])
                km = analyse(ts, c, w, kept, (1, 0) if r["net"] > 0 else (0, 1),
                             [Fraction(t) for t in sol["y"]], "line17")
                res["kmin"] = {k: km[k] for k in ("kmin_kept", "kmin_all_broken",
                                                   "copy_split", "em_charges")}
                fh.write(json.dumps({"s1": r["s1"], "p": r["p"], "pair": r["pair"],
                                     "net": r["net"], "sol": sol, "result": res}) + "\n")
                fh.flush()
                n += 1
    return n


def g3_type(s) -> str:
    """<g^3> algebra of an E6 copy at Kac point s: A = SU(6) x SU(2), D = SO(10) x U(1),
    E = E6 (labels of astra_line15_scan.copy1_components)."""
    import astra_line15_scan as S15
    lab = "+".join(sorted(S15._label(c) for c in S15.copy1_components(tuple(s), 3)))
    return {"3/1+35/5": "A", "45/5": "D", "78/6": "E"}[lab]


def plane2_rule(out: Path) -> dict:
    """Plane-2 b'_3 - b'_2 of every failing copy-1 pair over all plane-2 classes, keyed by
    (s1, copy-0 parity, sorted <g^3> types of copies 2 and 3): {key: {db2: number of pairs}}."""
    import astra_line16_plane3 as P
    A._model()
    res: dict = {}
    for r in A.plane_table_rows(out, 3):
        s1, p = tuple(r["s1"]), tuple(tuple(x) for x in r["p"])
        _, facs = A.setup_point(s1, p)
        odd = "odd" if any(x % 2 for x in p[0]) else "even"
        key = "".join(map(str, s1)) + " " + odd + " " + "".join(sorted(g3_type(p[1])
                                                                  + g3_type(p[2])))
        for c, w, _, _ in P.copy1_pairs(facs):
            d = res.setdefault(key, {})
            k = f"{r['bp'][c] - r['bp'][w]:g}"
            d[k] = d.get(k, 0) + 1
    return res


def summary(out: Path, path: Path):
    """Compact data for tests/data/astra_line17.json."""
    nets = [r for f in sorted(out.glob("nets*.jsonl")) for r in A.load_jsonl(f)]
    tf = A.three_family_failing(out)
    data = {"points": len(A.points(out / "points.json")),
            "plane2_classes": len(A.plane_table(out, 3)),
            "plane3_classes": len(A.plane_table(out, 2)),
            "plane2_rule": plane2_rule(out),
            "nets_points": len({json.dumps([r["s1"], r["p"]]) for r in nets}),
            "three_family_failing": [[list(s1), [list(x) for x in p], c, w, n, db2]
                                     for s1, p, c, w, n, db2 in tf],
            "candidates": candidates(out),
            "ydelta": sorted(y_table(out).values(), key=lambda r: -r["y"]),
            "hyper": [r for f in sorted(out.glob("hyper_*.jsonl")) for r in A.load_jsonl(f)],
            "full": A.load_jsonl(out / "full.jsonl")}
    path.write_text(json.dumps(data, indent=0) + "\n")
    return {k: (len(v) if isinstance(v, list | dict) else v) for k, v in data.items()}


def main():
    stage, out = sys.argv[1], Path(sys.argv[2])
    if stage == "summary":
        print(summary(out, Path(sys.argv[3])))
        return
    budget = float(sys.argv[3]) if len(sys.argv) > 3 else 600
    if stage == "ydelta":
        shard = int(sys.argv[4]) if len(sys.argv) > 4 else 0
        nshards = int(sys.argv[5]) if len(sys.argv) > 5 else 1
        print(stage_ydelta(out, budget, shard, nshards))
    elif stage == "hyper":
        print(stage_hyper(out, budget, int(sys.argv[4]) if len(sys.argv) > 4 else 20000,
                          int(sys.argv[5]) if len(sys.argv) > 5 else 0,
                          int(sys.argv[6]) if len(sys.argv) > 6 else 1))
    elif stage == "full":
        print(stage_full(out, budget))


if __name__ == "__main__":
    main()

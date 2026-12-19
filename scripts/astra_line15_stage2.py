"""R327-R328: hypercharge search and unification screen for the copy-1 split pairs.

Usage: python scripts/astra_line15_stage2.py SCANDIR [SECONDS] [LIMIT] [SAMPLE]
       python scripts/astra_line15_stage2.py summary SCANDIR DATA.json
Reads SCANDIR/spec.pkl (scripts/astra_line15_scan.py). For every copy-1 pair (SU(3) c, SU(2) w)
split under <g^3> with |net (3, 2)| = 3, writes one JSON line to SCANDIR/stage2.jsonl:
  * the staged hypercharge search of R115/R247 (SU(3)_c x SU(2)_w and every other factor
    unbroken, Y orthogonal to the anomalous U(1)): status, k_Y = 2 y.y of each solution and
    whether it is fully determined;
  * the <g^3> / <g^2> components of colour and weak (R231), and their b' of plane 2 and
    plane 3 ("b_cw", order (SU(2), SU(3)); exact, needs no hypercharge; the eleven N = 2
    sectors (string_thresholds.plane_betas) take ~25 s a point, so only at points with a
    hypercharge and at the first SAMPLE points (default 3) of every s1 in spec.pkl order);
  * for every distinct determined y: the b' of plane 2 and plane 3 for
    (Y / sqrt(k_Y), SU(2), SU(3)) from the 35 orbifold sectors (R230), the one-loop MSSM
    prediction without and with the reference thresholds (X = 2.07, R233), and the geometric
    fit of R248 (needed x, y and the X_2, X_3 that would give them).
Author: opus-5.5-high (2026-12-16), astra's line (#130).
"""

import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "tests"), str(ROOT / "scripts")]

import astra_line15_scan as S15  # noqa: E402
from astra_line14_screen import X_REF, geometric_fit  # noqa: E402
from astra_line14_stage2 import frames, hypercharges  # noqa: E402

import strings4d.gauge_running as G  # noqa: E402
import strings4d.string_thresholds as T  # noqa: E402
import strings4d.three_family_point as TFP  # noqa: E402
from strings4d.hidden_neutral_scan import chiral_weights_fast, weight_matrix  # noqa: E402
from strings4d.hidden_shift_scan import shift_coordinates  # noqa: E402
from strings4d.niemeier_e6_shift import unbroken_factors  # noqa: E402
from strings4d.three_family_point import Factor, dot  # noqa: E402
from test_three_family_shift import model  # noqa: E402

ZERO = [Fraction(0)] * 24
_NEEDED: dict = {}


def _fit(sol):
    """astra_line14_screen.geometric_fit with ky_needed cached per k_Y (it solves a 2 x 2
    nonlinear system; a point can carry a hundred solutions with the same k_Y)."""
    ky = Fraction(sol["ky"])
    if ky not in _NEEDED:
        _NEEDED[ky] = G.ky_needed(float(ky)) if ky <= 12 else None
    orig = G.ky_needed
    G.ky_needed = lambda _k, *a, **kw: _NEEDED[ky]
    try:
        return geometric_fit(sol, ky)
    finally:
        G.ky_needed = orig


class UnitY:
    """Stands in for a factor in string_thresholds._q2_factory: its column is
    (al.p)^2 / 4 = (y.p)^2 / k_Y with al = 2 y / sqrt(k_Y)."""

    def __init__(self, y, ky):     # noqa: D107
        self.pos = [TFP.SCALE * 2 * np.array([float(t) for t in y]) / math.sqrt(float(ky))]


def n2_screen(m, ts, facs, colour, weak, y):
    res = {}
    for k in (3, 2):
        comps = T.n2_gauge_components(m, ts / 6, k, facs, y)
        cc = next(cp for cp in comps if colour in cp["contains"])
        cw = next(cp for cp in comps if weak in cp["contains"])
        res[f"g{k}"] = {"colour": [cc["dim"], cc["rank"]], "weak": [cw["dim"], cw["rank"]],
                        "same": cc is cw}
    return res


def stage2_point(s1, p, total, limit=20000, single=True, betas=True) -> list[dict]:
    mo = model()
    m, b1, g1, _ = mo
    ts = S15.total_shift1(s1, *p)
    facs = [Factor(c, rs) for c, rs in unbroken_factors(m, ts / 6)]
    w = chiral_weights_fast(total, weight_matrix(g1, b1))
    split = S15.split_pairs(facs, s1)
    recs, jobs = [], []
    from astra_line14_pairs import pair_counts
    for c, s, n, _ in pair_counts(w, facs):
        if (c, s) not in split or abs(n) != 3:
            continue
        kept = [i for i in range(len(facs)) if i not in (c, s)]
        status, sols = hypercharges(total, facs, w, c, s, kept, (1, 0) if n > 0 else (0, 1),
                                    limit, subspaces=True)
        rec = {"s1": list(s1), "p": [list(x) for x in p], "pair": [c, s], "net": n,
               "facs": [[f.copy, len(f.pos), f.rank] for f in facs], "status": status,
               "sols": []}
        found = [(y, det, None) for y, det in sols]
        if single:
            rec["single"] = {}
            for b in kept:
                st1, sols1 = hypercharges(total, facs, w, c, s, [i for i in kept if i != b],
                                          (1, 0) if n > 0 else (0, 1), limit, subspaces=True)
                rec["single"][str(b)] = [st1, len(sols1)]
                found += [(y, det, b) for y, det in sols1]
        seen = set()
        for y, det, broken in found:
            key = tuple(str(t) for t in y)
            if key in seen:
                continue
            seen.add(key)
            rec["sols"].append({"ky": str(2 * dot(y, y)), "determined": det, "broken": broken,
                                "y": [str(t) for t in y]})
            if det:
                jobs.append((rec, rec["sols"][-1], y))
        rec["n2"] = n2_screen(m, ts, facs, c, s, found[0][0] if found else ZERO)
        recs.append(rec)
    if recs and (betas or jobs):
        a = shift_coordinates(mo, ts)
        ext = list(facs) + [UnitY(y, 2 * dot(y, y)) for *_, y in jobs]
        pc = T.plane_betas(m, a, ext, ZERO)
        for rec in recs:                       # colour and weak alone, with or without a Y
            c, s = rec["pair"]
            rec["b_cw"] = {key: [round(float(pc[name][i]), 6) for i in (s, c)]
                           for name, key in (("plane2", "bp2"), ("plane3", "bp3"))}
        for col, (rec, sol, _y) in enumerate(jobs, start=len(facs)):
            c, s = rec["pair"]
            idx = [col, s, c]                                    # (Y, SU(2), SU(3))
            for name, key in (("plane2", "bp2"), ("plane3", "bp3")):
                sol[key] = [round(float(pc[name][i]), 6) for i in idx]
            ky = float(Fraction(sol["ky"]))
            r0 = G.ky_prediction(ky)
            r1 = G.ky_prediction(ky, delta=tuple(T.dkl_delta(sol["bp2"], sol["bp3"],
                                                            X_REF, X_REF)))
            sol["no_thresholds"] = [round(float(r0[k]), 4) for k in ("sin2", "alpha_s",
                                                                     "alpha_u_inv")]
            sol["thresholds_xref"] = [round(float(r1[k]), 4) for k in ("sin2", "alpha_s",
                                                                       "alpha_u_inv")]
            sol["fit"] = _fit(sol)
    return recs


def summary(scan: Path, out: Path):
    """Compact data: per s1 the number of y0 = 0 points scanned and of three-family split
    pairs, and every stage-2 record."""
    recs = [json.loads(x) for x in (scan / "scan.jsonl").read_text().splitlines()]
    per = {}
    for r in recs:
        k = "".join(map(str, r["s1"]))
        d = per.setdefault(k, {"points": 0, "y0zero": 0, "hit_points": 0, "hits": 0,
                               "net_split": {}})
        d["points"] += 1
        d["y0zero"] += not any(r["p"][0])
        d["hit_points"] += bool(r["hit"])
        d["hits"] += len(r["hit"])
        for c, s, n, _ in r["pairs"]:
            if [c, s] in r["split"]:
                d["net_split"][str(abs(n))] = d["net_split"].get(str(abs(n)), 0) + 1
    st = []
    if (scan / "stage2.jsonl").exists():
        st = [json.loads(x) for x in (scan / "stage2.jsonl").read_text().splitlines()]
    out.write_text(json.dumps({"per_s1": per, "stage2": st}, indent=0) + "\n")
    return len(recs), len(st)


def main():
    TFP.SCALE = S15.FINE_SCALE
    if sys.argv[1] == "summary":
        print(summary(Path(sys.argv[2]), Path(sys.argv[3])))
        return
    scan = Path(sys.argv[1])
    budget = float(sys.argv[2]) if len(sys.argv) > 2 else 1500
    limit = int(sys.argv[3]) if len(sys.argv) > 3 else 20000
    sample = int(sys.argv[4]) if len(sys.argv) > 4 else 3
    t0 = time.time()
    out = scan / "stage2.jsonl"
    done, nb = set(), {}
    if out.exists():
        for x in out.read_text().splitlines():
            r = json.loads(x)
            done.add(json.dumps([r["s1"], r["p"]]))
            if "b_cw" in r:
                nb.setdefault(str(r["s1"]), set()).add(json.dumps(r["p"]))
    with out.open("a") as fh:
        for s1, p, total in frames(scan / "spec.pkl"):
            key = json.dumps([list(s1), [list(x) for x in p]])
            if key in done:
                continue
            if time.time() - t0 > budget:
                break
            k1 = str(list(s1))
            recs = stage2_point(s1, p, total, limit, betas=len(nb.get(k1, ())) < sample)
            for rec in recs:
                if "b_cw" in rec:
                    nb.setdefault(k1, set()).add(json.dumps(rec["p"]))
                fh.write(json.dumps(rec) + "\n")
            fh.flush()
            done.add(key)


if __name__ == "__main__":
    main()

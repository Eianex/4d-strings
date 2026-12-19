"""R354: three-family pairs at SU(3)^3 points whose plane-3 threshold is not protected.

Usage: python scripts/astra_line16_nonuniversal.py OUTDIR [SECONDS] [SEED]

For the three SU(3)^3 copy-1 shifts (000100, 000103, 300100), the level-matched points
(s0, s2, s3) where the glue-phase criterion of astra_line16_plane3 fails for at least one copy-1
(SU(3), SU(2)) pair (no lattice symmetry forces equal colour and weak plane-3 thresholds), in a
shuffled order (seed), round robin over the three shifts, with a time budget. Each point: the
net (3, 2) count of every copy-1 pair (as in astra_line15_scan), the criterion per pair, and for
pairs with |net| = 3 and failing criterion the exact plane-2 and plane-3 b' of weak and colour
(string_thresholds.plane_betas). One JSON line per point in OUTDIR/points.jsonl. Resumable.
Author: opus-5.5-high (2026-12-16), astra's line (#130).
"""

import json
import random
import sys
import time
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "tests"), str(ROOT / "scripts")]

import astra_line15_scan as S15  # noqa: E402
import astra_line16_plane3 as P  # noqa: E402
from astra_line14_pairs import pair_counts  # noqa: E402

import strings4d.string_thresholds as T  # noqa: E402
import strings4d.three_family_point as TFP  # noqa: E402
from strings4d.hidden_neutral_scan import (  # noqa: E402
    UntwistedData,
    chiral_weights_fast,
    net_spectrum_fast,
    weight_matrix,
)
from strings4d.hidden_shift_scan import shift_coordinates  # noqa: E402
from strings4d.niemeier_e6_shift import unbroken_factors  # noqa: E402
from strings4d.three_family_point import Factor  # noqa: E402
from test_three_family_shift import model  # noqa: E402

SU3CUBED = [(0, 0, 0, 1, 0, 0), (0, 0, 0, 1, 0, 3), (3, 0, 0, 1, 0, 0)]


def failing_points(seed: int = 20261216) -> list[tuple]:
    tabs = {s: P.phase_table(s) for s in S15.KAC}
    lists = []
    for s1 in SU3CUBED:
        links = [P.link_phases(s1, 0, 0), P.link_phases(s1, 1, 0)]
        pts = [p for p in S15.level_matched_points1([float(x) for x in S15.root_coords(s1)])
               if not all(P.criterion(lk, tabs[p[1]], tabs[p[2]]) for lk in links)]
        pts.sort()
        random.Random(seed).shuffle(pts)
        lists.append([(s1, p) for p in pts])
    return [x for tup in zip(*lists, strict=False) for x in tup], tabs


def main():
    TFP.SCALE = S15.FINE_SCALE
    out = Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=True)
    budget = float(sys.argv[2]) if len(sys.argv) > 2 else 600
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else 20261216
    t0 = time.time()
    order, tabs = failing_points(seed)
    mo = model()
    m, b1, g1, _ = mo
    unt, wm = UntwistedData(mo), weight_matrix(g1, b1)
    fj = out / "points.jsonl"
    done = set()
    if fj.exists():
        done = {json.dumps([json.loads(x)["s1"], json.loads(x)["p"]])
                for x in fj.read_text().splitlines()}
    with fj.open("a") as fh:
        for s1, p in order:
            key = [list(s1), [list(x) for x in p]]
            if json.dumps(key) in done:
                continue
            if time.time() - t0 > budget:
                break
            ts = S15.total_shift1(s1, *p)
            a = shift_coordinates(mo, ts)
            total = net_spectrum_fast(mo, a, unt)
            facs = [Factor(c, rs) for c, rs in unbroken_factors(m, ts / 6)]
            w = chiral_weights_fast(total, wm)
            pc = {(c, s): n for c, s, n, _ in pair_counts(w, facs)}
            rec = {"s1": key[0], "p": key[1], "pairs": []}
            need_b = False
            for c, s, rc, rw in P.copy1_pairs(facs):
                crit = bool(P.criterion(P.link_phases_roots(s1, rc, rw), tabs[p[1]], tabs[p[2]]))
                n = pc.get((c, s))
                rec["pairs"].append([c, s, n, crit])
                need_b |= (not crit) and n is not None and abs(n) == 3
            if need_b:
                pb = T.plane_betas(m, a, facs, [Fraction(0)] * 24)
                rec["bp2"] = [round(float(x), 6) for x in pb["plane2"]]
                rec["bp3"] = [round(float(x), 6) for x in pb["plane3"]]
            fh.write(json.dumps(rec) + "\n")
            fh.flush()


if __name__ == "__main__":
    main()

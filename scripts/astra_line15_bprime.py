"""R328: b' of colour and weak in plane 2 and plane 3 at the three-family split pairs.

Usage: python scripts/astra_line15_bprime.py SCANDIR OUT.jsonl [SECONDS] [PER_S1] [S1 ...]
For the first PER_S1 hit points of each given s1 (default: the three root-lattice shifts, whose
<g^2> is SU(3)^3 with colour and weak in different factors) in spec.pkl order, the exact b' of
the colour SU(3) and the weak SU(2) in plane 2 (<g^3>) and plane 3 (<g^2>) from the eleven N = 2
sectors (string_thresholds.plane_betas). One JSON line per pair. Resumable.
Author: opus-5.5-high (2026-12-16), astra's line (#130).
"""

import json
import sys
import time
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "tests"), str(ROOT / "scripts")]

import astra_line15_scan as S15  # noqa: E402
from astra_line14_pairs import pair_counts  # noqa: E402
from astra_line14_stage2 import frames  # noqa: E402

import strings4d.string_thresholds as T  # noqa: E402
import strings4d.three_family_point as TFP  # noqa: E402
from strings4d.hidden_neutral_scan import chiral_weights_fast, weight_matrix  # noqa: E402
from strings4d.hidden_shift_scan import shift_coordinates  # noqa: E402
from strings4d.niemeier_e6_shift import unbroken_factors  # noqa: E402
from strings4d.three_family_point import Factor  # noqa: E402
from test_three_family_shift import model  # noqa: E402

ROOT_LATTICE = [(0, 0, 0, 1, 0, 0), (0, 0, 0, 1, 0, 3), (3, 0, 0, 1, 0, 0)]


def main():
    TFP.SCALE = S15.FINE_SCALE
    scan, outp = Path(sys.argv[1]), Path(sys.argv[2])
    budget = float(sys.argv[3]) if len(sys.argv) > 3 else 1500
    per = int(sys.argv[4]) if len(sys.argv) > 4 else 5
    want = [tuple(int(c) for c in a) for a in sys.argv[5:]] or ROOT_LATTICE
    t0 = time.time()
    mo = model()
    m, b1, g1, _ = mo
    wm = weight_matrix(g1, b1)
    done, count = set(), {}
    if outp.exists():
        for x in outp.read_text().splitlines():
            r = json.loads(x)
            k = json.dumps([r["s1"], r["p"]])
            if k not in done:
                count[str(r["s1"])] = count.get(str(r["s1"]), 0) + 1
            done.add(k)
    with outp.open("a") as fh:
        for s1, p, total in frames(scan / "spec.pkl"):
            if tuple(s1) not in want or count.get(str(list(s1)), 0) >= per:
                continue
            key = json.dumps([list(s1), [list(x) for x in p]])
            if key in done:
                continue
            if time.time() - t0 > budget:
                break
            ts = S15.total_shift1(s1, *p)
            facs = [Factor(c, rs) for c, rs in unbroken_factors(m, ts / 6)]
            w = chiral_weights_fast(total, wm)
            split = S15.split_pairs(facs, s1)
            pc = T.plane_betas(m, shift_coordinates(mo, ts), facs, [Fraction(0)] * 24)
            for c, s, n, _ in pair_counts(w, facs):
                if (c, s) in split and abs(n) == 3:
                    fh.write(json.dumps({"s1": list(s1), "p": [list(x) for x in p],
                                         "pair": [c, s], "net": n,
                                         "bp2": [round(float(pc["plane2"][i]), 6) for i in (s, c)],
                                         "bp3": [round(float(pc["plane3"][i]), 6) for i in (s, c)]})
                             + "\n")
            fh.flush()
            count[str(list(s1))] = count.get(str(list(s1)), 0) + 1


if __name__ == "__main__":
    main()

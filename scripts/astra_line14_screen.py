"""R248: unification screen of the new three-family pairs that admit a hypercharge.

Usage: python scripts/astra_line14_screen.py DATA.json OUT.jsonl [SECONDS]
       python scripts/astra_line14_screen.py summary OUT.jsonl SCREEN.json
For every pair of tests/data/astra_line14_pairs.json with a hypercharge (every other factor
unbroken), recomputes the spectrum and the staged search (keeping only fully determined
solutions, distinct y), then from the 35 orbifold sectors (R230) the massless b and the b' of
plane 2 (<g^3>) and plane 3 (<g^2>) for colour, weak and the unit-normalised Y / sqrt(k_Y),
and the one-loop MSSM prediction (sin^2 theta_W, alpha_s) with k_Y, without string thresholds
and with Delta = b'_2 X_2 + b'_3 X_3 at the reference X = 2.07 (R233). One JSON line per
(pair, y). Resumable. Author: opus-5.5-high (2026-12-16), astra's line (#130).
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

from astra_line14_stage2 import hypercharges, n2_screen  # noqa: E402

import strings4d.gauge_running as G  # noqa: E402
import strings4d.string_thresholds as T  # noqa: E402
from strings4d.hidden_neutral_scan import (  # noqa: E402
    UntwistedData,
    chiral_weights_fast,
    net_spectrum_fast,
    weight_matrix,
)
from strings4d.hidden_shift_scan import shift_coordinates  # noqa: E402
from strings4d.niemeier_e6_shift import unbroken_factors  # noqa: E402
from strings4d.three_family_point import Factor, dot  # noqa: E402
from test_copy0_shift_scan import model, total_shift  # noqa: E402

X_REF = 2.07
ZERO = [Fraction(0)] * 24


class _UnitY:
    """Stands in for a factor in string_thresholds._q2_factory: its column is
    (al.p)^2 / 4 = (y.p)^2 / k_Y with al = 2 y / sqrt(k_Y)."""

    def __init__(self, y, ky):     # noqa: D107
        self.pos = [6 * 2 * np.array([float(t) for t in y]) / math.sqrt(float(ky))]


def parse(key):
    return tuple(tuple(int(c) for c in t) for t in key.split("/"))


def screen_point(p, pairs, unt, wm):
    mo = model()
    m = mo[0]
    total = net_spectrum_fast(mo, shift_coordinates(mo, total_shift(*p)), unt)
    facs = [Factor(c, rs) for c, rs in unbroken_factors(m, total_shift(*p) / 6)]
    w = chiral_weights_fast(total, wm)
    jobs = []
    for c, s, net in pairs:
        kept = [i for i in range(len(facs)) if i not in (c, s)]
        _, sols = hypercharges(total, facs, w, c, s, kept, (1, 0) if net > 0 else (0, 1),
                               20000, subspaces=True)
        seen = set()
        for y, det in sols:
            key = tuple(str(t) for t in y)
            if key in seen:
                continue
            seen.add(key)
            jobs.append((c, s, net, y, det))
    ext = list(facs) + [_UnitY(y, 2 * dot(y, y)) for *_, y, det in jobs if det]
    sb = T.sector_betas(m, shift_coordinates(mo, total_shift(*p)), ext, ZERO)
    pc = T.plane_coefficients(sb)
    out = []
    col = len(facs)
    for c, s, net, y, det in jobs:
        ky = 2 * dot(y, y)
        rec = {"p": "/".join("".join(map(str, t)) for t in p), "pair": [c, s], "net": net,
               "ky": str(ky), "determined": det, "y": [str(t) for t in y],
               "n2": n2_screen(m, p, facs, c, s, y)}
        if det:
            idx = [col, s, c]                                # (Y, SU(2), SU(3))
            col += 1
            for name in ("total", "plane2", "plane3"):
                rec["b" if name == "total" else "bp" + name[-1]] = [
                    round(float(pc[name][i]), 6) for i in idx]
            r0 = G.ky_prediction(float(ky))
            d = T.dkl_delta(rec["bp2"], rec["bp3"], X_REF, X_REF)
            r1 = G.ky_prediction(float(ky), delta=tuple(d))
            rec["no_thresholds"] = [round(float(r0[k]), 4) for k in ("sin2", "alpha_s",
                                                                     "alpha_u_inv")]
            rec["thresholds_xref"] = [round(float(r1[k]), 4) for k in ("sin2", "alpha_s",
                                                                       "alpha_u_inv")]
        out.append(rec)
    return out


def geometric_fit(rec, ky):
    """Needed (x, y) for k_Y (gauge_running.ky_needed) and the X_2, X_3 of the geometric
    analogue Delta = b'_2 X_2 + b'_3 X_3 that would give them: [x, y, X_2, X_3] (X None if
    the 2 x 2 system is singular). (Y, SU(2), SU(3)) order as in the records."""
    if ky > 12:
        return None                          # far outside the range of interest
    x, y = G.ky_needed(float(ky))
    p2, p3 = rec["bp2"], rec["bp3"]
    a = np.array([[p2[1] - p2[0], p3[1] - p3[0]], [p2[2] - p2[1], p3[2] - p3[1]]]) / (4 * math.pi)
    if abs(np.linalg.det(a)) < 1e-9:
        return [round(x, 3), round(y, 3), None, None]
    x2, x3 = np.linalg.solve(a, [x, y])
    return [round(x, 3), round(y, 3), round(float(x2), 3), round(float(x3), 3)]


def summary(src: Path, out: Path):
    recs = [json.loads(x) for x in src.read_text().splitlines()]
    rows = []
    for r in sorted(recs, key=lambda r: (r["p"], r["pair"], Fraction(r["ky"]))):
        row = {k: r[k] for k in ("p", "pair", "net", "ky", "determined")}
        row["g3"] = [r["n2"]["g3"]["colour"][0], r["n2"]["g3"]["weak"][0], r["n2"]["g3"]["same"]]
        if r["determined"]:
            row.update({k: r[k] for k in ("b", "bp2", "bp3", "no_thresholds", "thresholds_xref")})
            row["fit"] = geometric_fit(r, Fraction(r["ky"]))
        if row not in rows:
            rows.append(row)
    out.write_text(json.dumps(rows, indent=0) + "\n")
    return len(recs), len(rows)


def main():
    if sys.argv[1] == "summary":
        print(summary(Path(sys.argv[2]), Path(sys.argv[3])))
        return
    data = json.loads(Path(sys.argv[1]).read_text())
    outp = Path(sys.argv[2])
    budget = float(sys.argv[3]) if len(sys.argv) > 3 else 3000
    t0 = time.time()
    mo = model()
    unt, wm = UntwistedData(mo), weight_matrix(mo[2], mo[1])
    done = set()
    if outp.exists():
        done = {json.loads(x)["p"] for x in outp.read_text().splitlines()}
    todo = []
    for key, v in sorted(data["points"].items()):
        prs = [(r[0], r[1], r[4]) for r in v["pairs"] if len(r) > 7 and r[7]]
        if prs and key not in done:
            todo.append((key, prs))
    with outp.open("a") as fh:
        for key, prs in todo:
            if time.time() - t0 > budget:
                break
            for rec in screen_point(parse(key), prs, unt, wm):
                fh.write(json.dumps(rec) + "\n")
            fh.flush()


if __name__ == "__main__":
    main()

"""Whole scan of the 16172 hidden shifts (R114, stage 1): net quark doublets (s, t) per point.

Usage: python scripts/hidden_neutral_scan.py WORKER NWORKERS OUTDIR
Writes OUTDIR/st-WORKER.jsonl (one line per point: s0, s2, s3, s, t) and, for points with
|s| = 3 or |t| = 3, OUTDIR/spec-WORKER.pkl (appended frames (point, net spectrum), for stage 2).
Resumable.
Author: opus-5.5-high (2026-12-15), astra's line (#130).
"""

import json
import pickle
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "tests")]

from strings4d.hidden_neutral_scan import (  # noqa: E402
    UntwistedData,
    families_fast,
    net_spectrum_fast,
    vis_matrix,
)
from strings4d.hidden_shift_scan import shift_coordinates  # noqa: E402
from test_copy0_shift_scan import level_matched_points, model, total_shift  # noqa: E402
from test_left_completion import PERM  # noqa: E402
from test_orbit_twist import G  # noqa: E402
from test_other_completions import ORDER_SIX, rows_for  # noqa: E402


def main():
    worker, nworkers, out = int(sys.argv[1]), int(sys.argv[2]), Path(sys.argv[3])
    out.mkdir(parents=True, exist_ok=True)
    mo = model()
    _, b1, g1, _ = mo
    unt = UntwistedData(mo)
    vis = vis_matrix(g1, b1, PERM, G, rows_for(ORDER_SIX))
    pts = sorted(level_matched_points())[worker::nworkers]
    fst, fsp = out / f"st-{worker}.jsonl", out / f"spec-{worker}.pkl"
    done = set()
    if fst.exists():
        done = {tuple(tuple(x) for x in json.loads(line)[:3]) for line in fst.open()}
    with fst.open("a") as fh:
        for p in pts:
            if p in done:
                continue
            a = shift_coordinates(mo, total_shift(*p))
            total = net_spectrum_fast(mo, a, unt)
            s, t = families_fast(total, vis)
            if abs(s) == 3 or abs(t) == 3:
                with fsp.open("ab") as fp:      # one pickle frame per point
                    pickle.dump((p, total), fp)
            fh.write(json.dumps([list(p[0]), list(p[1]), list(p[2]), s, t]) + "\n")
            fh.flush()


if __name__ == "__main__":
    main()

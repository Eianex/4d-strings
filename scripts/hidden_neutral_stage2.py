"""R114 stage 2: hidden neutrality and hypercharge at every candidate three-family point.

Usage: python scripts/hidden_neutral_stage2.py SCANDIR WORKER NWORKERS [MAX_CHARGED [LIMIT]]
Reads the spec-*.pkl frames of scripts/hidden_neutral_scan.py (points with |s| = 3 or |t| = 3)
and writes SCANDIR/stage2-WORKER.jsonl: hidden factors and the coloured left-handed irreps with
hidden non-abelian charge. For points with at most MAX_CHARGED such irreps (default -1: none
searched), and for each SU(2) with 3 net quark doublets, it runs the staged hypercharge search
with every hidden group unbroken and with every hidden group broken (the most general Y: a
solution with some hidden groups unbroken is also one with all of them broken).
Author: opus-5.5-high (2026-12-15), astra's line (#130).
"""

import json
import pickle
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "tests")]

from strings4d.hidden_neutral_scan import coloured_hidden_content, staged_search  # noqa: E402
from strings4d.niemeier_e6_shift import unbroken_factors  # noqa: E402
from strings4d.three_family_point import (  # noqa: E402
    Affine,
    Factor,
    anomalous_vector,
    charge,
    classify,
    dot,
    sm_states,
    u1_basis,
)
from test_copy0_shift_scan import model, total_shift  # noqa: E402


def frames(path):
    with path.open("rb") as fh:
        while True:
            try:
                yield pickle.load(fh)
            except (EOFError, pickle.UnpicklingError):
                return


def search(total, facs, w, colour, weak, hidden, limit):
    _, b1, g1, _ = model()
    keep = [facs[colour], facs[weak]] + [facs[h] for h in hidden]
    ys = u1_basis(b1, keep)
    base = Affine(len(ys)).add([dot(anomalous_vector(total, b1, g1), y) for y in ys],
                               Fraction(0))
    st = sm_states(w, facs, colour, weak, ys)
    if not all(lab in ((0, 0), (1, 0), (0, 1)) and wd in (1, 2) for lab, wd, _, _ in st):
        return "exotic-class", None
    cls = classify(st, (0, 1))
    forms = [[charge(x, y) for y in ys] for *_, x in cls]
    try:
        sols, stats = staged_search(cls, forms, base, limit=limit)
    except RuntimeError:
        return "limit", None
    return len(sols), stats


def main():
    scan, worker, nw = Path(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    maxc = int(sys.argv[4]) if len(sys.argv) > 4 else -1
    limit = int(sys.argv[5]) if len(sys.argv) > 5 else 200000
    m, b1, g1, _ = model()
    pts = []
    for f in sorted(scan.glob("spec-*.pkl")):
        pts += list(frames(f))
    pts.sort(key=lambda x: x[0])
    out = scan / (f"stage2-{worker}.jsonl" if maxc < 0 else f"search-{worker}.jsonl")
    done = {json.dumps(json.loads(line)["p"]) for line in out.open()} if out.exists() else set()
    from strings4d.hidden_neutral_scan import (
        chiral_weights_fast,
        families_fast,
        vis_matrix,
        weight_matrix,
    )
    from test_copy0_shift_scan import run  # noqa: F401  (model cache warm-up)
    from test_left_completion import PERM
    from test_orbit_twist import G
    from test_other_completions import ORDER_SIX, rows_for
    vis = vis_matrix(g1, b1, PERM, G, rows_for(ORDER_SIX))
    wm = weight_matrix(g1, b1)
    with out.open("a") as fh:
        for p, total in pts[worker::nw]:
            key = [list(x) for x in p]
            if json.dumps(key) in done:
                continue
            s, t = families_fast(total, vis)
            facs = [Factor(c, rs) for c, rs in unbroken_factors(m, total_shift(*p) / 6)]
            vis_idx = [i for i, f in enumerate(facs) if f.copy == 1]
            colour = next(i for i in vis_idx if len(facs[i].pos) == 3)
            sw, tw = [i for i in vis_idx if len(facs[i].pos) == 1]
            hidden = [i for i, f in enumerate(facs) if f.copy != 1]
            w = chiral_weights_fast(total, wm)
            ch = coloured_hidden_content(w, facs, colour, hidden)
            charged = sum(n for (_, dims), n in ch.items() if any(d > 1 for d in dims))
            rec = {"p": key, "st": [s, t],
                   "hidden": [[facs[i].copy, len(facs[i].pos), facs[i].rank] for i in hidden],
                   "coloured": sum(ch.values()), "coloured_hidden_charged": charged,
                   "search": {}}
            if charged > maxc:
                if maxc >= 0:
                    continue
            else:
                for name, weak, fam in (("s", sw, s), ("t", tw, t)):
                    if abs(fam) != 3:
                        continue
                    kept = search(total, facs, w, colour, weak, tuple(hidden), limit)
                    broken = search(total, facs, w, colour, weak, (), limit)
                    rec["search"][name] = {"all_kept": kept[0], "all_broken": broken[0],
                                           "stats_broken": broken[1]}
            fh.write(json.dumps(rec) + "\n")
            fh.flush()


if __name__ == "__main__":
    main()

"""R246-R247 stage 2: hypercharge search and N = 2 screen for the new three-family pairs.

Usage: python scripts/astra_line14_stage2.py SCANDIR [SECONDS] [LIMIT] [SINGLE] [ONLY]
ONLY: 'samecopy' restricts to pairs with colour and weak in one hidden copy.
Reads SCANDIR/spec.pkl (scripts/astra_line14_pairs.py) and, for every pair (SU(3) factor c,
SU(2) factor w) with |net (3, 2)| = 3 that is not the visible one, writes one JSON line to
SCANDIR/stage2.jsonl with:
  * the staged hypercharge search (R115) with SU(3)_c, SU(2)_w and every other factor unbroken
    ("kept"), Y orthogonal to the anomalous U(1): number of solutions and their k_Y = 2 y.y
    (lattice form); with SINGLE = 1 also the same search with one other factor allowed to
    break, for each other factor (the search with every factor broken is out of reach: it did
    not finish in 15 min for one pair);
  * the components of the <g^3> (plane 2) and <g^2> (plane 3) N = 2 gauge algebras (R231) that
    contain c and w, and whether they are the same component.
Author: opus-5.5-high (2026-12-16), astra's line (#130).
"""

import json
import pickle
import sys
import time
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "tests"), str(ROOT / "scripts")]

from astra_line14_pairs import pair_counts  # noqa: E402

import strings4d.string_thresholds as T  # noqa: E402
from strings4d.hidden_neutral_scan import (  # noqa: E402
    chiral_weights_fast,
    moment_cuts,
    staged_search,
    weight_matrix,
)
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


def hypercharges(total, facs, w, colour, weak, kept, colour3, limit, subspaces=False):
    """(status, [y]) of the staged search with SU(3)_c x SU(2)_w x `kept` unbroken (with
    subspaces=True, [(y, fully determined)]: a solution subspace of positive dimension has a
    k_Y that depends on the point chosen in it)."""
    _, b1, g1, _ = model()
    ys = u1_basis(b1, [facs[colour], facs[weak]] + [facs[h] for h in kept])
    base = Affine(len(ys)).add([dot(anomalous_vector(total, b1, g1), y) for y in ys],
                               Fraction(0))
    st = sm_states(w, facs, colour, weak, ys)
    if not all(lab in ((0, 0), (1, 0), (0, 1)) and wd in (1, 2) for lab, wd, _, _ in st):
        return "exotic-class", []
    cls = classify(st, colour3)
    forms = [[charge(x, y) for y in ys] for *_, x in cls]
    base = moment_cuts(base, cls, forms)        # necessary first-moment equations (R115)
    if base is None:
        return 0, []
    try:
        sols, _ = staged_search(cls, forms, base, limit=limit)
    except RuntimeError:
        return "limit", []
    out = []
    for aff in sols:
        c = aff.point()
        y = [sum((ci * v[j] for ci, v in zip(c, ys, strict=True)), Fraction(0))
             for j in range(24)]
        out.append((y, len(aff.rows) == aff.n) if subspaces else y)
    return len(sols), out


def n2_screen(m, p, facs, colour, weak, y):
    shift = total_shift(*p) / 6
    res = {}
    for k in (3, 2):
        comps = T.n2_gauge_components(m, shift, k, facs, y)
        cc = next(cp for cp in comps if colour in cp["contains"])
        cw = next(cp for cp in comps if weak in cp["contains"])
        res[f"g{k}"] = {"colour": [cc["dim"], cc["rank"]], "weak": [cw["dim"], cw["rank"]],
                        "same": cc is cw}
    return res


def main():
    scan = Path(sys.argv[1])
    budget = float(sys.argv[2]) if len(sys.argv) > 2 else 1500
    limit = int(sys.argv[3]) if len(sys.argv) > 3 else 20000
    single = len(sys.argv) > 4 and sys.argv[4] == "1"
    only = sys.argv[5] if len(sys.argv) > 5 else None
    t0 = time.time()
    m, b1, g1, _ = model()
    wm = weight_matrix(g1, b1)
    out = scan / ("stage2-single.jsonl" if single else "stage2.jsonl")
    done = set()
    if out.exists():
        done = {json.dumps([json.loads(x)["p"], json.loads(x)["pair"]])
                for x in out.read_text().splitlines()}
    with out.open("a") as fh:
        for p, total in frames(scan / "spec.pkl"):
            if time.time() - t0 > budget:
                break
            facs = [Factor(c, rs) for c, rs in unbroken_factors(m, total_shift(*p) / 6)]
            w = chiral_weights_fast(total, wm)
            vis = {i for i, f in enumerate(facs) if f.copy == 1}
            for c, s, n, _ in pair_counts(w, facs):
                if abs(n) != 3 or (c in vis and s in vis):
                    continue
                if only == "samecopy" and facs[c].copy != facs[s].copy:
                    continue
                key = [[list(x) for x in p], [c, s]]
                if json.dumps(key) in done:
                    continue
                kept = [i for i in range(len(facs)) if i not in (c, s)]
                status, sols = hypercharges(total, facs, w, c, s, kept,
                                            (1, 0) if n > 0 else (0, 1), limit)
                rec = {"p": key[0], "pair": [c, s], "net": n,
                       "facs": [[f.copy, len(f.pos), f.rank] for f in facs],
                       "status": status, "ky": [str(2 * dot(y, y)) for y in sols],
                       "y": [[str(t) for t in y] for y in sols]}
                if single:
                    rec["single"] = {}
                    for b in kept:
                        st1, sols1 = hypercharges(total, facs, w, c, s,
                                                  [i for i in kept if i != b],
                                                  (1, 0) if n > 0 else (0, 1), limit)
                        rec["single"][b] = [st1, [str(2 * dot(y, y)) for y in sols1]]
                        if not sols and sols1:
                            sols = sols1
                rec["n2"] = n2_screen(m, p, facs, c, s, sols[0] if sols else [Fraction(0)] * 24)
                fh.write(json.dumps(rec) + "\n")
                fh.flush()


if __name__ == "__main__":
    main()

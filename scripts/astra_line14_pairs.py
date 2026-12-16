"""R246: three families for every SU(3) x SU(2) pair of factors, not only the visible one.

Usage: python scripts/astra_line14_pairs.py OUTDIR [SECONDS]
       python scripts/astra_line14_pairs.py summary OUTDIR DATA.json
Goes through the 16172 level-matched points (y0, y2, y3) of R112/R116 in a fixed order
(y0 = 0 first; the three minuscule copy-0 images 0006, 0060, 6000 are skipped, they repeat
y0 = 0 point by point, R117/R240), stops after SECONDS (default 1500) and resumes on the next
call. For every point writes one JSON line to OUTDIR/pairs.jsonl:
  * the unbroken simple factors (copy, positive roots, rank);
  * for every pair (SU(3) factor c, SU(2) factor w) the net number of left-handed (3, 2) minus
    (3b, 2) highest weights under SU(3)_c x SU(2)_w (other quantum numbers counted as
    multiplicity), and whether a colour octet / sextet or a weak triplet occurs ("exotic").
Points where some pair that is not (visible SU(3), visible SU(2)) has |net| = 3 get their net
spectrum appended to OUTDIR/spec.pkl for stage 2.
About 0.8 s a point on one CPU. Author: opus-5.5-high (2026-12-16), astra's line (#130).
"""

import json
import pickle
import random
import sys
import time
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "tests")]

from strings4d.hidden_neutral_scan import (  # noqa: E402
    UntwistedData,
    chiral_weights_fast,
    net_spectrum_fast,
    weight_matrix,
)
from strings4d.hidden_shift_scan import shift_coordinates  # noqa: E402
from strings4d.niemeier_e6_shift import unbroken_factors  # noqa: E402
from strings4d.three_family_point import Factor, decompose  # noqa: E402
from test_copy0_shift_scan import level_matched_points, model, total_shift  # noqa: E402

IMAGES = {(0, 0, 0, 6), (0, 0, 6, 0), (6, 0, 0, 0)}


def ordered_points():
    pts = sorted(level_matched_points())
    first = [p for p in pts if not any(p[0])]
    rest = [p for p in pts if any(p[0]) and p[0] not in IMAGES]
    random.Random(20261216).shuffle(rest)
    return first + rest


def pair_counts(w, facs) -> list:
    """[[c, w, net (3,2), exotic]] for every SU(3) factor c and SU(2) factor w."""
    pos = Counter({k: 1 for k, v in w.items() if v > 0})
    su3 = [i for i, f in enumerate(facs) if len(f.pos) == 3 and f.rank == 2]
    su2 = [i for i, f in enumerate(facs) if len(f.pos) == 1]
    out = []
    for c in su3:
        hw1 = decompose(pos, [facs[c]])
        for s in su2:
            hw = decompose(hw1, [facs[s]])
            net, exotic = 0, False
            for k, n in hw.items():
                lab, d = facs[c].labels(k), facs[s].dim(k)
                if lab not in ((0, 0), (1, 0), (0, 1)) or d > 2:
                    exotic = True
                if d == 2 and lab == (1, 0):
                    net += n
                elif d == 2 and lab == (0, 1):
                    net -= n
            out.append([c, s, net, exotic])
    return out


def summary(scan: Path, path: Path):
    """Compact data file: the scanned points, and for every point with a new three-family pair
    its pairs (colour copy, weak copy, net) joined with the stage-2 records (kept-all status,
    k_Y values, <g^3> / <g^2> components of colour and weak, same component or not)."""
    recs = [json.loads(x) for x in (scan / "pairs.jsonl").read_text().splitlines()]
    s2 = {}
    if (scan / "stage2.jsonl").exists():
        for x in (scan / "stage2.jsonl").read_text().splitlines():
            r = json.loads(x)
            s2[json.dumps([r["p"], r["pair"]])] = r
    single = {}
    if (scan / "stage2-single.jsonl").exists():
        for x in (scan / "stage2-single.jsonl").read_text().splitlines():
            r = json.loads(x)
            sts = [str(v[0]) for v in r["single"].values()]
            single[json.dumps([r["p"], r["pair"]])] = [
                len(sts), sts.count("limit"), sum(len(v[1]) for v in r["single"].values())]
    pts, std = {}, Counter()
    for r in recs:
        key = "/".join("".join(map(str, t)) for t in r["p"])
        f = r["facs"]
        vis = {i for i, x in enumerate(f) if x[0] == 1}
        for c, s, n, ex in r["pairs"]:
            if c in vis and s in vis:
                std[abs(n) == 3] += 1
                continue
            if abs(n) != 3:
                continue
            row = [c, s, f[c][0], f[s][0], n, ex]
            st = s2.get(json.dumps([r["p"], [c, s]]))
            if st:
                row += [st["status"], st["ky"], st["n2"]["g3"]["colour"], st["n2"]["g3"]["weak"],
                        st["n2"]["g3"]["same"], st["n2"]["g2"]["same"]]
                row.append(single.get(json.dumps([r["p"], [c, s]])))
            pts.setdefault(key, {"facs": f, "pairs": []})["pairs"].append(row)
    data = {"scanned": sorted("/".join("".join(map(str, t)) for t in r["p"]) for r in recs),
            "visible_pairs": {"three": std[True], "other": std[False]},
            "points": pts}
    path.write_text(json.dumps(data, separators=(",", ":")) + "\n")
    return len(recs), len(pts)


def main():
    if sys.argv[1] == "summary":
        print(summary(Path(sys.argv[2]), Path(sys.argv[3])))
        return
    out = Path(sys.argv[1])
    budget = float(sys.argv[2]) if len(sys.argv) > 2 else 1500
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    mo = model()
    m, b1, g1, _ = mo
    unt, wm = UntwistedData(mo), weight_matrix(g1, b1)
    fj = out / "pairs.jsonl"
    done = set()
    if fj.exists():
        done = {json.dumps(json.loads(x)["p"]) for x in fj.read_text().splitlines()}
    with fj.open("a") as fh:
        for p in ordered_points():
            key = [list(x) for x in p]
            if json.dumps(key) in done:
                continue
            if time.time() - t0 > budget:
                break
            a = shift_coordinates(mo, total_shift(*p))
            total = net_spectrum_fast(mo, a, unt)
            facs = [Factor(c, rs) for c, rs in unbroken_factors(m, total_shift(*p) / 6)]
            w = chiral_weights_fast(total, wm)
            pc = pair_counts(w, facs)
            vis = {i for i, f in enumerate(facs) if f.copy == 1}
            new = any(abs(n) == 3 and not (c in vis and s in vis) for c, s, n, _ in pc)
            if new:
                with (out / "spec.pkl").open("ab") as fp:
                    pickle.dump((p, total), fp)
            fh.write(json.dumps({"p": key, "facs": [[f.copy, len(f.pos), f.rank] for f in facs],
                                 "pairs": pc}) + "\n")
            fh.flush()


if __name__ == "__main__":
    main()

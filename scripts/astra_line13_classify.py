"""R240-: content classes and unification screen of the 48 k_Y = 5/3 points of R116 (line 13).

Usage: python scripts/astra_line13_classify.py OUT.jsonl WORKER NWORKERS [y0,...]
       python scripts/astra_line13_classify.py summary CLASSES.json OUT-0.jsonl OUT-1.jsonl ...
For every k_Y = 5/3 point of tests/data/r116_candidates.txt (optionally only the listed copy-0
Kac labels y0) writes one JSON line with:
  * the unbroken factors (copy, number of positive roots, rank) and the colour / weak / other
    indices;
  * a content signature: the multiplets of the full group by (twist sector, dimension,
    multiplicity), the SM-charged fractionally charged ones by dimension, and a finer one with
    (sector, dims per factor, Y, anomalous charge, multiplicity), all with the lattice
    bilinear form LF (never a component sum, R202);
  * Tr Q_A = a.a (lattice form);
  * the minimal broken set of R119 (index test) and, with it, the mass classes of the kept group
    and the number of vev candidates;
  * the massless b_a, b' of plane 2 (<g^3>) and plane 3 (<g^2>) from the 35 orbifold sectors
    (strings4d.string_thresholds.sector_betas, R230), and whether SU(3)_c and the weak SU(2) sit
    in one factor of the <g^3> and <g^2> N = 2 gauge groups (R231).
About 2-3 min per point. Author: opus-5.5-high (2026-12-16), astra's line (#130).
"""

import json
import sys
import time
from collections import Counter
from fractions import Fraction
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "tests"), str(ROOT / "scripts")]

import strings4d.exotic_masses as E  # noqa: E402
import strings4d.string_thresholds as T  # noqa: E402
from strings4d.hidden_shift_scan import shift_coordinates  # noqa: E402
from strings4d.three_family_point import dot  # noqa: E402

DATA = ROOT / "tests" / "data" / "r116_candidates.txt"


def k53_points():
    """[(y0, y2, y3, weak)] of the 48 k_Y = 5/3 readings of R116."""
    out = []
    for line in DATA.read_text().splitlines():
        if line.startswith("#"):
            continue
        p = line.split()
        for tok in p[5:]:
            name, ks = tok.split("=")
            if "5/3" in ks.split(","):
                out.append((p[0], p[1], p[2], name))
    return out


def line9():
    import importlib.util
    spec = importlib.util.spec_from_file_location("astra_line9_vacua",
                                                  ROOT / "scripts" / "astra_line9_vacua.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def analyse(y0, y2, y3, weak):
    from test_copy0_shift_scan import total_shift
    from test_three_family_shift import model
    v = line9()
    pt = tuple(tuple(int(c) for c in s) for s in (y0, y2, y3))
    m, sec, facs, colour, wk, other, hidden, y, an = v.setup(pt, weak)
    fa = E.fields_of(sec, m, facs, y)
    nan = dot(an, an)
    sig = sorted(Counter((f.t, int(np.prod(f.dims)), f.n) for f in fa).items())
    frac = sorted(Counter(int(np.prod(f.dims)) for f in fa
                          if E.sm_charged(f, colour, wk) and E.fractional(f, facs, colour, wk)
                          ).items())
    order = [colour, wk, other] + hidden
    fine = sorted(Counter((f.t, tuple(f.dims[i] for i in order), str(f.y),
                           str(dot(f.u1, an) / nan if nan else 0), f.n) for f in fa).items())
    idx = v.index_test(fa, facs, colour, wk, other, hidden)
    minimal = [b for b in idx if idx[b] and not any(idx[c] and set(c) < set(b) for c in idx)]
    rec = {"point": [y0, y2, y3], "weak": weak,
           "facs": [[f.copy, len(f.pos), f.rank] for f in facs],
           "colour": colour, "wk": wk, "other": other, "hidden": hidden,
           "y": [str(t) for t in y], "trQA": str(nan),
           "sig": [[list(k), c] for k, c in sig], "frac": frac,
           "fine": [[[k[0], list(k[1]), k[2], k[3], k[4]], c] for k, c in fine],
           "minimal_broken": [list(b) for b in minimal]}
    if minimal:
        b = min(minimal, key=len)
        kept = [i for i in range(len(facs)) if i not in b]
        kf = [facs[i] for i in kept]
        c, w = kept.index(colour), kept.index(wk)
        fs = E.fields_of(sec, m, kf, y)
        rec["classes"] = sorted([str(k[1]), len(xs), len(xbs), E.fractional(fs[xs[0]], kf, c, w)]
                                for k, xs, xbs in E.mass_classes(fs, kf, c, w))
        rec["vev_candidates"] = sum(1 for f in fs if f.nonabelian_singlet() and f.y == 0)
    a = shift_coordinates(model(), total_shift(*pt))
    sb = T.sector_betas(m, a, facs, y)
    pc = T.plane_coefficients(sb)
    rec["b"] = [round(float(x), 6) for x in pc["total"]]
    rec["bp2"] = [round(float(x), 6) for x in pc["plane2"]]
    rec["bp3"] = [round(float(x), 6) for x in pc["plane3"]]
    shift = total_shift(*pt) / 6
    for k in (3, 2):
        comps = T.n2_gauge_components(m, shift, k, facs, y)
        cc = next(cp for cp in comps if colour in cp["contains"])
        rec[f"n2_g{k}"] = {"colour_dim": cc["dim"], "colour_rank": cc["rank"],
                           "colour_with_weak": wk in cc["contains"],
                           "colour_contains": cc["contains"], "colour_y2": cc["y2"]}
    return rec


def canonical(rec):
    """The record with every factor named by its role (colour, weak, other, hidden) and type
    (copy-independent: number of positive roots, rank), so two points can be compared."""
    f = rec["facs"]
    role = {rec["colour"]: "colour", rec["wk"]: "weak", rec["other"]: "other"}
    role.update({i: "hidden" for i in rec["hidden"]})

    def lab(i):
        return [role[i], f[i][1], f[i][2]]

    def arr(a):
        return sorted([lab(i), round(a[i] + 0.0, 6)] for i in range(len(f))) + [
            ["Y", round(a[-1] + 0.0, 6)]]
    n2 = [{k: v for k, v in rec[key].items() if k != "colour_contains"}
          for key in ("n2_g3", "n2_g2")]
    return {"groups": sorted(lab(i) for i in range(len(f))), "trQA": rec["trQA"],
            "sig": rec["sig"], "frac": rec["frac"],
            "fine": sorted([[k[0], sorted(k[1][3:])] + k[1][:3] + k[2:], c]
                           for k, c in rec["fine"]),
            "n_broken": sorted(len(b) for b in rec["minimal_broken"]),
            "classes": rec.get("classes"), "vev_candidates": rec.get("vev_candidates"),
            "b": arr(rec["b"]), "bp2": arr(rec["bp2"]), "bp3": arr(rec["bp3"]), "n2": n2}


def class_key(rec) -> str:
    import hashlib
    return hashlib.sha256(json.dumps(canonical(rec), sort_keys=True).encode()).hexdigest()[:16]


def summarise(paths, out):
    """Write the class file: every point with its class key and one full canonical record per
    class."""
    recs = [json.loads(x) for p in paths for x in Path(p).read_text().splitlines()]
    classes, points = {}, []
    for r in sorted(recs, key=lambda r: (r["point"], r["weak"])):
        k = class_key(r)
        classes.setdefault(k, canonical(r))
        points.append({"point": r["point"], "weak": r["weak"], "class": k,
                       "colour_with_weak_g3": r["n2_g3"]["colour_with_weak"]})
    Path(out).write_text(json.dumps({"points": points, "classes": classes}, indent=0) + "\n")
    return len(points), len(classes)


def main():
    if sys.argv[1] == "summary":
        print(summarise(sys.argv[3:], sys.argv[2]))
        return
    out, worker, nw = Path(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    only = sys.argv[4].split(",") if len(sys.argv) > 4 else None
    pts = [p for p in k53_points() if only is None or p[0] in only]
    done = set()
    if out.exists():
        done = {json.dumps([*json.loads(x)["point"], json.loads(x)["weak"]])
                for x in out.read_text().splitlines()}
    with out.open("a") as fh:
        for p in pts[worker::nw]:
            if json.dumps(list(p)) in done:
                continue
            t0 = time.time()
            rec = analyse(*p)
            rec["seconds"] = round(time.time() - t0)
            fh.write(json.dumps(rec, default=lambda o: str(o) if isinstance(o, Fraction)
                                else int(o)) + "\n")
            fh.flush()
            print(p, rec["seconds"], flush=True)


if __name__ == "__main__":
    main()

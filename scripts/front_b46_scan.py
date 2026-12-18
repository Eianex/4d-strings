#!/usr/bin/env python3
"""Front B-46 scans (R2280-R2285): the D_1 = 12 lead and discrete Wilson lines on the colour model.

Author: opus-5.5-high (2026-12-18). Note: notes/front-b-46.md. About 1.5 hours on one core.

1. d1_twelve (R2280): the D_1 = 12 plane of the 1.2.3 element (front_b42.b3_model(108, 0)): for
   each of its 80 chiral cosets the untwisted roots; for the cosets with an A2 among the roots, the
   full exact spectrum: gauge group, N, tachyons, U(1) anomalies, net chirality per sector, and the
   number of net chiral charges carrying weights of both non-abelian factors.
2. census (R2281-R2283): for the 12 D_1 = 3 planes of omega.(2 3)(4 5) and each chiral coset, the
   F_3 space of order-3 left phases commuting with theta, the line classes of each element, level
   matching and the roots it keeps (front_b46.shift_census).
3. probe (R2284): plane 0, coset 0: every non-separating level-matched Wilson line (up to A -> -A)
   that keeps at least one line SU(3) by projection, through the exact engine (Gamma_A): N,
   tachyons, anomalies, states per sector, roots per line, net colour content.
4. window (R2285): the theta^2 window J_A + 2h for every level-matched line (plane 0, coset 0).
5. aligned (R2283): plane 0, coset 0: the separating Wilson line whose class is that of -h (the
   only class where a twisted sector theta^j g^m has class (0, 0, 0) and could restore colour
   roots), through the exact engine (about 45 minutes, 4 GB).

Writes tests/data/front_b46_scan.json (parts given on the command line, default all).
"""
from __future__ import annotations

import argparse
import itertools
import json
import sys
import time
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import sympy as sp  # noqa: E402

from strings4d import front_a3 as fa  # noqa: E402
from strings4d import front_b25 as f25  # noqa: E402
from strings4d import front_b42 as f42  # noqa: E402
from strings4d import front_b44 as f  # noqa: E402
from strings4d import front_b46 as w  # noqa: E402

OUT = ROOT / "tests" / "data" / "front_b46_scan.json"


def _s(x) -> str:
    return str(x)


def d1_twelve() -> dict:
    m = f42.b3_model(108, 0)
    shifts = list(f25.chiral_shifts(m).items())
    rows = []
    for key, a in shifts:
        orb = f25.orbifold(m, a, "Z6-II")
        g = sp.Matrix(orb.I.G.tolist())
        roots = [c for (c, r, _), n in orb.sector(0).items()
                 if r[0] == 1 and not any(r[1:]) and any(c)]
        if f42.colour_simple_roots(roots, g) is None:
            rows.append({"key": _s(key), "roots": len(roots)})
            continue
        spec = fa.spectrum(orb)
        rts = w.gauge_roots(spec)
        comps = w.components(rts, g)
        gi = g.inv()
        net = w.total_net(spec)
        mixed = sum(1 for q in net if all(any(w.dot(gi, q, r) for r in c) for c in comps))
        rows.append({"key": _s(key), "roots": len(roots),
                     "group": dict(w.group_type(rts, g)),
                     "root_norms": {_s(k): v for k, v in
                                    Counter(w.dot(gi, r, r) for r in rts).items()},
                     "susy": _s(fa.supersymmetries(orb, spec)), "tachyons": fa.tachyons(orb),
                     "anomaly_free": f25.anomaly_free(spec),
                     "net_by_sector": {k: sum(v.values()) for k, v in
                                       w.net_by_sector(spec).items()},
                     "charges_by_sector": {k: len(v) for k, v in w.net_by_sector(spec).items()},
                     "mixed_charges": mixed})
    return {"cosets": len(shifts), "rows": rows}


def census() -> dict:
    out = {}
    for i in range(len(f.d4_planes())):
        m = f.d4_model_on(i)
        for key, a in f25.chiral_shifts(m).items():
            orb = f25.orbifold(m, a, "Z6-II")
            kb, ker = w.order3_shift_space(orb)
            tab = w.shift_census(m, orb)
            out[_s((i, key))] = {"dim": len(ker),
                                 "table": {_s(k): v for k, v in sorted(tab.items(), key=str)}}
    return out


def _plane0():
    m = f.d4_model_on(0)
    key, a = next(iter(f25.chiral_shifts(m).items()))
    return m, key, a, f25.orbifold(m, a, "Z6-II")


def _engine_row(orb0, plain, bv, coeffs, kept) -> dict:
    lns = w.lines(orb0)
    t0 = time.time()
    orb, t = w.wilson_orbifold(orb0, bv)
    spec = fa.spectrum(orb)
    rts = w.frame_roots(spec, t)
    byl = w.roots_by_line(rts, lns)
    colour = {str(c): dict(w.colour_content(spec, t, plain, lns, c))
              for c in range(3) if byl.get(c, 0) >= 6}
    neutral = sum(n for (c, pl2), n in fa.gauge_bosons(spec).get(0, {}).items()
                  if not any(c) and pl2)
    return {"coeffs": list(coeffs), "kept_by_projection": {str(k): v for k, v in kept.items()},
            "classes": list(w.line_classes(orb0, bv)), "det_IA": int(abs(sp.Matrix(
                orb.I.G.tolist()).det())),
            "susy": _s(fa.supersymmetries(orb, spec)), "tachyons": fa.tachyons(orb),
            "anomaly_free": f25.anomaly_free(spec),
            "states": {k: sum(v.values()) for k, v in spec.items()},
            "roots_by_line": {str(k): v for k, v in byl.items()},
            "vectors_by_sector": {k: sum(n for (c, _), n in v.items() if any(c))
                                  for k, v in fa.gauge_bosons(spec).items()},
            "neutral_vectors": neutral, "colour": colour, "seconds": round(time.time() - t0)}


def probe() -> dict:
    m, key, a, orb0 = _plane0()
    plain = fa.spectrum(orb0)
    kb, ker = w.order3_shift_space(orb0)
    roots = w.root_vectors(m, orb0)
    lns = w.lines(orb0)
    rows, seen = [], set()
    for coeffs in itertools.product(range(3), repeat=len(ker)):
        if not any(coeffs) or tuple((-c) % 3 for c in coeffs) in seen:
            continue
        seen.add(coeffs)
        bv = w.shift_vector(kb, ker, coeffs)
        if not w.level_matched(orb0, bv) or any(w.line_classes(orb0, bv)):
            continue
        kept = w.kept_roots(orb0, roots, bv)
        if any(v == 6 for v in kept.values()):
            rows.append(_engine_row(orb0, plain, bv, coeffs, kept))
    colour_plain = {str(c): dict(w.colour_content(plain, None, plain, lns, c)) for c in (1, 2)}
    return {"key": _s(key), "lines": lns, "plain_colour": colour_plain, "rows": rows}


def window() -> dict:
    """R2285: J_A = (Gamma_A^{theta^2})* ∩ (I (x) Q) for every level-matched line of plane 0,
    coset 0, and the norms <= 2/3 of J_A + 2h (frame of the plain model)."""
    from fractions import Fraction
    m, key, a, orb0 = _plane0()
    g = sp.Matrix(orb0.I.G.tolist())
    gram = orb0.gram_l - orb0.gram_r
    hc = [2 * x for x in sp.Matrix([orb0.h]) * gram * orb0.I.basis.T]
    j0 = w.theta2_window(orb0)

    def index(j):
        return str(sp.sqrt(abs((j * g.inv() * j.T).det() / g.inv().det())))
    kb, ker = w.order3_shift_space(orb0)
    tab: Counter = Counter()
    for coeffs in itertools.product(range(3), repeat=len(ker)):
        if not any(coeffs):
            continue
        bv = w.shift_vector(kb, ker, coeffs)
        cls = w.line_classes(orb0, bv)
        if not w.level_matched(orb0, bv):
            continue
        o, t = w.gamma_a_frame(orb0, bv)
        j = w.theta2_window(o, t)
        short = w.short_coset_vectors(j, hc, g, Fraction(2, 3))
        tab[(all(cls), index(j), tuple(sorted((str(k), v) for k, v in short.items())))] += 1
    rows = [{"separating": k[0], "index": k[1], "short": dict(k[2]), "count": v}
            for k, v in sorted(tab.items(), key=str)]
    return {"plain_index": index(j0), "rows": rows}


def aligned() -> dict:
    m, key, a, orb0 = _plane0()
    plain = fa.spectrum(orb0)
    kb, ker = w.order3_shift_space(orb0)
    roots = w.root_vectors(m, orb0)
    gram = orb0.gram_l - orb0.gram_r
    hfr = tuple(sp.Rational(x) % 1 for x in sp.Matrix([orb0.h]) * gram * orb0.I.basis.T)
    for coeffs in itertools.product(range(3), repeat=len(ker)):
        bv = w.shift_vector(kb, ker, coeffs)
        if not any(coeffs) or not w.level_matched(orb0, bv):
            continue
        af = tuple(sp.Rational(x) % 1 for x in (bv * gram * orb0.I.basis.T) / 3)
        if af == tuple((-x) % 1 for x in hfr):
            kept = w.kept_roots(orb0, roots, bv)
            return {"h_class": [_s(x) for x in hfr], "A_class": [_s(x) for x in af],
                    **_engine_row(orb0, plain, bv, coeffs, kept)}
    return {}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("parts", nargs="*",
                    default=["d1_twelve", "census", "probe", "window", "aligned"])
    ap.add_argument("--out", default=str(OUT))
    args = ap.parse_args()
    path = Path(args.out)
    data = json.loads(path.read_text()) if path.exists() else {}
    for part in args.parts:
        t0 = time.time()
        data[part] = globals()[part]()
        print(part, round(time.time() - t0), "s", flush=True)
        path.write_text(json.dumps(data, indent=1, default=str) + "\n")


if __name__ == "__main__":
    main()

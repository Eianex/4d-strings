"""R740-: the Z6-II level-1-colour census of core-32 completed, read against the R720 ladder.

Author: opus-5.5-high (2026-12-17). Note: notes/core-39.md. Only the primes 2 and 3.

core-32 (R620-R625) swept 36 of the 83 Z6-II classes with a level-1 colour factor; 11 of the
remaining classes had failed to build because one frame with a non-integral projection phase
raised an assertion and stopped the frame loop (fixed in core_thirtytwo.build_class_point: such
a frame is now skipped like any inconsistent frame). core-37 (R720) proved that with charge
quantisation on the whole even self-dual lattice, k_Y = 5/3 + 4m, with 5/3 only for an SU(5)
hypercharge (a root r of the (3bar, 2) class with pi'(r) = Y).

For every reading with a finite three-family floor we record, at the minimiser Y:
  (a) the floor (core_thirty.floor, exact, re-verified in rationals);
  (b) whether every massless weight AND every root of g0 has the allowed charge
      (Y + n/2 + (p + 2q)/3 in Z): the part of "the whole lattice" we can enumerate at these
      CFT points (the massive states are not built);
  (c) whether k_Y is on the ladder 5/3 + 4m;
  (d) the number of SU(5) leptoquark roots: roots r of g0 that are colour triplets and su(2)_L
      doublets with |Y . r| = |Y|^2. Since |pi(r)|^2 = 7/6 for such a root, |pi'(r)|^2 = 5/6, and
      at |Y|^2 = 5/6 Cauchy-Schwarz equality gives pi'(r) = +-Y: the R720 equality case.
The data are written by scripts/core39_census.py; tests/test_core_thirtynine.py reads them only.
"""

from __future__ import annotations

import json
from fractions import Fraction
from pathlib import Path

from strings4d import core_thirty as c30
from strings4d import core_thirtyseven as c37

F = Fraction
DATA = Path(__file__).resolve().parents[2] / "tests" / "data"


def y_vector(pt: c30.Point, x: list, n: int) -> list:
    """c-coordinate hypercharge c = sum_j x_j b_j (b_j the null-space basis of _reduce), so the
    charge of a weight or root w (same coordinates) is w . c."""
    roots = pt.info["sm_roots"]
    basis = c30.nullspace(roots, n)
    return [sum((F(x[j]) * basis[j][a] for j in range(len(basis))), F(0)) for a in range(n)]


def reading_audit(path, a, b, al, i3: int, il: int, reading: str, S: list) -> dict:
    """(b)-(d) at the minimiser of the flat S (list of [multiplet index, value]) of one reading."""
    from strings4d import core_thirtytwo as m
    from strings4d import core_twenty as ct

    pt = m.gen_point(path, a, b, al, i3, il)
    pt.info["sm_roots"] = [list(a), list(b), list(al)]
    sgn = 1
    if reading == "conj":
        pt = c30.conjugate(pt)
        sgn = -1
    flat = tuple((int(i), F(y)) for i, y in S)
    v = c30.verify(pt, flat, None, 3)
    k = F(v["exact"])
    c = y_vector(pt, v["x"], len(pt.info["full_metric"]))
    pb = ct.point_b()

    def labels(w):
        p = int(2 * ct.ip(w, a) / ct.ip(a, a))
        q = int(2 * ct.ip(w, b) / ct.ip(b, b))
        nl = int(2 * ct.ip(w, al) / ct.ip(al, al))
        return ((q, p) if reading == "conj" else (p, q)), nl

    def charge(w):
        return sgn * c30._dot(w, c)

    frac_w = 0
    for w, _, _ in pb["states"]:
        hw, nl = labels(w)
        frac_w += (charge(w) - c30.allowed_charge(hw, nl)[0]).denominator != 1
    frac_r, lq = 0, 0
    for r in pb["roots"]:
        hw, nl = labels(r)
        y = charge(r)
        frac_r += (y - c30.allowed_charge(hw, nl)[0]).denominator != 1
        if hw != (0, 0) and nl != 0 and abs(y) == k / 2:      # |Y . r| = |Y|^2 = k_Y / 2
            lq += 1
    net = net_spectrum(pt, v["x"])
    return {"k": str(k), "index": v.get("index"), "index_min": v.get("index_at_minimiser"),
            "attained": all(n >= 3 for n in v.get("index_at_minimiser", {}).values()),
            "net": net, "frac_weights": frac_w,
            "weights": len(pb["states"]), "frac_roots": frac_r, "roots": len(pb["roots"]),
            "quantised": frac_w == 0 and frac_r == 0, "ladder": c37.ladder(k),
            "leptoquark_roots": lq}


def net_spectrum(pt: c30.Point, x: list) -> dict:
    """Net chiral content under SU(3) x SU(2) x U(1)_Y at x: multiplicity of (colour hw, su(2)
    label, Y) minus that of its CP conjugate ((q, p), n, -Y), positive entries only, with the
    SM names where they apply ('Q', 'u', ...; 'Q*' a conjugate). Hidden-charged multiplets are
    counted with their hidden dimension (each reduced row is one colour x su(2) multiplet)."""
    from collections import Counter

    cnt: Counter = Counter()
    for hw, nl, r, m in pt.mults:
        cnt[(hw, nl, c30._dot(r, x))] += m
    names = {v: k for k, v in c30.SM.items()}
    names.update({((q, p), n, -y): k + "*" for k, ((p, q), n, y) in c30.SM.items()})
    out = {}
    for (hw, nl, y), m in cnt.items():
        net = m - cnt.get(((hw[1], hw[0]), nl, -y), 0)
        if net > 0 and not (hw == (0, 0) and nl == 0 and y == 0):
            key = names.get((hw, nl, y), f"({hw[0]},{hw[1]}),{nl},{y}")
            out[key] = net
    return out


def load() -> dict:
    return json.loads((DATA / "core39_census.json").read_text())


def summary(d: dict | None = None) -> dict:
    """Counts of the stored census (new readings and core-32's capped searches together)."""
    d = d or load()
    rows = d["rows"] + d["recap"]
    fin = [r for r in rows if r.get("floor3") not in (None, "cap")]
    eq = [r for r in fin if F(r["floor3"]) == F(5, 3)]
    quant = [r for r in fin if (r.get("audit") or {}).get("quantised")]
    return {"classes": len(d["classes"]), "readings": len(d["rows"]),
            "pass_filter": sum(1 for r in d["rows"] if r.get("uc") and F(r["uc"]) <= F(17, 10)),
            "finished_3fam": len(fin),
            "capped": sum(1 for r in rows if r.get("status") == "cap"),
            "min_floor": min((F(r["floor3"]) for r in fin), default=None),
            "below_5_3": [r.get("point", r.get("key")) for r in fin if F(r["floor3"]) < F(5, 3)],
            "within_budget": [r.get("point", r.get("key")) for r in fin
                              if F(r["floor3"]) <= F(17, 10)],
            "at_5_3": len(eq),
            "quantised": len(quant),
            "quantised_off_ladder": [r.get("point", r.get("key")) for r in quant
                                     if not c37.ladder(F(r["floor3"]))],
            "at_5_3_su5": all((r.get("audit") or {}).get("leptoquark_roots", 0) > 0 for r in eq)}

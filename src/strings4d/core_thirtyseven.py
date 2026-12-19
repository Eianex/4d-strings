"""R720-R724: the R623 conjecture (three families at level 1 need k_Y >= 5/3), proved with charge
quantisation and refuted without it (core-37).

Author: opus-5.5-high (2026-12-17). Note: notes/core-37.md. Only the primes 2 and 3.

Conventions (as core_thirty / core_thirtytwo): a hypercharge is a vector Y of the Cartan, a state
of weight p has charge p . Y, roots have length^2 2 and k_Y = 2 |Y|^2 (SU(5): 5/3).

R720 (theorem, proof in the note, Lean for the arithmetic: lean/FourDStrings/HyperchargeGlue.lean).
Let Gamma be an even self-dual lattice (Euclidean, as E8 x E8, or Lorentzian, as Narain), with
colour su(3) and su(2)_L at level 1, i.e. a root sublattice S = A2 + A1 of Gamma, and Y a
left-moving vector orthogonal to S. If every vector of Gamma carries SM-quantised charge
(Y + T/2 + triality/3 in Z: no fractionally charged state anywhere in the lattice), then
  k_Y in {5/3, 17/3, 29/3, ...}  (k_Y = 5/3 + 4 m),
and k_Y = 5/3 iff Gamma has a root r with colour 3bar, su(2) doublet and projection Y: then
A2 + A1 + r span an A4 whose SU(5) hypercharge is Y. Proof sketch: the quantisation character of
S*/S = Z3 x Z2 is represented by the class (2, 1) (`glue_classes`); self-duality puts Y = pi'(v)
for some v in Gamma of that class; |v|^2 is even and |pi(v)|^2 = 7/6 for the shortest
representative, so |Y|^2 = |v|^2 - 7/6 in {5/6, 17/6, ...}.

R721 (counterexample to R623 without quantisation). The standard Z3 orbifold of E8 x E8
(shift (1/3, 1/3, -2/3, 0^5)(0^8), gauge group E6 x SU(3) x E8, 3 (27, 3) untwisted +
27 (27, 1) + 81 (1, 3bar) twisted), colour and su(2)_L inside E6: the exact floor with all
five indices >= 3 is k_Y = 7/6, attained, indices (30, 3, 3, 30, 3). Y mixes the E6 and SU(3)
Cartans and 68 of the 111 distinct massless weights get fractional charge. With integer charges
on every massless state the floor is 5/3 (R720).
"""

from __future__ import annotations

import itertools
import json
from fractions import Fraction
from pathlib import Path

F = Fraction
DATA = Path(__file__).resolve().parents[2] / "tests" / "data"


def _dot(a, b) -> F:
    return sum((x * y for x, y in zip(a, b, strict=True)), F(0))


# ------------------------------------------------------------------- R720: the glue lemma


def sm_character(t: int, d: int) -> F:
    """Hypercharge mod 1 forced by SM charge quantisation on a state whose colour class is the
    triality t (0, 1, 2) and whose su(2) class is d (0, 1): Y + d/2 + t/3 in Z
    (core_thirty.allowed_charge)."""
    v = -(F(d, 2) + F(t, 3))
    return v - (v.numerator // v.denominator)


def disc_pairing(s: tuple, x: tuple) -> F:
    """Discriminant pairing of (A2 + A1)*/(A2 + A1) = Z3 x Z2 (mod 1): 2 t t'/3 + d d'/2."""
    v = F(2 * s[0] * x[0], 3) + F(s[1] * x[1], 2)
    return v - (v.numerator // v.denominator)


def class_min_norm(s: tuple) -> F:
    """Shortest norm in the class s of (A2 + A1)*: 2/3 for t != 0 plus 1/2 for d != 0."""
    return (F(2, 3) if s[0] % 3 else F(0)) + (F(1, 2) if s[1] % 2 else F(0))


def glue_classes() -> dict:
    """Classes s with -<s, x> = SM character for every x (the class of v with pi'(v) = Y in the
    proof of R720), and their shortest norm. Exactly one: (2, 1), norm 7/6."""
    reps = [(t, d) for t in range(3) for d in range(2)]
    good = [s for s in reps if all((-disc_pairing(s, x) - sm_character(*x)) % 1 == 0
                                   for x in reps)]
    return {"classes": good, "min_norm": [class_min_norm(s) for s in good]}


def ladder(k: F) -> bool:
    """k_Y allowed by R720: k_Y = 5/3 + 4 m with m >= 0 (|Y|^2 = 5/6 + 2 m)."""
    m = (k - F(5, 3)) / 4
    return m >= 0 and m.denominator == 1


# ----------------------------------------------------------- R721: the Z3 counterexample


def e8_roots() -> list:
    out = []
    for i, j in itertools.combinations(range(8), 2):
        for si in (1, -1):
            for sj in (1, -1):
                v = [F(0)] * 8
                v[i], v[j] = F(si), F(sj)
                out.append(tuple(v))
    for s in itertools.product((1, -1), repeat=8):
        if s.count(-1) % 2 == 0:
            out.append(tuple(F(x, 2) for x in s))
    return out


Z3_SHIFT = (F(1, 3), F(1, 3), F(-2, 3)) + (F(0),) * 5


def _twisted_momenta(shift: tuple, max_norm: F = Fraction(4, 3)) -> list:  # noqa: B008
    """P = p + shift with p in E8 and |P|^2 <= max_norm (each |P_i| <= sqrt(4/3) < 6/5)."""
    out = []
    for half in (F(0), F(1, 2)):
        ranges = []
        for v in shift:
            lo, hi = -v - F(6, 5), -v + F(6, 5)
            ranges.append([F(k) + half for k in range(-3, 4) if lo <= F(k) + half <= hi])
        for p in itertools.product(*ranges):
            s = sum(p)
            if s.denominator != 1 or int(s) % 2:
                continue
            q = tuple(a + b for a, b in zip(p, shift, strict=True))
            if _dot(q, q) <= max_norm:
                out.append(q)
    return out


def z3_spectrum() -> dict:
    """Massless chiral spectrum of the standard Z3 orbifold (twist (1, 1, -2)/3, shift Z3_SHIFT
    in the first E8; the second E8 is untouched and carries no matter). Untwisted: roots with
    p.V = 1/3 mod 1, three copies (three complex planes). Twisted: P = p + V with |P|^2 = 4/3
    (N = 0) or 2/3 (N = 1/3, three oscillators), times 27 fixed points."""
    roots = e8_roots()
    gauge = [r for r in roots if _dot(r, Z3_SHIFT).denominator == 1]
    untw = [r for r in roots if (_dot(r, Z3_SHIFT) - F(1, 3)).denominator == 1]
    tw = []
    for q in _twisted_momenta(Z3_SHIFT):
        n = _dot(q, q)
        if n == F(4, 3):
            tw.append((q, 27))
        elif n == F(2, 3):
            tw.append((q, 81))
    su3 = [r for r in gauge if not any(r[3:])]
    e6 = [r for r in gauge if r not in su3]
    return {"gauge": gauge, "untwisted": untw, "twisted": tw, "su3": su3, "e6": e6}


def z3_embedding(sp_: dict) -> tuple:
    """Colour = two E6 roots a, b with a.b = -1; su(2)_L = an E6 root orthogonal to both."""
    e6 = sp_["e6"]
    a = e6[0]
    b = next(r for r in e6 if _dot(a, r) == -1)
    al = next(r for r in e6 if _dot(a, r) == 0 and _dot(b, r) == 0)
    return a, b, al


def z3_point(sp_: dict | None = None):
    """core_thirty.Point of the Z3 model (metric 2 I: k_Y = 2 |Y|^2; every state listed for
    quantisation)."""
    from strings4d import core_thirty as c30

    sp_ = sp_ or z3_spectrum()
    a, b, al = z3_embedding(sp_)
    ws = []
    for r in sp_["untwisted"]:
        ws += [(r, (int(_dot(r, a)), int(_dot(r, b))), int(_dot(r, al)), 0)] * 3
    for q, mlt in sp_["twisted"]:
        ws += [(q, (int(_dot(q, a)), int(_dot(q, b))), int(_dot(q, al)), 1)] * mlt
    metric = [[F(2) if i == j else F(0) for j in range(8)] for i in range(8)]
    ta = tuple(sum((w[0][j] for w in ws), F(0)) for j in range(8))
    pt = c30._reduce("Z3-standard", ws, metric, [list(a), list(b), list(al)], ta,
                     [True] * len(ws), True, {"states": len(ws)})
    return pt, (a, b, al)


def z3_counterexample(with_quant: bool = True) -> dict:
    """R721: exact 3-family floor without and with charge quantisation at the Z3 model."""
    from strings4d import core_thirty as c30

    sp_ = z3_spectrum()
    pt, (a, b, al) = z3_point(sp_)
    r = c30.floor(pt, 3)
    v = c30.verify(pt, r["S"], None, 3)
    basis = c30.nullspace([list(a), list(b), list(al)], 8)
    y = [sum((v["x"][j] * basis[j][k] for j in range(len(basis))), F(0)) for k in range(8)]
    weights = list(sp_["untwisted"]) + [q for q, _ in sp_["twisted"]]
    frac = 0
    for p in weights:
        off = c30.allowed_charge((int(_dot(p, a)), int(_dot(p, b))), int(_dot(p, al)))[0]
        frac += (_dot(p, y) - off).denominator != 1
    su3_part = [y[0] - sum(y[:3]) / 3, y[1] - sum(y[:3]) / 3, y[2] - sum(y[:3]) / 3]
    out = {"counts": (len(sp_["gauge"]), len(sp_["untwisted"]), len(sp_["twisted"])),
           "floor": v["exact"], "attained": v["attained"], "index": v["index_at_minimiser"],
           "Y": y, "k": 2 * _dot(y, y), "su3_component": su3_part,
           "fractional_weights": frac, "weights": len(weights)}
    # anomaly control: Tr Y = 0 and Tr (q.h)^3 = 0 for a generic Cartan direction h
    allw = [(r, 3) for r in sp_["untwisted"]] + list(sp_["twisted"])
    h = [F(c) for c in (1, 2, 3, 5, 7, 11, 13, 17)]
    out["tr_y"] = sum((mlt * _dot(p, y) for p, mlt in allw), F(0))
    out["tr_h3"] = sum((mlt * _dot(p, h) ** 3 for p, mlt in allw), F(0))
    if with_quant:
        q = c30.quant_floor(pt, 3, "all", cap=12.0)
        out["quant_floor"] = q.get("exact")
        out["quant_attained"] = q.get("attained")
        yq = [sum((q["x"][j] * basis[j][k] for j in range(len(basis))), F(0)) for k in range(8)]
        out["quant_Y"] = yq
        out["quant_leptoquark_roots"] = len(_lifts(yq, (a, b, al)))
    return out


def _lifts(y: list, sm_roots: tuple) -> list:
    """E8 roots r whose projection orthogonal to colour + su(2)_L is exactly y (R720 equality:
    the leptoquark roots of an A4 with SU(5) hypercharge y)."""
    import sympy as sp

    g = sp.Matrix(3, 3, lambda i, j: sp.Rational(str(_dot(sm_roots[i], sm_roots[j]))))
    gi = g.inv()
    out = []
    for r in e8_roots():
        co = gi * sp.Matrix([sp.Rational(str(_dot(a, r))) for a in sm_roots])
        perp = [r[k] - sum((F(str(co[i])) * sm_roots[i][k] for i in range(3)), F(0))
                for k in range(8)]
        if perp == list(y):
            out.append(r)
    return out


# --------------------------------------------- R722: the equality case at the su(6)_1 point


def su6_equality_case() -> dict:
    """At the R621 hypercharge of D4 + E7 + E8 (k_Y = 5/3): |Y|^2 = 5/6, the su(6) roots whose
    projection orthogonal to colour + su(2)_L is exactly Y (the leptoquark roots of the A4 of
    R720), and the number of massless weights with fractional charge (hidden-charged included)."""
    import sympy as sp

    from strings4d import core_thirty as c30
    from strings4d import core_thirtytwo as m

    raw = m.tri_raw()
    kf = sp.Matrix([[sp.Rational(str(v)) for v in r] for r in raw["kform"]])
    ki = kf.inv()

    def ip(u, w):
        return 2 * (u.T * ki * w)[0, 0]

    pt = m.su6_point()
    x = c30.verify(pt, m.SU6_FLAT, None, 3)["x"]
    c = sp.Matrix([sp.Rational(str(a)) for a in
                   m.full_y(raw, m.SU6_COLOUR, m.SU6_WEAK, [-a for a in x])])
    yw = kf * c / 2                       # weight-space vector: <q, yw> = q . c
    (fc, ic), (fw, iw) = m.SU6_COLOUR, m.SU6_WEAK
    rs = [sp.Matrix([sp.Rational(str(a)) for a in raw["roots"][f][i]])
          for f, i in ((fc, ic), (fc, ic + 1), (fw, iw))]
    g = sp.Matrix(3, 3, lambda i, j: ip(rs[i], rs[j]))

    def perp(u):
        co = g.inv() * sp.Matrix([ip(r, u) for r in rs])
        return u - sum((co[i] * rs[i] for i in range(3)), sp.zeros(u.rows, 1))

    pos = m.su6_roots(raw)
    hits = [r for r in pos + [-r for r in pos] if perp(r) == yw]
    frac = 0
    for q12, lb in zip(raw["q12"], raw["labels"], strict=True):
        q = sp.Matrix([sp.Rational(a, 12) for a in q12])
        # CP-conjugate reading: colour labels swapped
        off = c30.allowed_charge((lb[fc][ic + 1], lb[fc][ic]), lb[fw][iw])[0]
        frac += (F(str((q.T * c)[0, 0])) - off).denominator != 1
    return {"k": F(str((c.T * kf * c)[0, 0])), "Y2": F(str(ip(yw, yw))),
            "leptoquark_roots": len(hits),
            "root_labels": sorted((int(ip(r, rs[0])), int(ip(r, rs[1])), int(ip(r, rs[2])))
                                  for r in hits),
            "fractional_weights": frac, "weights": len(raw["q12"])}


# ------------------------------------------------------------- R723: the recorded readings


def sweep_check() -> dict:
    """Every finished 3-family reading of core32_sweep.json: floor >= 5/3; the readings at 5/3
    have colour and su(2)_L in one factor (SU(5)-like); those values on the R720 ladder."""
    d = json.loads((DATA / "core32_sweep.json").read_text())
    done = [r for r in d["rows"] if r.get("floor3") not in (None, "cap")]
    vals = [F(r["floor3"]) for r in done]
    eq = [r for r in done if F(r["floor3"]) == F(5, 3)]
    same = []
    for r in eq:
        col, weak = r["emb"].split("/")
        same.append(col.strip(" ()").split(",")[0] == weak.strip(" ()").split(",")[0])
    return {"rows": len(d["rows"]), "finished_3fam": len(done),
            "no_3fam": sum(1 for r in d["rows"] if r.get("floor3_done") and r["floor3"] is None),
            "capped": sum(1 for r in d["rows"] if r.get("floor3") == "cap"),
            "min": min(vals), "below_5_3": sum(v < F(5, 3) for v in vals),
            "at_5_3": len(eq), "at_5_3_same_factor": all(same),
            "on_ladder": sorted({str(v) for v in vals if ladder(v)}),
            "off_ladder": sorted({str(v) for v in vals if not ladder(v)})}


def z6i_check() -> dict:
    """core35_z6i.json: unquantised Q + u^c prices (can be below 5/3) and the quantised ones
    (integer charge on free colour singlets: all >= 5/3)."""
    d = json.loads((DATA / "core35_z6i.json").read_text())
    qu = [F(r["Qu"]) for r in d["floors"] if r.get("Qu")]
    qq = [F(r["Qu_quant"]) for r in d["quant"] if r.get("Qu_quant")]
    return {"Qu_n": len(qu), "Qu_min": min(qu), "Qu_below_5_3": sum(v < F(5, 3) for v in qu),
            "quant_n": len(qq), "quant_min": min(qq),
            "quant_on_ladder": sorted({str(v) for v in qq if ladder(v)}),
            "quant_off_ladder": sorted({str(v) for v in qq if not ladder(v)})}

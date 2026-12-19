"""R570-R573 (notes/astra-line20.md): charge audit and FI test of the k_Y = 2 (R474) and k_Y = 7/3
(R471) hypercharges of the unprotected SU(3)^3 three-family pairs.

Author: opus-5.5-high (2026-12-16), seat B of the debate #529, astra's line (#130).

(ii) audit: every net chiral weight (CPT-antisymmetrised index of R088/R099) gets
    Q_em = p.(y + alpha_w / 2) per weight (T3 of SU(2)_L = p.alpha_w / 2). The confining group is
    SU(3)_c x (hidden non-abelian factors left unbroken by y). Charge quantisation of every
    confined composite holds iff some element h of the coweight lattice of the confining group
    has p.(q_em - h) integer on every weight (then exp(2 pi i Q) acts as a centre element);
    otherwise some colour- and hidden-singlet composite has fractional charge.
(i) FI test (one-sided): a D-flat direction for every non-anomalous U(1) made of SM-singlet,
    Y-neutral, hidden-singlet chiral weights with sum n_i q_A(i) of the sign that cancels the FI
    term (LP, exact rational check of the solution). Feasible => an FI vacuum exists at the level
    of abelian D-terms. Infeasible is NOT a proof (vector-like pairs absent from the net index).

Usage: python scripts/astra_line20_audit.py [OUT.json]
"""

from __future__ import annotations

import itertools
import json
import sys
from collections import Counter
from fractions import Fraction
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "tests"), str(ROOT / "scripts")]

import astra_line17_scan as A  # noqa: E402

DATA = json.loads((ROOT / "tests" / "data" / "astra_line18.json").read_text())


def _log(*a):
    print(*a, flush=True)


def cases() -> list[dict]:
    """The two k_Y = 2 pairs of R474 and the k_Y = 7/3 pair of R471 (data of astra-line18)."""
    out = []
    for r in DATA["k25"]["min_ky"]:
        if r["best"]["ky"] == "2":
            out.append({"name": "R474", "s1": r["s1"], "p": r["p"], "pair": r["pair"],
                        "y": r["best"]["y"], "ky": "2"})
    r = DATA["r470"]
    out.append({"name": "R471", "s1": r["s1"], "p": r["p"], "pair": r["pair"],
                "y": r["solution"]["y"], "ky": "7/3"})
    return out


def coweights(fac) -> list[list[Fraction]]:
    """Fundamental coweights of a simple factor (roots of norm 2: coweights = weights), as
    24-dim Cartan vectors in the coordinates of `charge` (p.v with p = w / SCALE)."""
    import strings4d.three_family_point as T
    sc = T.SCALE
    roots = [[Fraction(int(x), sc) for x in r] for r in fac.simple]
    g = [[T.dot(a, b) for b in roots] for a in roots]
    gi = _inv(g)
    return [[sum(gi[k][j] * roots[j][i] for j in range(len(roots))) for i in range(24)]
            for k in range(len(roots))]


def _inv(m):
    n = len(m)
    a = [list(r) + [Fraction(int(i == j)) for j in range(n)] for i, r in enumerate(m)]
    for c in range(n):
        p = next(r for r in range(c, n) if a[r][c] != 0)
        a[c], a[p] = a[p], a[c]
        a[c] = [x / a[c][c] for x in a[c]]
        for r in range(n):
            if r != c and a[r][c] != 0:
                f = a[r][c]
                a[r] = [x - f * y for x, y in zip(a[r], a[c], strict=True)]
    return [r[n:] for r in a]


def audit(case: dict) -> dict:
    import strings4d.three_family_point as T
    from strings4d.hidden_neutral_scan import (
        UntwistedData,
        chiral_weights_fast,
        net_spectrum_fast,
        weight_matrix,
    )
    from strings4d.hidden_shift_scan import shift_coordinates
    mo = A._model()
    _, b1, g1, _ = mo
    ts, facs = A.setup_point(tuple(case["s1"]), tuple(tuple(x) for x in case["p"]))
    c, w = case["pair"]
    y = [Fraction(t) for t in case["y"]]
    total = net_spectrum_fast(mo, shift_coordinates(mo, ts), UntwistedData(mo))
    wts = chiral_weights_fast(total, weight_matrix(g1, b1))
    _log(case['name'], 'spectrum', len(wts))
    hidden = [i for i in range(len(facs)) if i not in (c, w)]
    unbroken = [i for i in hidden if all(T.charge(r, y) == 0 for r in facs[i].simple)]
    broken = [i for i in hidden if i not in unbroken]
    sc = T.SCALE
    alpha = [Fraction(int(x), sc) for x in facs[w].simple[0]]
    q = [a + b / 2 for a, b in zip(y, alpha, strict=True)]
    left = [k for k, v in wts.items() if v > 0]          # left-handed weights (one per CPT pair)
    qem = {k: T.charge(k, q) for k in left}
    frac = [k for k in left if qem[k].denominator != 1]
    # confining group: colour + unbroken hidden factors
    conf = [c] + unbroken
    cw = {i: coweights(facs[i]) for i in conf}
    # candidate centre elements per factor: j * omega_k, deduplicated by their phases on `left`
    per = []
    for i in conf:
        seen = {}
        for om in cw[i]:
            ph = [T.charge(k, om) for k in left]
            den = max([x.denominator for x in ph] + [1])
            for j in range(den):
                key = tuple((j * x) % 1 for x in ph)
                seen.setdefault(key, (j, om))
        per.append(list(seen))
    _log('centre candidates', [len(x) for x in per], 'fractional', len(frac))

    target = [qem[k] % 1 for k in left]
    best = None
    for combo in itertools.product(*per):
        bad = sum(1 for n, t in enumerate(target) if (t - sum(x[n] for x in combo)) % 1 != 0)
        if best is None or bad < best:
            best = bad
            if bad == 0:
                break
    # colour-singlet + hidden-singlet fractional weights (free fractional charges)

    def is_singlet_weight(k):
        return all(T.charge(k, om).denominator == 1 for i in conf for om in cw[i])
    free_frac = [k for k in frac if is_singlet_weight(k)]
    # chirality under the kept group K = colour x weak x unbroken hidden x U(1)_Y: project the
    # CPT-antisymmetrised weight index onto the Cartan of K; a non-zero net at a projected weight
    # means a chiral (massless while K is unbroken) state
    basis = [[Fraction(int(x), sc) for x in r] for i in [c, w] + unbroken for r in facs[i].simple]
    basis.append(y)
    proj = Counter()
    for k, v in wts.items():
        proj[tuple(T.charge(k, u) for u in basis)] += v
    chiral_frac = sum(1 for k in frac if proj[tuple(T.charge(k, u) for u in basis)] != 0)
    chiral_free = sum(1 for k in free_frac if proj[tuple(T.charge(k, u) for u in basis)] != 0)
    # (i) FI LP
    _log("quantisation min violations", best, "free", len(free_frac), "chiral frac", chiral_frac)
    fi = fi_test(T, total, b1, g1, wts, facs, c, w, unbroken, y)
    return {"name": case["name"], "ky": case["ky"], "factors": len(facs),
            "hidden_unbroken": [facs[i].rank for i in unbroken],
            "hidden_broken": [facs[i].rank for i in broken],
            "left_weights": len(left), "fractional_weights": len(frac),
            "free_fractional_weights": len(free_frac),
            "quantisation_violations_min": best,
            "chiral_fractional_weights": chiral_frac, "chiral_free_fractional": chiral_free,
            "free_fractional_charges": sorted({str(qem[k]) for k in free_frac}), "fi": fi}


def fi_test(T, total, b1, g1, wts, facs, c, w, unbroken, y) -> dict:
    from scipy.optimize import linprog
    xa = T.anomalous_vector(total, b1, g1)
    if all(x == 0 for x in xa):
        return {"anomalous": False}
    keep = [facs[i] for i in [c, w] + unbroken]
    ys = T.u1_basis(b1, keep)                               # all U(1)'s commuting with K
    # non-anomalous U(1)'s: project out xa within span(ys)
    tr = sum(v * T.charge(k, xa) for k, v in wts.items() if v > 0)
    sign = 1 if tr > 0 else -1
    cand = []
    for k, v in wts.items():
        if v <= 0:
            continue
        if T.charge(k, y) != 0:
            continue
        if any(T.charge(k, r) != 0 for f in keep for r in f.simple):
            continue                                        # not a singlet (non-zero weight)
        cand.append(k)
    if not cand:
        return {"anomalous": True, "candidates": 0, "feasible": False}
    # D-terms: sum n_i (p_i . u) = 0 for u in ys orthogonal to xa; sum n_i p_i.xa = -sign
    aa = T.dot(xa, xa)
    perp = []
    for u in ys:
        cu = T.dot(u, xa) / aa
        perp.append([a - cu * b for a, b in zip(u, xa, strict=True)])
    aeq = [[float(T.charge(k, u)) for k in cand] for u in perp]
    aeq.append([float(T.charge(k, xa)) for k in cand])
    beq = [0.0] * len(perp) + [-float(sign)]
    res = linprog(np.zeros(len(cand)), A_eq=np.array(aeq), b_eq=np.array(beq),
                  bounds=[(0, None)] * len(cand), method="highs")
    out = {"anomalous": True, "trace_sign": sign, "candidates": len(cand),
           "u1s": len(ys), "feasible": bool(res.status == 0)}
    if res.status == 0:
        out["support"] = int(sum(1 for x in res.x if x > 1e-9))
    return out


def main():
    out = []
    for cs in cases():
        out.append(audit(cs))
        _log({k: v for k, v in out[-1].items() if k != "chiral_full"})
    if len(sys.argv) > 1:
        Path(sys.argv[1]).write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()

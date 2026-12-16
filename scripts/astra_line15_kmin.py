"""R329-R330: the minimal hypercharge normalisation k_Y of an embedding, over the rationals.

Usage: python scripts/astra_line15_kmin.py OUT.json [STAGE2.jsonl]
Owner question (via the parent agent, 2026-12-16): is there a structural obstruction to
unification? Does "colour and weak in different <g^3> factors" force k_Y > 5/3, or does
k_Y = 5/3 force the unified structure that makes the plane-3 thresholds universal?

For an embedding (point, colour factor c, weak factor w, kept factors K) and an exact SM
hypercharge y found by the staged search:
  * U: the Cartan directions of Gamma^g (x) R orthogonal to the roots of c, w and K, with Gram
    matrix G (LEFT_FORM); y = sum_i c_i u_i and k_Y = 2 c^T G c (long roots of length^2 2);
  * Q: the charges p.u_i of the states identified with the observed particles (the chiral
    highest weights under SU(3)_c x SU(2)_w whose Y under y is the SM value of their class:
    Q 1/6, d^c 1/3, u^c -2/3, L -1/2, e^c 1; conjugates with the opposite sign), plus one row
    for the anomalous U(1) (Y orthogonal to it: no Stueckelberg mass), target 0;
  * k_min = min 2 c^T G c over Q c = q_SM: 2 q^T (Q G^-1 Q^T)^+ q (exact, on an independent set
    of rows after checking consistency).
Variants: K as in the solution; K empty (every other factor broken: all hidden currents may
mix); and y restricted to the copy-1 Cartan (the "unified" embedding, no hidden mixing).
Also the split of k_Y = sum over copies of 2 |y_copy|^2 and the electric charges of all
chiral states (charge quantisation).
Author: opus-5.5-high (2026-12-16), astra's line (#130).
"""

import json
import sys
from collections import Counter
from fractions import Fraction
from pathlib import Path

import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "tests"), str(ROOT / "scripts")]

import astra_line15_scan as S15  # noqa: E402
from astra_line14_stage2 import hypercharges  # noqa: E402

import strings4d.three_family_point as TFP  # noqa: E402
from strings4d.hidden_neutral_scan import (  # noqa: E402
    UntwistedData,
    chiral_weights_fast,
    net_spectrum_fast,
    weight_matrix,
)
from strings4d.hidden_shift_scan import shift_coordinates  # noqa: E402
from strings4d.niemeier_e6_shift import unbroken_factors  # noqa: E402
from strings4d.three_family_point import (  # noqa: E402
    Factor,
    anomalous_vector,
    charge,
    decompose,
    dot,
    u1_basis,
)
from test_three_family_shift import model  # noqa: E402

SM = {"Q": Fraction(1, 6), "D": (Fraction(1, 3), Fraction(-2, 3)), "L": Fraction(-1, 2),
      "E": Fraction(1)}


def setup(ts):
    """(total, facs, chiral weights) of the point with 6 x total shift ts."""
    mo = model()
    m, b1, g1, _ = mo
    total = net_spectrum_fast(mo, shift_coordinates(mo, ts), UntwistedData(mo))
    facs = [Factor(c, rs) for c, rs in unbroken_factors(m, ts / 6)]
    return total, facs, chiral_weights_fast(total, weight_matrix(g1, b1))


def chiral_hw(w, facs, colour, weak):
    """[(colour labels, weak dim, multiplicity, weight)] of the left-handed states."""
    pos = Counter({k: 1 for k, v in w.items() if v > 0})
    hw = decompose(pos, [facs[colour], facs[weak]])
    return [(facs[colour].labels(k), facs[weak].dim(k), n, k) for k, n in hw.items()]


def sm_class(lab, wd, colour3):
    if lab == (0, 0):
        return ("L" if wd == 2 else "E"), 1
    sign = 1 if lab == colour3 else -1
    return ("Q", sign) if wd == 2 else ("D", -sign)


def observed(states, y, colour3):
    """The states whose Y is the SM value of their class (sign-adjusted for conjugates)."""
    out = []
    for lab, wd, n, k in states:
        if lab not in ((0, 0), (1, 0), (0, 1)) or wd > 2:
            continue
        cl, sign = sm_class(lab, wd, colour3)
        val = charge(k, y)
        tgt = SM[cl]
        if (cl in ("Q", "D") and sign * val in (tgt if cl == "D" else (tgt,))) or \
                (cl in ("L", "E") and val == tgt):
            out.append((cl, n, k, val))
    return out


def kmin(basis, rows_w, targets, extra_rows=()):
    """min 2 c^T G c over {c : (w_j . u) c = t_j} (+ extra (vector, target) rows on y), or None
    if inconsistent. basis: list of 24-dim y vectors."""
    n = len(basis)
    if n == 0:
        return None
    g = sp.Matrix(n, n, lambda i, j: sp.Rational(str(dot(basis[i], basis[j]))))
    rows = [[sp.Rational(str(charge(wt, u))) for u in basis] for wt in rows_w]
    rows += [[sp.Rational(str(dot(v, u))) for u in basis] for v, _ in extra_rows]
    rhs = [sp.Rational(str(t)) for t in targets] + [sp.Rational(str(t)) for _, t in extra_rows]
    a = sp.Matrix(rows)
    b = sp.Matrix(rhs)
    aug = a.row_join(b)
    if aug.rank() != a.rank():
        return None
    _, piv = a.T.rref()                     # independent rows
    ar, br = a.extract(list(piv), list(range(n))), b.extract(list(piv), [0])
    gi = g.inv()
    mmat = ar * gi * ar.T
    lam = mmat.inv() * br
    c = gi * ar.T * lam
    return Fraction(str(2 * (c.T * g * c)[0]))


def copy_split(y):
    """2 |y_copy|^2 for copies 0..3 (LEFT_FORM is block diagonal by copy)."""
    out = []
    for cp in range(4):
        z = [t if 6 * cp <= i < 6 * cp + 6 else Fraction(0) for i, t in enumerate(y)]
        out.append(str(2 * dot(z, z)))
    return out


def analyse(ts, colour, weak, kept, colour3, y, label):
    _, b1, g1, _ = model()
    total, facs, w = setup(ts)
    states = chiral_hw(w, facs, colour, weak)
    obs = observed(states, y, colour3)
    anom = anomalous_vector(total, b1, g1)
    rows_w = [k for _, _, k, _ in obs]
    tg = [v for *_, v in obs]
    res = {"label": label, "ky": str(2 * dot(y, y)), "copy_split": copy_split(y),
           "observed": dict(Counter(c for c, *_ in obs))}
    variants = {"kept": kept, "all_broken": []}
    for name, kp in variants.items():
        basis = u1_basis(b1, [facs[colour], facs[weak]] + [facs[h] for h in kp])
        k = kmin(basis, rows_w, tg, [(anom, 0)])
        res["kmin_" + name] = None if k is None else str(k)
    # copy-1 only: U(all broken) intersected with copy-1 coordinates
    basis = u1_basis(b1, [facs[colour], facs[weak]])
    bm = sp.Matrix([[sp.Rational(str(t)) for t in u] for u in basis])
    outside = [j for j in range(24) if not 6 <= j < 12]
    null = bm.extract(list(range(bm.rows)), outside).T.nullspace()
    c1 = [[Fraction(str(t)) for t in (v.T * bm)] for v in null]
    k1 = kmin(c1, rows_w, tg, [(anom, 0)]) if c1 else None
    res["copy1_dim"] = len(c1)
    res["kmin_copy1_only"] = None if k1 is None else str(k1)
    qem = Counter()
    for lab, wd, n, k in states:
        val = charge(k, y)
        t3s = [Fraction(j, 2) for j in range(-(wd - 1), wd, 2)]
        for t3 in t3s:
            q = val + t3
            frac = (q * 3).denominator != 1 if lab != (0, 0) else q.denominator != 1
            qem["fractional" if frac else "integral"] += n
    res["em_charges"] = dict(qem)
    return res


def jobs(stage2: Path | None):
    """(label, 6 x total shift, colour, weak, kept, colour3, k_Y wanted or None) for: P2 (R116,
    visible pair, old copy-1 shift), the 36 hypercharge pairs of R247 (tests/data), and the
    line-15 records with a hypercharge (stage2.jsonl of scripts/astra_line15_stage2.py)."""
    from test_copy0_shift_scan import total_shift
    out = [("P2 (R116)", total_shift((0, 0, 0, 0), (0, 0, 2, 0, 0, 1), (0, 1, 0, 0, 1, 1)),
            None, None, None, None, None)]
    d14 = json.loads((ROOT / "tests" / "data" / "astra_line14_pairs.json").read_text())
    for key, v in sorted(d14["points"].items()):
        p = tuple(tuple(int(c) for c in t) for t in key.split("/"))
        for r in v["pairs"]:
            if len(r) > 7 and r[7]:
                kys = sorted(Fraction(k) for k in r[7])
                out.append((f"R247 {key} {r[:2]}", total_shift(*p), r[0], r[1], None,
                            (1, 0) if r[4] > 0 else (0, 1), kys[0]))
    if stage2 is not None and stage2.exists():
        seen = set()
        for x in stage2.read_text().splitlines():
            r = json.loads(x)
            for sol in r["sols"]:
                if not sol["determined"]:
                    continue
                key = (str(r["s1"]), str(r["p"]), str(r["pair"]), sol["ky"], sol["broken"])
                if key in seen:
                    continue
                seen.add(key)
                c, wk = r["pair"]
                p = tuple(tuple(t) for t in r["p"])
                out.append((f"line15 {''.join(map(str, r['s1']))} {r['p']} {r['pair']} "
                            f"broken {sol['broken']}", S15.total_shift1(tuple(r["s1"]), *p),
                            c, wk, sol["broken"], (1, 0) if r["net"] > 0 else (0, 1),
                            Fraction(sol["ky"])))
    return out


def visible_pair(facs, w):
    from astra_line14_pairs import pair_counts
    vis = {i for i, f in enumerate(facs) if f.copy == 1}
    return next((c, s, n) for c, s, n, _ in pair_counts(w, facs)
                if c in vis and s in vis and abs(n) == 3)


def main():
    TFP.SCALE = S15.FINE_SCALE
    out = []
    for label, ts, c, wk, broken, c3, want in jobs(Path(sys.argv[2]) if len(sys.argv) > 2
                                                    else None):
        total, facs, w = setup(ts)
        if c is None:
            c, wk, n = visible_pair(facs, w)
            c3 = (1, 0) if n > 0 else (0, 1)
        kept = [i for i in range(len(facs)) if i not in (c, wk, broken)]
        _, sols = hypercharges(total, facs, w, c, wk, kept, c3, 20000, subspaces=True)
        ys = sorted((y for y, det in sols if det), key=lambda y: dot(y, y))
        if want is not None:
            ys = [y for y in ys if 2 * dot(y, y) == want] or ys
        for y in ys[:1]:
            out.append(analyse(ts, c, wk, kept, c3, y, label))
            out[-1]["n_solutions"] = len(ys)
            print(json.dumps(out[-1]), flush=True)
    Path(sys.argv[1]).write_text(json.dumps(out, indent=0) + "\n")


if __name__ == "__main__":
    main()

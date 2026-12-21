"""R325-R326: other copy-1 (visible) shifts, with colour and weak split under <g^3>.

Usage: python scripts/astra_line15_scan.py classify
       python scripts/astra_line15_scan.py scan OUTDIR [SECONDS] [Y0ZERO]
       python scripts/astra_line15_scan.py summary OUTDIR DATA.json

The R099/R112 scan keeps the copy-1 shift fixed (root coordinates 000123 of astra's Gram,
Dynkin labels (0, 6, 0, -4, 0, 3)); R245 showed that then colour and both visible SU(2)'s sit
in one SO(10) of <g^3>. Here the copy-1 shift is an E6 Kac point s1 (6 V1 = sum s1_i omega_i,
sum marks * s1 <= 6: order dividing 6, primes 2 and 3 only), like copies 2 and 3.

* classify: for each of the 139 E6 Kac points, the simple factors of copy 1 left by V1 (N = 1),
  by 3 V1 (<g^3>, plane 2) and by 2 V1 (<g^2>, plane 3), and the (SU(3), SU(2)) pairs of the
  N = 1 algebra whose two factors lie in different <g^3> factors (SPLIT, 9 points).
* scan: for every s1 in SPLIT, the level-matched points (s0, s2, s3) (6 x total shift in
  Gamma^g, a.g1.a = 0 mod 12; same test as R112) in a fixed order (y0 = 0 first, then the rest
  shuffled with seed 20261216); with Y0ZERO = 1 only y0 = 0. For every point one JSON line in
  OUTDIR/scan.jsonl with the unbroken factors and the net (3, 2) count of every SU(3) x SU(2)
  pair (scripts/astra_line14_pairs.pair_counts); the spectrum of points where a copy-1 pair
  split under <g^3> has |net| = 3 goes to OUTDIR/spec.pkl.
Author: opus-5.5-high (2026-12-16), astra's line (#130).
"""

import json
import pickle
import random
import sys
import time
from itertools import product
from pathlib import Path

import numpy as np
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "tests"), str(ROOT / "scripts")]

from astra_line14_pairs import pair_counts  # noqa: E402

import strings4d.three_family_point as TFP  # noqa: E402
from strings4d.hidden_neutral_scan import (  # noqa: E402
    UntwistedData,
    chiral_weights_fast,
    net_spectrum_fast,
    weight_matrix,
)
from strings4d.hidden_shift_scan import (  # noqa: E402
    MARKS_E6,
    copy0_shift,
    d4_kac_points,
    shift_coordinates,
)
from strings4d.niemeier_e6 import E6_CARTAN  # noqa: E402
from strings4d.niemeier_e6_shift import unbroken_factors  # noqa: E402
from strings4d.three_family_point import Factor  # noqa: E402
from test_three_family_shift import model  # noqa: E402

# Six of the nine copy-1 shifts below are not in the E6 root lattice (s1_1 - s1_3 + s1_5 -
# s1_6 != 0 mod 3): V1 has root coordinates in 1/18 and the left momenta p have 18 p integral.
# three_family_point keeps weights as SCALE p (default 6); string_thresholds reads SCALE too.
# The scripts set SCALE = 18 in main(); the tests set it in a fixture and restore it.
FINE_SCALE = 18

KAC = [s for s in product(range(7), repeat=6)
       if sum(a * b for a, b in zip(MARKS_E6, s, strict=True)) <= 6]


def e6_roots() -> list[np.ndarray]:
    """The 72 roots of E6 in Bourbaki root coordinates."""
    cm = np.array(E6_CARTAN.tolist(), dtype=int)
    pos = {tuple(int(i == j) for j in range(6)) for i in range(6)}
    front = list(pos)
    while front:
        new = []
        for r in front:
            for i in range(6):
                b = np.array(r)
                b[i] += 1
                if b @ cm @ b == 2 and tuple(b) not in pos:
                    pos.add(tuple(b))
                    new.append(tuple(b))
        front = new
    p = [np.array(r) for r in sorted(pos)]
    return p + [-r for r in p]


def copy1_components(s1, k: int) -> list[list[np.ndarray]]:
    """Simple factors (lists of roots) of the copy-1 algebra fixed by k V1, V1 = s1 / 6 in
    Dynkin labels: roots alpha with k s1.alpha = 0 mod 6."""
    cm = np.array(E6_CARTAN.tolist(), dtype=int)
    rs = [r for r in e6_roots() if (k * int(np.dot(s1, r))) % 6 == 0]
    comps: list = []
    for v in rs:
        hit = [c for c in comps if any(v @ cm @ u != 0 for u in c)]
        comps = [c for c in comps if all(c is not h for h in hit)]
        comps.append([v] + [u for h in hit for u in h])
    return comps


def _label(c) -> str:
    rank = int(np.linalg.matrix_rank(np.array(c)))
    return f"{len(c) + rank}/{rank}"


def classify(s1) -> dict:
    """Copy-1 factors as 'dim/rank' for N = 1, <g^3>, <g^2>, and the split pairs (index of the
    SU(3), index of the SU(2) among the N = 1 SU(3)'s and SU(2)'s) whose <g^3> factors differ."""
    c1, c3, c2 = (copy1_components(s1, k) for k in (1, 3, 2))

    def where(c, cl):
        return next(i for i, x in enumerate(cl) if any((c[0] == u).all() for u in x))

    su3 = [c for c in c1 if _label(c) == "8/2"]
    su2 = [c for c in c1 if _label(c) == "3/1"]
    split = [[i, j] for i, a in enumerate(su3) for j, b in enumerate(su2)
             if where(a, c3) != where(b, c3)]
    return {"s1": list(s1), "n1": sorted(map(_label, c1)), "g3": sorted(map(_label, c3)),
            "g2": sorted(map(_label, c2)), "split": split}


SPLIT = [(0, 0, 0, 1, 0, 0), (0, 0, 0, 1, 0, 1), (0, 0, 0, 1, 0, 2), (0, 0, 0, 1, 0, 3),
         (1, 0, 0, 1, 0, 0), (1, 0, 0, 1, 0, 2), (2, 0, 0, 1, 0, 0), (2, 0, 0, 1, 0, 1),
         (3, 0, 0, 1, 0, 0)]


def total_shift1(s1, s0, s2, s3) -> sp.Matrix:
    """6 x total shift (1 x 30): Kac points s1, s2, s3 on copies 1-3 and D4 Kac point s0."""
    ci = E6_CARTAN.inv()
    s = sp.zeros(1, 30)
    s[0, :6] = copy0_shift(s0)
    for c, k in ((1, s1), (2, s2), (3, s3)):
        s[0, 6 * c:6 * c + 6] = sp.Matrix([k]) * ci
    return s


def level_matched_points1(copy1_root_coords) -> list[tuple]:
    """All (s0, s2, s3) with 6 x total shift in Gamma^g and level matched, copy 1 carrying the
    6 x shift with the given root coordinates (float test to 1e-6, entries multiples of 1/3)."""
    _, b1, g1, _ = model()
    bm = np.array(b1.tolist(), dtype=float)
    proj = bm.T @ np.linalg.inv(bm @ bm.T)
    gm = np.array(g1.tolist(), dtype=float)
    ci = E6_CARTAN.inv()
    ys = np.array([np.array((sp.Matrix([s]) * ci).tolist(), dtype=float)[0] for s in KAC])
    v2, v3 = np.zeros((len(KAC), 30)), np.zeros((len(KAC), 30))
    v2[:, 12:18], v3[:, 18:24] = ys, ys
    a2, a3 = v2 @ proj, v3 @ proj
    out = []
    for s0 in d4_kac_points():
        v = np.zeros(30)
        v[6:12] = np.array(copy1_root_coords, dtype=float)
        v[:6] += np.array(copy0_shift(s0).tolist(), dtype=float)[0]
        a = (v @ proj)[None, None, :] + a2[:, None, :] + a3[None, :, :]
        for i, j in zip(*np.nonzero(np.abs(a - np.round(a)).max(-1) < 1e-6), strict=True):
            ar = np.round(a[i, j])
            if np.abs(ar @ bm - (v + v2[i] + v3[j])).max() > 1e-6:
                continue
            if int(round(ar @ gm @ ar)) % 12 == 0:
                out.append((tuple(s0), KAC[i], KAC[j]))
    return out


def root_coords(s1) -> list:
    return list(sp.Matrix([s1]) * E6_CARTAN.inv())


def ordered_points(s1) -> list[tuple]:
    pts = sorted(level_matched_points1([float(x) for x in root_coords(s1)]))
    first = [p for p in pts if not any(p[0])]
    rest = [p for p in pts if any(p[0])]
    random.Random(20261216).shuffle(rest)
    return first + rest


def split_pairs(facs, s1) -> list[tuple[int, int]]:
    """(c, w) indices into facs: copy-1 SU(3) and SU(2) in different <g^3> factors of copy 1."""
    c3 = copy1_components(s1, 3)
    lf = np.array([np.array(c, dtype=float) for comp in c3 for c in comp])
    owner = [k for k, comp in enumerate(c3) for _ in comp]

    def comp_of(f):
        r = f.pos[0][6:12] / TFP.SCALE    # SCALE x root, copy-1 root coordinates
        hit = [owner[i] for i, u in enumerate(lf) if np.allclose(u, r)]
        assert hit
        return hit[0]

    one = [i for i, f in enumerate(facs) if f.copy == 1]
    su3 = [i for i in one if len(facs[i].pos) == 3 and facs[i].rank == 2]
    su2 = [i for i in one if len(facs[i].pos) == 1]
    return [(c, w) for c in su3 for w in su2 if comp_of(facs[c]) != comp_of(facs[w])]


def scan(out: Path, budget: float, y0zero: bool):
    t0 = time.time()
    out.mkdir(parents=True, exist_ok=True)
    mo = model()
    m, b1, g1, _ = mo
    unt, wm = UntwistedData(mo), weight_matrix(g1, b1)
    fj = out / "scan.jsonl"
    done = set()
    if fj.exists():
        done = {json.dumps([json.loads(x)["s1"], json.loads(x)["p"]])
                for x in fj.read_text().splitlines()}
    # round robin over the nine s1 so that a bounded run covers all of them evenly
    lists = [[(s1, p) for p in ordered_points(s1) if not y0zero or not any(p[0])]
             for s1 in SPLIT]
    order = [x for tup in zip(*lists, strict=False) for x in tup]
    order += [x for lst in lists for x in lst[min(map(len, lists)):]]
    with fj.open("a") as fh:
        for s1, p in order:
            key = [list(s1), [list(x) for x in p]]
            if json.dumps(key) in done:
                continue
            if time.time() - t0 > budget:
                break
            ts = total_shift1(s1, *p)
            a = shift_coordinates(mo, ts)
            total = net_spectrum_fast(mo, a, unt)
            facs = [Factor(c, rs) for c, rs in unbroken_factors(m, ts / 6)]
            w = chiral_weights_fast(total, wm)
            pc = pair_counts(w, facs)
            sp_ = split_pairs(facs, s1)
            hit = [[c, s, n] for c, s, n, _ in pc if (c, s) in sp_ and abs(n) == 3]
            if hit:
                with (out / "spec.pkl").open("ab") as fp:
                    pickle.dump((s1, p, total), fp)
            fh.write(json.dumps({"s1": key[0], "p": key[1],
                                 "facs": [[f.copy, len(f.pos), f.rank] for f in facs],
                                 "pairs": pc, "split": [list(x) for x in sp_],
                                 "hit": hit}) + "\n")
            fh.flush()


def main():
    TFP.SCALE = FINE_SCALE
    if sys.argv[1] == "classify":
        for s1 in KAC:
            r = classify(s1)
            if r["split"]:
                print(json.dumps(r))
        return
    if sys.argv[1] == "scan":
        scan(Path(sys.argv[2]), float(sys.argv[3]) if len(sys.argv) > 3 else 1500,
             len(sys.argv) > 4 and sys.argv[4] == "1")


if __name__ == "__main__":
    main()


# ------------------------------------------------------------------ R329: unified embeddings
#
# Group theory of copy 1 alone (exact, rational): the hypercharges inside the copy-1 Cartan that
# give one 27 of E6 a full SM family (Q 1/6, u^c -2/3, d^c 1/3, L -1/2, e^c 1), for colour and
# weak = a split pair of the N = 1 algebra. The other 27 states are left free.


def e6_27_weights() -> list[sp.Matrix]:
    """The 27 weights of the fundamental of E6 (orbit of omega_1), root coordinates."""
    ci = E6_CARTAN.inv()
    cm = E6_CARTAN
    top = sp.Matrix([[1, 0, 0, 0, 0, 0]]) * ci
    seen, front = {tuple(top)}, [top]
    while front:
        new = []
        for lam in front:
            lab = lam * cm
            for i in range(6):
                for k in range(1, int(lab[i]) + 1):
                    mu = lam - k * sp.Matrix([[int(j == i) for j in range(6)]])
                    if tuple(mu) not in seen:
                        seen.add(tuple(mu))
                        new.append(mu)
        front = new
    return [sp.Matrix([list(t)]) for t in sorted(seen)]


def _span_roots(comp) -> sp.Matrix:
    return sp.Matrix([[int(x) for x in r] for r in comp])


def unified_hypercharges(s1, colour_idx, weak_idx) -> list[dict]:
    """All copy-1 y (root coordinates, k_Y = 2 y.C.y) orthogonal to colour and weak that give
    the 27 one SM family (colour3 = the colour Dynkin label read as '3' chosen so that the
    quark doublet is a (3, 2)), with: whether y commutes with the other copy-1 factors, and
    whether y lies in the <g^2> / <g^3> factor holding colour (plane-3 / plane-2 universality of
    all three couplings: then b'_Y = b'_3 = b'_2 there)."""
    from itertools import product as iprod
    cm = E6_CARTAN
    c1 = copy1_components(s1, 1)
    su3 = [c for c in c1 if _label(c) == "8/2"]
    su2 = [c for c in c1 if _label(c) == "3/1"]
    col, wk = su3[colour_idx], su2[weak_idx]
    roots = _span_roots(col).col_join(_span_roots(wk))
    basis = (roots * cm).nullspace()                     # y (column) with alpha.C.y = 0
    # colour simple roots and weak root, to read labels
    cpos = [r for r in col if sum(r) > 0]
    csimple = [r for r in cpos if not any(np.array_equal(r - a, b) for a in cpos for b in cpos)]
    wroot = next(r for r in wk if sum(r) > 0)
    groups: dict = {}
    for lam in e6_27_weights():
        f = tuple(sp.nsimplify((lam * cm * u)[0]) for u in basis)
        lab = tuple(int((lam * cm * sp.Matrix([list(a)]).T)[0]) for a in csimple)
        wl = int((lam * cm * sp.Matrix([list(wroot)]).T)[0])
        groups.setdefault(f, []).append((lab, wl))
    kinds = {}
    for f, ws in groups.items():
        n, wls = len(ws), {wl for _, wl in ws}
        wdim = 2 if wls == {1, -1} else 1
        cdim = n // wdim
        kinds[f] = (cdim, wdim, ws)
    out = []
    q = [f for f, (cd, wd, _) in kinds.items() if cd == 3 and wd == 2]
    tr = [f for f, (cd, wd, _) in kinds.items() if cd == 3 and wd == 1]
    lep = [f for f, (cd, wd, _) in kinds.items() if cd == 1 and wd == 2]
    sing = [f for f, (cd, wd, _) in kinds.items() if cd == 1 and wd == 1]

    def colour_of(f):
        return sorted(lab for lab, _ in kinds[f][2])

    sols = set()
    for fq, fu, fd, fl, fe in iprod(q, tr, tr, lep, sing):
        if fu == fd or colour_of(fu) != colour_of(fd) or colour_of(fu) == colour_of(fq):
            continue                                     # u^c, d^c conjugate to Q's triplet
        a = sp.Matrix([list(f) for f in (fq, fu, fd, fl, fe)])
        b = sp.Matrix([sp.Rational(1, 6), sp.Rational(-2, 3), sp.Rational(1, 3),
                       sp.Rational(-1, 2), 1])
        try:
            sol, params = a.gauss_jordan_solve(b)
        except ValueError:
            continue
        if params.shape[0]:
            sol = sol.subs({p: 0 for p in params})
            free = True
        else:
            free = False
        y = sum((sol[i] * basis[i] for i in range(len(basis))), sp.zeros(6, 1))
        sols.add((tuple(y), free))
    g2, g3 = copy1_components(s1, 2), copy1_components(s1, 3)
    others = [c for c in c1 if c is not col and c is not wk]
    for yt, free in sorted(sols):
        y = sp.Matrix([list(yt)]).T
        ky = 2 * (y.T * cm * y)[0]
        comm = [all((sp.Matrix([list(r)]) * cm * y)[0] == 0 for r in c) for c in others]

        def inside(comps, y=y):
            hold = next(c for c in comps if any(np.array_equal(col[0], u) for u in c))
            span = _span_roots(hold).T
            return span.rank() == span.row_join(y).rank()
        out.append({"y": [str(t) for t in yt], "ky": str(ky), "free": free,
                    "commutes_with_other_copy1_factors": comm,
                    "in_g2_colour_factor": inside(g2), "in_g3_colour_factor": inside(g3)})
    return out

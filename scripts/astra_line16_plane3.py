"""R350-: which copy-1 shifts have a universal plane-3 threshold for colour and weak.

Usage: python scripts/astra_line16_plane3.py classify OUT.json
       python scripts/astra_line16_plane3.py summary SCAN.jsonl OUT.json

For every E6 Kac point s1 of copy 1 (139, order dividing 6) and every (SU(3), SU(2)) pair of the
copy-1 N = 1 algebra, decide whether the plane-3 (<g^2>) threshold integrands of the two factors
are forced equal by a lattice symmetry that lives in copy 1 alone:

* the untwisted (1, g^2) block is sum_{p in Lambda} e(W.p) Q_a(p)^2 q^{p_L^2/2} qbar^{p_R^2/2}
  (strings4d.r235_constant); its other seven sectors are S and T transforms of it;
* an isometry s of the E6 lattice of copy 1, extended by the identity on copies 0, 2, 3 and on
  the plane-3 momenta, maps Lambda to itself and keeps e(W.p) iff
  (i)  it keeps the character z -> e(2 V1.z) on the root lattice: (s - 1) s1 = 0 mod 3, and
  (ii) it fixes the glue class omega_1 + E6 and keeps the phase there:
       omega_1 s - omega_1 in Z^6 and 2 V1.(omega_1 s - omega_1) in Z;
  (Lambda projects to copy 1 inside the weight lattice E6* = E6 + {0, +-omega_1}; (ii) for
  omega_1 gives it for -omega_1, so the test does not depend on copies 0, 2, 3);
* then theta[(beta.p)^2] = theta[(alpha.p)^2] for every beta in the orbit of alpha under the
  group H of such s, so the colour and weak integrands are equal at every mass level if the weak
  root is in the orbit of the colour root (up to sign).

Elements -w (w in W(E6)) move omega_1 to the class of -omega_1: they need partners on copies 2,
3 (R295) and depend on the point; they are counted separately (H_minus).
Author: opus-5.5-high (2026-12-16), astra's line (#130). Note: notes/astra-line16.md.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "tests"), str(ROOT / "scripts")]

from strings4d.niemeier_e6 import E6_CARTAN  # noqa: E402

CM = np.array(E6_CARTAN.tolist(), dtype=np.int64)
OM1_3 = np.array((3 * E6_CARTAN.inv()[0, :]).tolist(), dtype=np.int64)[0]   # 3 omega_1


_GROUP: list = []


def e6_aut() -> np.ndarray:
    """Aut(E6 lattice) = W(E6) x {+-1} (103680 integer matrices, rows act z -> z s);
    the first 51840 are W(E6)."""
    if not _GROUP:
        from strings4d.r255_sturm import aut_group
        _GROUP.append(np.array(aut_group(CM)))
    return _GROUP[0]


def symmetry_groups(s1) -> dict:
    """H_plus (in W(E6), conditions (i) and (ii)) and H_minus (in -W(E6), condition (i) and
    omega_1 -> -omega_1 class) as index arrays into e6_aut()."""
    g = e6_aut()
    s = np.array(s1, dtype=np.int64)
    eye = np.eye(6, dtype=np.int64)
    char = np.all(((g - eye) @ s) % 3 == 0, axis=1)
    img = np.einsum("j,njk->nk", OM1_3, g)              # 3 omega_1 s
    plus_cls = np.all((img - OM1_3) % 3 == 0, axis=1)
    minus_cls = np.all((img + OM1_3) % 3 == 0, axis=1)
    # 2 V1.(omega_1 s - omega_1) = s1.(omega_1 s - omega_1)/3 (root coordinates)
    ph = ((img - OM1_3) // 3) @ s
    glue = plus_cls & (ph % 3 == 0)
    n = len(g)
    return {"plus": np.nonzero(char & glue & (np.arange(n) < n // 2))[0],
            "minus": np.nonzero(char & minus_cls & (np.arange(n) >= n // 2))[0]}


def orbit(root: np.ndarray, idx: np.ndarray) -> set:
    g = e6_aut()[idx]
    return {tuple(r) for r in np.einsum("j,njk->nk", root, g)}


def classify_s1(s1) -> list[dict]:
    """Every (SU(3), SU(2)) pair of copy 1 at s1, with its <g^3> and <g^2> factors and whether
    H_plus links colour to weak."""
    import astra_line15_scan as S15
    c1, c3, c2 = (S15.copy1_components(s1, k) for k in (1, 3, 2))

    def where(c, cl):
        return next(i for i, x in enumerate(cl) if any((c[0] == u).all() for u in x))
    su3 = [c for c in c1 if S15._label(c) == "8/2"]
    su2 = [c for c in c1 if S15._label(c) == "3/1"]
    if not su3 or not su2:
        return []
    grp = symmetry_groups(s1)
    out = []
    for i, a in enumerate(su3):
        for j, b in enumerate(su2):
            same2 = where(a, c2) == where(b, c2)
            orb = orbit(np.array(a[0]), grp["plus"])
            wk = tuple(np.array(b[0]))
            linked = wk in orb or tuple(-np.array(wk)) in orb
            orbm = orbit(np.array(a[0]), np.concatenate([grp["plus"], grp["minus"]]))
            linked_m = wk in orbm or tuple(-np.array(wk)) in orbm
            out.append({"s1": list(s1), "su3": i, "su2": j,
                        "split_g3": where(a, c3) != where(b, c3),
                        "same_g2": bool(same2),
                        "g2": sorted(map(S15._label, c2)),
                        "linked_plus": bool(linked), "linked_with_minus": bool(linked_m),
                        "h_plus": int(len(grp["plus"])), "h_minus": int(len(grp["minus"]))})
    return out


def point_setup(s1, p):
    """Model data of a line-15 point: model, shift coordinates, unbroken factors (SCALE 18)."""
    import astra_line15_scan as S15

    import strings4d.three_family_point as TFP
    from strings4d.hidden_shift_scan import shift_coordinates
    from strings4d.niemeier_e6_shift import unbroken_factors
    from strings4d.three_family_point import Factor
    from test_three_family_shift import model
    TFP.SCALE = S15.FINE_SCALE
    mo = model()
    ts = S15.total_shift1(tuple(s1), *[tuple(x) for x in p])
    facs = [Factor(c, rs) for c, rs in unbroken_factors(mo[0], ts / 6)]
    return mo, shift_coordinates(mo, ts), facs, ts


def plane3_blocks(mo, a, facs, colour, weak, y=None):
    """plane3_lattice of the point and block_data of copies 1-3 with the weak, colour and Y
    linear forms; the coset representatives as exact fractions per block."""
    from fractions import Fraction as Fr

    import strings4d.three_family_point as TFP
    from strings4d.r235_constant import plane3_lattice
    from strings4d.r255_sturm import block_data
    lat = plane3_lattice(mo[0], a)
    forms = np.zeros((3, 30))
    forms[0, :24] = facs[weak].pos[0].astype(float) / TFP.SCALE
    forms[1, :24] = facs[colour].pos[0].astype(float) / TFP.SCALE
    if y is not None:
        forms[2, :24] = [float(t) for t in y]
    bds = block_data(lat, forms)
    cos = [tuple(tuple(Fr(int(x.p), int(x.q)) for x in part) for part in c)
           for c in lat["untwisted"]]
    return lat, bds, cos


def _vec_mat(d, s):
    return tuple(sum(d[i] * int(s[i, k]) for i in range(6)) for k in range(6))


def _mod1(v):
    return tuple(x - (x.numerator // x.denominator) for x in v)


def _scaled(v):
    from math import lcm
    den = lcm(*[x.denominator for x in v])
    return np.array([int(x * den) for x in v], dtype=np.int64), den


def global_link(bds, cos, groups=None) -> dict:
    """Search a block-diagonal automorphism (1, s1, s2, s3, 1) of Lambda (copy 0 and plane 3
    fixed) that keeps e(W.p) on all of Lambda and maps the colour form to +-(weak form):
    s1 l_c = +-l_w. Conditions: each s_j keeps the character of L_j (s a_j - a_j integral);
    the image of every coset of Lambda / M is a coset; the total phase
    sum_j a_j.(delta_j s_j - delta_j) is an integer on every coset. Then the untwisted (1, g^2)
    colour and weak series agree at all orders. Exact integer arithmetic, vectorised over the
    103680 isometries of each copy (independent of the root-coordinate criterion below)."""
    from strings4d.r255_sturm import aut_group
    if groups is None:
        groups = [np.array(aut_group(b["G"])) for b in bds]
    groups = [np.asarray(g) for g in groups]
    lc, dc = _scaled(bds[0]["lins"]["c"])
    lw, dw = _scaled(bds[0]["lins"]["w"])
    cosset = {tuple(tuple(_mod1(part)) for part in c) for c in cos}

    def table(j):
        g, bd = groups[j - 1], bds[j - 1]
        a, da = _scaled(bd["a"])
        ok = np.all((np.einsum("nik,k->ni", g, a) - a) % da == 0, axis=1)
        dvals = sorted({c[j] for c in cos})
        keys = []
        for d in dvals:
            d3, dd = _scaled(d) if any(d) else (np.zeros(6, dtype=np.int64), 1)
            img = np.einsum("i,nik->nk", d3, g)                 # dd * (d s)
            ph = ((img - d3) @ a) % (dd * da)                   # dd da a.(d s - d)
            keys.append((d, dd, img % dd, ph, dd * da))
        return ok, keys

    tabs = {j: table(j) for j in (1, 2, 3)}
    g1 = groups[0]
    img_c = np.einsum("nik,k->ni", g1, lc)                      # s l_c, scaled by dc
    hit = (np.all(img_c * dw == lw * dc, axis=1) | np.all(img_c * dw == -lw * dc, axis=1))
    cand = {}
    for j in (1, 2, 3):
        ok, keys = tabs[j]
        mask = ok & hit if j == 1 else ok
        idx = np.nonzero(mask)[0]
        rows = {}
        for n in idx:
            k = tuple((tuple(int(x) for x in img[n]), int(ph[n])) for _, _, img, ph, _ in keys)
            rows.setdefault(k, n)
        cand[j] = (rows, keys)

    def image_and_phase(j, key, d):
        keys = cand[j][1]
        pos = [kk[0] for kk in keys].index(d)
        _, dd, _, _, mod = keys[pos]
        img, ph = key[pos]
        from fractions import Fraction as Fr
        return tuple(Fr(x, dd) for x in img), Fr(ph, mod)
    for k1, n1 in cand[1][0].items():
        for k2, n2 in cand[2][0].items():
            for k3, n3 in cand[3][0].items():
                good = True
                for c in cos:
                    im = [image_and_phase(j, k, c[j]) for j, k in ((1, k1), (2, k2), (3, k3))]
                    img = (tuple(_mod1(c[0])), *(tuple(_mod1(x[0])) for x in im),
                           tuple(_mod1(c[4])))
                    if img not in cosset or sum(x[1] for x in im) % 1:
                        good = False
                        break
                if good:
                    return {"found": True, "s": (g1[n1], groups[1][n2], groups[2][n3]),
                            "n_cand1": len(cand[1][0])}
    return {"found": False, "n_cand1": len(cand[1][0])}


def numeric_check(lat, bds, lmax: float = 3.0) -> dict:
    """Independent float check of the untwisted and twisted plane-3 series: the largest
    colour - weak coefficient (relative to the largest colour coefficient) up to
    p_L^2/2, |p_R|^2/2 <= lmax (strings4d.r235_constant.coset_series)."""
    from strings4d.r235_constant import coset_series
    forms = np.zeros((3, 30))
    comp1 = lat["comp"][1]
    # rebuild the 30-dim forms from the copy-1 block forms: l = G^-1 (lin) in block coords
    for i, n in enumerate(("w", "c")):
        g = bds[0]["G"].astype(float)
        coef = np.linalg.solve(g, np.array([float(x) for x in bds[0]["lins"][n]]))
        forms[i] = coef @ comp1
    ser = coset_series(lat, forms, lmax, lmax)
    big, diff = 0.0, 0.0
    for name in ("untwisted", "twisted"):
        agg: dict = {}
        for left, right in ser[name]:
            for kl, u in left.items():
                for kr, b in right.items():
                    e = agg.setdefault((kl, kr), [0j, 0j])
                    e[0] += u[2][1, 1] * b
                    e[1] += (u[2][1, 1] - u[2][0, 0]) * b
        big = max(big, max(abs(e[0]) for e in agg.values()))
        diff = max(diff, max(abs(e[1]) for e in agg.values()))
    return {"max_colour": big, "max_diff": diff}


def phase_table(s) -> dict:
    """For copy j with Kac point s: the phases 2V.(omega_1 sigma - omega_1) mod 1 (in units of
    1/9, as integers mod 9) of the character-preserving sigma, for sigma in W(E6) ('+', class of
    omega_1 kept) and in -W(E6) ('-', class flipped). Independent of the representative of the
    glue class (the character is kept on the root lattice)."""
    g = e6_aut()
    sv = np.array(s, dtype=np.int64)
    eye = np.eye(6, dtype=np.int64)
    char = np.all(((g - eye) @ sv) % 3 == 0, axis=1)
    img = np.einsum("j,njk->nk", OM1_3, g)              # 3 omega_1 sigma
    ph9 = ((img - OM1_3) @ sv) % 9                      # 9 * s.(w s - w)/3 ... in 1/9 units
    n = len(g)
    half = np.arange(n) < n // 2
    return {"+": sorted({int(x) for x in ph9[char & half]}),
            "-": sorted({int(x) for x in ph9[char & ~half]}), "char": char}


def link_phases_roots(s1, colour_root, weak_root) -> dict:
    """Phases (1/9 units) of the character-preserving sigma of copy 1 with sigma(colour root)
    = +-(weak root), split by W / -W (roots in E6 root coordinates of copy 1)."""
    g = e6_aut()
    t = phase_table(s1)
    img_r = np.einsum("j,njk->nk", np.asarray(colour_root, dtype=np.int64), g)
    wk = np.asarray(weak_root, dtype=np.int64)
    hit = np.all(img_r == wk, axis=1) | np.all(img_r == -wk, axis=1)
    img = np.einsum("j,njk->nk", OM1_3, g)
    ph9 = ((img - OM1_3) @ np.array(s1)) % 9
    n = len(g)
    half = np.arange(n) < n // 2
    return {"+": sorted({int(x) for x in ph9[hit & t["char"] & half]}),
            "-": sorted({int(x) for x in ph9[hit & t["char"] & ~half]})}


def link_phases(s1, su3: int, su2: int) -> dict:
    """link_phases_roots for the su3-th SU(3) and su2-th SU(2) of copy1_components(s1, 1)."""
    import astra_line15_scan as S15
    c1 = S15.copy1_components(s1, 1)
    a = [c for c in c1 if S15._label(c) == "8/2"][su3]
    b = [c for c in c1 if S15._label(c) == "3/1"][su2]
    return link_phases_roots(s1, a[0], b[0])


def copy1_pairs(facs) -> list[tuple[int, int, np.ndarray, np.ndarray]]:
    """(colour index, weak index, colour root, weak root) for every copy-1 SU(3) x SU(2) pair
    of the unbroken factors (roots in copy-1 root coordinates)."""
    import strings4d.three_family_point as TFP
    s3 = [i for i, f in enumerate(facs) if f.copy == 1 and len(f.pos) == 3]
    s2 = [i for i, f in enumerate(facs) if f.copy == 1 and len(f.pos) == 1]
    return [(c, w, facs[c].pos[0][6:12] // TFP.SCALE, facs[w].pos[0][6:12] // TFP.SCALE)
            for c in s3 for w in s2]


# glue classes of the Z3 glue g = (0; d1; d2; d3; 0) of Lambda / M in E6 root coordinates of
# copies 1, 2, 3 (point independent: Lambda depends on the twist only): -omega_1, -omega_1,
# +omega_1 (checked in tests/test_astra_line16.py against plane3_lattice).
GLUE_SIGNS = (-1, -1, 1)


def criterion(link: dict, t2: dict, t3: dict) -> list[str]:
    """The routes eps in {+, -} for which some sigma_1 in the link set and character-preserving
    sigma_2, sigma_3 make the total glue phase sum_j sign_j phi_j vanish mod 1."""
    e1, e2, e3 = GLUE_SIGNS
    out = []
    for eps in ("+", "-"):
        if any((e1 * a + e2 * b + e3 * c) % 9 == 0
               for a in link[eps] for b in t2[eps] for c in t3[eps]):
            out.append(eps)
    return out


def summary(scan_path: Path) -> dict:
    """Criterion over the 139 x 139 (s2, s3), all level-matched points and the R326 scan
    (y0 = 0) of the three SU(3)^3 shifts, per copy-1 pair; the 300 three-family hits."""
    from collections import Counter

    import astra_line15_scan as S15
    tabs = {s: phase_table(s) for s in S15.KAC}
    out: dict = {"classes": [], "su3cubed": {}}
    for s1 in S15.KAC:
        out["classes"] += classify_s1(s1)
    rows = [json.loads(x) for x in scan_path.read_text().splitlines()]
    for s1 in [(0, 0, 0, 1, 0, 0), (0, 0, 0, 1, 0, 3), (3, 0, 0, 1, 0, 0)]:
        links = [link_phases(s1, 0, 0), link_phases(s1, 1, 0)]

        def crit(s2, s3, links=links):
            return [bool(criterion(lk, tabs[tuple(s2)], tabs[tuple(s3)])) for lk in links]
        allpairs = Counter(str(crit(a, b)) for a in S15.KAC for b in S15.KAC)
        pts = S15.level_matched_points1([float(x) for x in S15.root_coords(s1)])
        lm = Counter(str(crit(p[1], p[2])) for p in pts)
        scan = [r for r in rows if tuple(r["s1"]) == s1]
        sc = Counter(str(crit(*r["p"][1:])) for r in scan)
        hits, fails = [], []
        for r in scan:
            cr = crit(*r["p"][1:])
            if not all(cr):
                fails.append({"p": r["p"], "crit": cr,
                              "nets": [h[2] for h in r["pairs"] if [h[0], h[1]] in r["split"]]})
            for h in r["hit"]:
                hits.append({"p": r["p"], "hit": h})
        out["su3cubed"]["".join(map(str, s1))] = {
            "links": links, "all_s2s3": dict(allpairs), "level_matched": dict(lm),
            "scan_y0": dict(sc), "fails_y0": fails, "hits": hits}
    return out


def main():
    import astra_line15_scan as S15
    if sys.argv[1] == "classify":
        rows = []
        for s1 in S15.KAC:
            rows += classify_s1(s1)
        Path(sys.argv[2]).write_text(json.dumps(rows, indent=0))
        print(len(rows), "pairs")
    elif sys.argv[1] == "summary":
        res = summary(Path(sys.argv[2]))
        Path(sys.argv[3]).write_text(json.dumps(res))


if __name__ == "__main__":
    main()

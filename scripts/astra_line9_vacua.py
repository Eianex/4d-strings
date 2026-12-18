"""R175-R177: exotic masses, D/F-flat vacua and Yukawas at the k_Y = 5/3 points of the N(E6^4) scan.

Usage: python scripts/astra_line9_vacua.py OUT.json Y0 Y2 Y3 WEAK [D0 [DMASS [TRIALS [SEED]]]]
       python scripts/astra_line9_vacua.py OUT.json Y0 Y2 Y3 WEAK index   (steps 1-2 only)
  e.g. python scripts/astra_line9_vacua.py local/p2.json 0000 002001 010011 s 4 8 6 1

For the point (Y0, Y2, Y3) (Kac labels as digit strings) with weak SU(2) WEAK (s or t):
1. the full massless spectrum (strings4d.niemeier_e6_shift.all_sectors) and the k_Y = 5/3
   hypercharge of the R116 staged search;
2. the index test: for every set B of breakable groups (the other visible SU(2) and the hidden
   factors), is the unliftable SM-charged content with G - B kept exactly 3 SM families?
3. with only the factors that may stay (the minimal B with SO(8) kept), the Y = 0 SM singlets
   (singlets of the kept group) as vev candidates; every rule-passing invariant monomial among
   them up to degree 6; random greedy vev sets with no F-source up to degree D0, conflict free,
   restricted to their D-flat support (FI of the anomalous U(1) cancelled); the generic rank of
   every SM-vector-like mass matrix up to degree DMASS;
4. the best set (largest total rank, then fewest vevs) and its Yukawa degrees.
Writes OUT.json. Author: opus-5.5-high (2026-12-15), astra's line (#130).
"""

import itertools
import json
import random
import sys
import time
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "tests")]

import strings4d.exotic_masses as E  # noqa: E402
from strings4d.hidden_neutral_scan import (  # noqa: E402
    UntwistedData,
    chiral_weights_fast,
    net_spectrum_fast,
    staged_search,
    weight_matrix,
)
from strings4d.hidden_shift_scan import shift_coordinates  # noqa: E402
from strings4d.niemeier_e6_shift import all_sectors, unbroken_factors  # noqa: E402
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
from test_copy0_shift_scan import total_shift  # noqa: E402
from test_three_family_shift import model  # noqa: E402


def setup(pt, weak_name, ky=Fraction(5, 3)):
    """(m, sectors, factors, colour, weak, other, hidden, Y, an)."""
    mo = model()
    m, b1, g1, _ = mo
    a = shift_coordinates(mo, total_shift(*pt))
    total = net_spectrum_fast(mo, a, UntwistedData(mo))
    facs = [Factor(c, rs) for c, rs in unbroken_factors(m, total_shift(*pt) / 6)]
    vis = [i for i, f in enumerate(facs) if f.copy == 1]
    colour = next(i for i in vis if len(facs[i].pos) == 3)
    sw, tw = [i for i in vis if len(facs[i].pos) == 1]
    weak, other = (sw, tw) if weak_name == "s" else (tw, sw)
    hidden = [i for i, f in enumerate(facs) if f.copy != 1]
    w = chiral_weights_fast(total, weight_matrix(g1, b1))
    ys = u1_basis(b1, [facs[colour], facs[weak]] + [facs[h] for h in hidden])
    an = anomalous_vector(total, b1, g1)
    base = Affine(len(ys)).add([dot(an, y) for y in ys], Fraction(0))
    cls = classify(sm_states(w, facs, colour, weak, ys), (0, 1))
    forms = [[charge(x, y) for y in ys] for *_, x in cls]
    y = None
    for aff in staged_search(cls, forms, base)[0]:
        c = aff.point()
        cand = [sum((ci * v[j] for ci, v in zip(c, ys, strict=True)), Fraction(0))
                for j in range(24)]
        if 2 * dot(cand, cand) == ky:
            y = cand
    assert y is not None
    return m, all_sectors(m, a), facs, colour, weak, other, hidden, y, an


def index_test(fa, facs, colour, weak, other, hidden):
    """{tuple of broken factor indices: is the unliftable SM content exactly 3 families?},
    fa the fields of the full group (exotic_masses.excess_with_kept)."""
    out = {}
    brk = [other] + hidden
    for r in range(len(brk) + 1):
        for b in itertools.combinations(brk, r):
            kept = [i for i in range(len(facs)) if i not in b]
            ex = E.excess_with_kept(fa, facs, colour, weak, kept)
            out[b] = E.exactly_three_families(ex, [facs[i] for i in kept], kept.index(colour),
                                              kept.index(weak))
    return out


def invariant_monomials(C, dmax):
    tab = E.VevTable(C, dmax)
    zero = tuple(Fraction(0) for _ in range(24))
    return [ms for ms in tab.find(zero, 2, dmax)
            if E.rules_ok(E._parts([], ms, C)) == "pass"]


def forbidden_sets(mono, d0):
    forb = set()
    for ms in mono:
        if len(ms) > d0:
            continue
        forb.add(frozenset(ms))
        for f, n in Counter(ms).items():
            if n == 1:
                rest = list(ms)
                rest.remove(f)
                forb.add(frozenset(rest))
    by = defaultdict(list)
    for s in forb:
        for x in s:
            by[x].append(s)
    return by


def mass_report(fs, kf, c, w, S, dmass):
    tab = E.VevTable(S, dmass - 2)
    out = []
    for key, xs, xbs in E.mass_classes(fs, kf, c, w):
        r, nx, nxb, al = E.mass_rank(fs, xs, xbs, S, dmass, xs is xbs, tab)
        out.append({"class": [str(key[0][c]), str(key[0][w]), str(key[1])],
                    "fractional": E.fractional(fs[xs[0]], kf, c, w),
                    "n": nx, "nbar": nxb, "rank": r,
                    "full": r == (nx if xs is xbs else min(nx, nxb)),
                    "degrees": sorted(set(al.values()))})
    return out


SM_KINDS = {"Q": ((0, 1), 1, Fraction(1, 6)), "u": ((1, 0), 0, Fraction(-2, 3)),
            "d": ((1, 0), 0, Fraction(1, 3)), "L": ((0, 0), 1, Fraction(-1, 2)),
            "e": ((0, 0), 0, Fraction(1)), "Hu": ((0, 0), 1, Fraction(1, 2))}


def of_kind(fs, kf, c, w, kind):
    col, wk, yv = SM_KINDS[kind]
    return [f for f in fs if kf[c].labels(f.hw) == col and kf[w].labels(f.hw)[0] == wk
            and f.y == yv]


def yukawas(fs, kf, c, w, S, dmax):
    """Lowest degree (<= dmax) of Q u^c H_u, Q d^c H_d and L e^c H_d prod phi^n over every
    choice of fields of those kinds (H_d = a (1,2) at -1/2, H_u at +1/2); None if none."""
    tab = E.VevTable(S, max(dmax - 3, 0))
    out = {}
    for name, kinds in (("up", ("Q", "u", "Hu")), ("down", ("Q", "d", "L")),
                        ("lepton", ("L", "e", "L"))):
        best = None
        for ext in itertools.product(*(of_kind(fs, kf, c, w, k) for k in kinds)):
            if name == "lepton" and ext[0] is ext[2]:
                continue
            d = E.coupling_degree(list(ext), kf, S, tab, dmax, c)
            if d is not None and (best is None or d < best):
                best = d
        out[name] = best
    return out


def family_content(fs, kf, c, w):
    """Unliftable SM content with the kept group: [(SM kind labels, irrep of the rest, n)]."""
    pr = E.sm_projection(E.net_sm_excess(fs, kf, c, w), kf, c, w)
    return sorted([[str(k[0]), k[1], str(k[2]), str(k[3]), v] for k, v in pr.items()])


def field_id(f):
    return [f.t, [str(x) for x in f.rb], list(f.hw)]


def main():
    out = Path(sys.argv[1])
    pt = tuple(tuple(int(ch) for ch in s) for s in sys.argv[2:5])
    weak_name = sys.argv[5]
    index_only = len(sys.argv) > 6 and sys.argv[6] == "index"
    d0 = int(sys.argv[6]) if len(sys.argv) > 6 and not index_only else 4
    dmass = int(sys.argv[7]) if len(sys.argv) > 7 else 8
    trials = int(sys.argv[8]) if len(sys.argv) > 8 else 6
    seed = int(sys.argv[9]) if len(sys.argv) > 9 else 1
    t0 = time.time()
    m, sec, facs, colour, weak, other, hidden, y, an = setup(pt, weak_name)
    rep = {"point": [list(x) for x in pt], "weak": weak_name,
           "factors": [[f.copy, len(f.pos), f.rank] for f in facs],
           "colour": colour, "weak_index": weak, "other": other}
    fa = E.fields_of(sec, m, facs, y)
    idx = index_test(fa, facs, colour, weak, other, hidden)
    rep["index_ok"] = [list(b) for b, ok in idx.items() if ok]
    rep["family_content_all_kept"] = family_content(fa, facs, colour, weak)
    rep["yukawa_cubic_all_kept"] = yukawas(fa, facs, colour, weak, [], 3)
    minimal = [b for b in idx if idx[b] and not any(idx[c] and set(c) < set(b) for c in idx)]
    rep["minimal_breaking"] = [list(b) for b in minimal]
    if index_only:
        out.write_text(json.dumps(rep, indent=1))
        return
    b = min(minimal, key=len)
    kept = [i for i in range(len(facs)) if i not in b]
    kf = [facs[i] for i in kept]
    brk = [facs[i] for i in b]
    c, w = kept.index(colour), kept.index(weak)
    fs = E.fields_of(sec, m, kf, y)
    C = [f for f in fs if f.nonabelian_singlet() and f.y == 0]
    rep["candidates"] = len(C)
    mono = invariant_monomials(C, 6)
    rep["invariant_monomials"] = dict(Counter(len(x) for x in mono))
    by = forbidden_sets(mono, d0)
    rng = random.Random(seed)
    best = None
    for tr in range(trials):
        order = list(range(len(C)))
        rng.shuffle(order)
        S = []
        for x in order:
            T = S + [x]
            if any(s <= set(T) for s in by[x]) or not E.conflict_free([C[i] for i in T], brk):
                continue
            S = T
        S = sorted(S)
        S = [S[i] for i in E.flat_support([C[i] for i in S], an)]
        if not S:
            continue
        Sf = [C[i] for i in S]
        assert E.d_flat_weights(Sf, an) is not None
        mr = mass_report(fs, kf, c, w, Sf, dmass)
        score = (sum(x["rank"] for x in mr), -len(S))
        print(tr, len(S), score, round(time.time() - t0), flush=True)
        if best is None or score > best[0]:
            best = (score, S, mr)
    score, S, mr = best
    Sf = [C[i] for i in S]
    rep.update({"d0": d0, "dmass": dmass, "trials": trials, "seed": seed,
                "vevs": [field_id(C[i]) for i in S],
                "weights": E.d_flat_weights(Sf, an), "mass": mr,
                "all_exotics_massive": all(x["full"] for x in mr if x["fractional"]),
                "all_vector_like_massive": all(x["full"] for x in mr),
                "yukawa_vacuum": yukawas(fs, kf, c, w, Sf, dmass),
                "seconds": round(time.time() - t0)})
    out.write_text(json.dumps(rep, indent=1))


if __name__ == "__main__":
    main()

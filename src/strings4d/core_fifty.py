"""core-50: is P47 the only three-family level-2 SU(5) model of the Spin(32)/Z2 Z6-II class?
(R850-R856). Author: opus-5.5-high (2026-12-17). Note: notes/core-50.md. Task #130.

Part A, exhaustive shift classification (R850). A Z6-II shift of Spin(32)/Z2 (lattice
Lambda = D16 u (D16 + s), s = (1/2)^16) is V with 6V in Lambda and level matching
6(V^2 - v^2) in 2Z, v = (1, 2, -3)/6. Two shifts give the same model when V' = w V + lambda,
w in the Weyl group of D16 (permutations and EVEN sign changes) and lambda in Lambda. In units
1/d (d = 6 for 6V in D16, d = 12 for 6V in D16 + s) a coordinate a_i lives in Z / 2d (2 e_i is in
D16) and the single-entry moves are F (a -> -a) and T (a -> a + d). Weyl and D16 act by pairs
(F, F) and (T, T), so the class of a is fixed by the multiset of folded residues
r_i = min(|a_i| mod d, d - |a_i| mod d) in [0, d/2] and two parities (number of F moves,
number of T moves, mod 2), except that an entry with r = 0 frees the F parity and an entry with
r = d/2 frees the sum of the two; the spinor translation s (a -> a + d/2 on every entry) is the
last identification (canonical form = min over both). `shift_classes()` lists every class
exactly once; `canonical_shift` is tested against random group moves.

Part B, the scan (R851-R853): the core-47 engine (core_fortyseven.spectrum, evaluate) on
  * every shift class with two unitary blocks of size >= 5 (the bifundamental-vev diagonal
    SU(5)_2 of core-47) -- exhaustive;
  * Wilson lines of the core-47 ansatz (constant w times the block signs on the 10 diagonal
    coordinates, rest free per V-class multiset) for every structure that can give an odd
    family number with n(15) = 0: two order-2 lines W5, W6 splitting the plane-3 fixed points
    plus one line with 2w not in Z on the diagonal (order-3 W, w = 1/3, or spinorial W5,
    w = 1/4). Stages: w2sw2full (spinorial W5 + integer W6, every base), w2s2s (two spinorial
    lines), w3w2full (order-3 W + two integer lines, every base), w3w2s (order-3 W + spinorial
    W5 + integer W6), w3w2s2s (order-3 W + two spinorial lines); general_bases (R853).
Part C (R854-R856): every three-family hit is compared with P47 by the core-49 fingerprint
(`fingerprint`, generalised to any simply-laced hidden group; different fingerprints = different
massless spectra, a sound "new model" test) and by a lattice column class extended to the
order-3 line. Result: three spectra, P47 and the new P50a, P50b (W + spinorial W5 + W6);
`tied_scan` redoes the core-49 vacuum-tied unification with each model's pair numbers.
"""

from __future__ import annotations

import itertools
import json
import random
from collections import Counter
from fractions import Fraction
from pathlib import Path

from strings4d import core_fortyseven as c47

Fr = Fraction
ROOT = Path(__file__).resolve().parents[2]


# ------------------------------------------------------------------ R850: shift classes

def _fold(a: int, d: int) -> tuple[int, int, int]:
    """(r, f, t) for one entry a (units 1/d): a = (-1)^f r + t d mod 2d, r in [0, d/2]."""
    m = 2 * d
    a %= m
    for f, t in ((0, 0), (1, 0), (0, 1), (1, 1)):
        for r in range(d // 2 + 1):
            if ((-r if f else r) + t * d) % m == a:
                return r, f, t
    raise ValueError(a)


def _invariant(a: tuple, d: int) -> tuple:
    rs, pf, pt = [], 0, 0
    for x in a:
        r, f, t = _fold(x, d)
        rs.append(r)
        pf ^= f
        pt ^= t
    cnt = tuple(rs.count(r) for r in range(d // 2 + 1))
    # freedoms: r = 0 frees F (F fixes 0 and d); r = d/2 has F == T (frees the sum)
    coset = {(pf, pt)}
    gens = []
    if cnt[0]:
        gens.append((1, 0))
    if d % 2 == 0 and cnt[d // 2]:
        gens.append((1, 1))
    for _ in range(2):
        coset |= {((x + g0) % 2, (y + g1) % 2) for (x, y) in coset for (g0, g1) in gens}
    return cnt, min(coset)


def canonical_shift(V) -> tuple:
    """Canonical form of the class of V under Weyl(D16) and translations by Lambda."""
    V = tuple(Fr(x) for x in V)
    d = 6 if all((6 * x).denominator == 1 for x in V) else 12
    a = tuple(int(x * d) for x in V)
    b = tuple(x + d // 2 for x in a)          # + s
    return (d,) + min(_invariant(a, d), _invariant(b, d))


def shift_from_class(d: int, cnt: tuple, parity: tuple) -> tuple | None:
    """A representative V of (d, counts of r = 0..d/2, (F, T) parity)."""
    a = []
    for r, n in enumerate(cnt):
        a += [r] * n
    a = list(a)
    pf, pt = parity
    if pf:
        if not any(a):
            return None
        i = next(i for i, x in enumerate(a) if x != 0)
        a[i] = -a[i]
    if pt:
        a[0] += d
    return tuple(Fr(x, d) for x in a)


def shift_classes() -> list[dict]:
    """Every Z6-II shift class of Spin(32)/Z2 (6V in Lambda, level matched), exactly once:
    [{V, canon, d, counts, parity}]; d = 6: 6V in D16 (counts of |a| = 0..3), d = 12: 6V in
    D16 + s (b odd, counts over r = 0..6, only odd r occur)."""
    seen, out = set(), []
    for d in (6, 12):
        vals = list(range(d // 2 + 1)) if d == 6 else [1, 3, 5]
        for comb in itertools.combinations_with_replacement(vals, 16):
            cnt = tuple(comb.count(r) for r in range(d // 2 + 1))
            for parity in itertools.product((0, 1), repeat=2):
                V = shift_from_class(d, cnt, parity)
                if V is None or not c47.in_lattice(c47.scal(6, V)):
                    continue
                if not c47.Model(V).modular()["ok"]:
                    continue
                key = canonical_shift(V)
                if key in seen:
                    continue
                seen.add(key)
                out.append({"V": V, "canon": key, "d": d, "counts": cnt, "parity": parity})
    return out


def random_move(V, rng: random.Random) -> tuple:
    """A random element of Weyl(D16) x Lambda applied to V (tests)."""
    x = list(V)
    rng.shuffle(x)
    for _ in range(6):
        i, j = rng.sample(range(16), 2)
        op = rng.randrange(4)
        if op == 0:
            x[i], x[j] = -x[i], -x[j]
        elif op == 1:
            x[i], x[j] = x[i] + 1, x[j] + rng.choice((1, -1))
        elif op == 2:
            x[i] += 2 * rng.choice((1, -1))
        else:
            sg = rng.choice((1, -1))
            x = [t + Fr(sg, 2) for t in x]                       # +- s
    return tuple(x)


def unitary_blocks(V) -> list[tuple]:
    """Coordinate sets of the unitary factors of the shift alone: entries with the same
    |V_i| mod 1 folded, not in {0, 1/2} (those give SO factors). [(r, coords, signs)]."""
    V = tuple(Fr(x) for x in V)
    groups: dict = {}
    for i, x in enumerate(V):
        y = x % 1
        r = min(y, 1 - y)
        if r in (0, Fr(1, 2)):
            continue
        groups.setdefault(r, []).append((i, 1 if y == r else -1))
    return [(r, tuple(i for i, _ in g), tuple(s for _, s in g)) for r, g in sorted(groups.items())]


def diagonal_bases() -> list[tuple]:
    """(V, blocks) for every shift class and every ordered-free pair of unitary blocks of size
    >= 5 (the core-47 diagonal setting); generalises core_fortyseven.shift_family_*."""
    out = []
    for c in shift_classes():
        ub = [b for b in unitary_blocks(c["V"]) if len(b[1]) >= 5]
        for b1, b2 in itertools.combinations(ub, 2):
            out.append((c["V"], [(b1[1], b1[2]), (b2[1], b2[2])]))
    return out


def all_classes(V) -> list[tuple]:
    """Every coordinate class of V (same |V_i| mod 1 folded): [(r, coords, signs, unitary)];
    r in {0, 1/2} are SO factors."""
    V = tuple(Fr(x) for x in V)
    groups: dict = {}
    for i, x in enumerate(V):
        y = x % 1
        r = min(y, 1 - y)
        groups.setdefault(r, []).append((i, 1 if y == r else -1))
    return [(r, tuple(i for i, _ in g), tuple(s for _, s in g), r not in (0, Fr(1, 2)))
            for r, g in sorted(groups.items())]


def general_bases() -> list[tuple]:
    """Block pairs beyond the core-47 setting (R853): a 5-block inside an SO class (r = 0 or
    1/2, made unitary by a Wilson line with 2w not in Z) paired with any other class, or two
    disjoint 5-blocks inside one class of size >= 10 (separated by such a line). The block
    signs are those of V; the diagonal's relative sign is fixed by diag_candidates."""
    out = []
    for c in shift_classes():
        cls = [x for x in all_classes(c["V"]) if len(x[1]) >= 5]
        for x, y in itertools.combinations(cls, 2):
            if x[3] and y[3]:
                continue                        # core-47 setting (diagonal_bases)
            out.append((c["V"], [(x[1][:5], x[2][:5]), (y[1][:5], y[2][:5])]))
        for x in cls:
            if len(x[1]) >= 10:
                out.append((c["V"], [(x[1][:5], x[2][:5]), (x[1][5:10], x[2][5:10])]))
    return out


# ------------------------------------------------------------------ R854: equivalence

def column_class(rec: dict) -> tuple:
    """Coarse lattice invariant of (V, W, W5, W6) (core-49 test extended to the order-3 line):
    columns mod 1 in units 1/12 up to permutations, a sign per column, spinor shifts of each
    vector, origin changes V -> V + j W + n5 W5 + n6 W6, W -> 2W (= -W mod 1) and GL(2, Z2) on
    (W5, W6). Equal classes are necessary for equivalence by these moves."""
    V, W, A, B = ([int(Fr(x) * 12) for x in rec[k]] for k in ("V", "W", "W5", "W6"))
    best = None
    for sv, sw, sa, sb in itertools.product((0, 6), repeat=4):
        for j, na, nb in itertools.product((0, 1, 2), (0, 1), (0, 1)):
            for wm in (1, 2):
                V2 = [x + sv + j * w + na * a + nb * b
                      for x, w, a, b in zip(V, W, A, B, strict=True)]
                W2 = [wm * (x + sw) for x in W]
                A2 = [x + sa for x in A]
                B2 = [x + sb for x in B]
                AB = [a + b for a, b in zip(A2, B2, strict=True)]
                for X, Y in ((A2, B2), (B2, A2), (A2, AB), (AB, A2), (B2, AB), (AB, B2)):
                    key = tuple(sorted(min((p % 12, w % 12, x % 12, y % 12),
                                           (-p % 12, -w % 12, -x % 12, -y % 12))
                                       for p, w, x, y in zip(V2, W2, X, Y, strict=True)))
                    if best is None or key < best:
                        best = key
    return best


def positive_roots(cartan) -> list[tuple]:
    """Positive roots (simple-root coordinates) of a simply-laced Cartan matrix."""
    n = len(cartan)
    roots = [tuple(int(i == j) for j in range(n)) for i in range(n)]
    seen, k = set(roots), 0
    while k < len(roots):
        b = roots[k]
        for i in range(n):
            if sum(b[j] * cartan[j][i] for j in range(n)) == -1:
                nb = tuple(b[j] + (j == i) for j in range(n))
                if nb not in seen:
                    seen.add(nb)
                    roots.append(nb)
        k += 1
    return roots


def weyl_dim(cartan, hw) -> int:
    """Weyl dimension formula, simply-laced, highest weight in Dynkin labels."""
    num = den = 1
    for b in positive_roots(cartan):
        num *= sum(x * (h + 1) for x, h in zip(b, hw, strict=True))
        den *= sum(b)
    return num // den


def fingerprint(model: c47.Model, d: c47.Diagonal) -> str:
    """core_fortynine.fingerprint with the hidden irrep dimension from the Weyl formula for any
    simply-laced hidden group (core-49 assumed the hidden SU(3) of P47; identical output
    there, so the sha256 is comparable with the stored P47 value)."""
    from strings4d import core_fortynine as c49
    T = c49.anomalous_T(model)
    rh = c49.hidden_simple_roots(model, d)
    cm = [[int(x) for x in row] for row in c46_cartan(rh)] if rh else []
    rows = Counter()
    for mu in c49.multiplets(model, d):
        ha, hb, hh = mu["hw"]
        da, db = c49._dim_a4(ha), c49._dim_a4(hb)
        dh = weyl_dim(cm, hh) if hh else 1
        r = mu["rest"]
        rows[(mu["k"], tuple(str(x) for x in mu["qs"]), tuple(str(x) for x in mu["osc"]),
              tuple(sorted((da, db))), dh, str(c47.dot(r, r)), str(abs(c47.dot(r, T))))] += \
            mu["mult"]
    return json.dumps(sorted([list(k) + [n] for k, n in rows.items()], key=str))


def c46_cartan(roots):
    from strings4d import core_fortysix as c46
    return c46.cartan(roots)


def load_jsonl(path) -> list[dict]:
    return [json.loads(x) for x in Path(path).read_text().splitlines() if x.strip()]


def stage_summary(rows: list[dict]) -> dict:
    """Counts of a scan file: models, anomaly-free, n15 = 0, family numbers, candidates."""
    fam = Counter()
    n15 = cand = af = 0
    for r in rows:
        if not r.get("modular", True):
            continue
        af += bool(r.get("anomaly_free"))
        for d in r.get("diags", []):
            if d["n15"] == 0:
                n15 += 1
                fam[d["fam"]] += 1
        cand += c47.is_candidate(r)
    return {"models": len(rows), "anomaly_free": af, "diags_n15_0": n15,
            "fam": dict(sorted(fam.items())), "three_family": cand}


# ------------------------------------------------------------------ R855: unification

def tied_scan(n5ab: int, n5aa_max: int, n10_max: int, susy: bool = False) -> list:
    """core_fortynine.tied_scan with the vector-like numbers of a given model: n5ab cubic
    5_a 5b_b pairs (R842 rank), up to n5aa quartic 5 pairs (the remaining pairs) and n10 10-pairs;
    same grid (log10 v3 in [14, 17.6], r in [-3, 3]), physical points only, sorted by dev."""
    from strings4d import core_fortynine as c49
    out = []
    for i in range(37):
        lv = 14.0 + 0.1 * i
        for k in range(-12, 13):
            r = 0.25 * k
            for n5aa in range(n5aa_max + 1):
                for n10 in range(n10_max + 1):
                    for n24 in (0, 1):
                        f = c49.tied_fit(lv, r, n5ab, n5aa, n10, n24, susy=susy)
                        if f["proton_ok"] and f["below_string"]:
                            f.update({"lv": lv, "r": r, "n5aa": n5aa, "n10": n10,
                                      "n24f": n24})
                            out.append(f)
    out.sort(key=lambda x: x["dev"])
    return out

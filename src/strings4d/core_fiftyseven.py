"""core-57 (R920-R926): three-family search on the 6A Spin(32)/Z2 Z6-II class V*.

Author: opus-5.5-high (2026-12-17), task #130. Note: notes/core-57.md. Only the primes 2 and 3.

Background (core-56, R914). Of the 75 Spin(32)/Z2 Z6-II shift classes exactly one is a 6A frame
with P1: V* = (0^7, 1/6, (1/3)^7, 1/2), twisted left energies exactly (-1/6, -1/3, -1/2), group
SO(14) x SU(7) x U(1)^3. Seven classes are 6A frames at all (`SIXA_CLASSES`).

What this module does.

1. Wilson-line enumeration on V* (R920). Order-3 line W (plane 2) and order-2 lines W5, W6
   (plane 3), each in integer and (for order 2) spinorial form, enumerated EXACTLY up to
   permutations of coordinates with equal (V, earlier lines) columns: a line is a choice, for
   every column group, of a multiset of residues mod 1, plus its lattice lift
   (order 3: residues {0, 1/3, 2/3}, unique lift with 3W in D16; order 2 integer: {0, 1/2}, even
   number of halves, two lifts W and W + e_1; order 2 spinorial: {1/4, 3/4}, 2W in D16 + s, two
   lifts). Every class of lines mod the lattice and these permutations appears; sign flips
   inside SO(14) are not used (harmless redundancy).
2. The 6A filters (R921), before any spectrum: the local shift V_h = V + j W + a5 W5 + a6 W6 of
   every theta fixed-point class (12 classes) must lie in a 6A class (the R912 frame-shape test
   applied to every local twist), and the twisted left energies E_L(theta^k) (core-56 R911) must
   be >= (-1/6, -1/3, -1/2) with P1 (E_L(theta) = -1/6) kept. Then modular invariance (core-47
   rules) and the cubic non-abelian anomaly.
3. Standard-Model detection (R922). Level 1: every SU(3) x SU(2) of unbroken roots on 5 signed
   coordinates with Y = diag(-1/3, -1/3, -1/3, 1/2, 1/2) orthogonal to every unbroken root
   (Y is a genuine U(1) of the unbroken group; k_Y = 5/3, the R720 floor, SU(5)-type). The GUT is
   "unbroken" when Y is part of an unbroken SU(5) (no level-1 adjoint, so then it cannot be
   broken), "geometrically broken" when the Wilson lines remove the SU(5) roots. Level 2: diagonal
   SU(5)_2 of two unbroken SU(5) factors with the core-47 bifundamental vev test. Net chiral index
   of every (SU(3), SU(2), Y) irrep; three families = exactly 3 x (Q, u^c, d^c, L, e^c) and no
   other net-chiral SM irrep.
"""

from __future__ import annotations

import itertools
import json
from collections import Counter
from fractions import Fraction
from functools import cache
from pathlib import Path

from strings4d import core_fifty as c50
from strings4d import core_fiftysix as c56
from strings4d import core_fortyseven as c47

Fr = Fraction
HALF = Fr(1, 2)
ZERO16 = c47.ZERO16
ROOT = Path(__file__).resolve().parents[2]
dot = c47.dot

VSTAR = tuple([Fr(0)] * 7 + [Fr(1, 6)] + [Fr(1, 3)] * 7 + [HALF])

# canonical keys (core_fifty.canonical_shift) of the 7 Spin(32)/Z2 Z6-II classes that are 6A
# gauge frames (core-56 R914; recomputed in tests by c56.shift_class_census)
SIXA_CLASSES = frozenset({
    (6, (1, 7, 1, 7), (0, 0)), (6, (3, 5, 3, 5), (0, 0)), (6, (4, 2, 6, 4), (0, 0)),
    (6, (1, 10, 1, 4), (0, 0)), (6, (2, 7, 4, 3), (0, 0)),
    (12, (0, 5, 0, 5, 0, 6, 0), (1, 0)), (12, (0, 4, 0, 8, 0, 4, 0), (0, 1)),
})
VSTAR_CLASS = (6, (1, 7, 1, 7), (0, 0))
BOUNDS = {1: Fr(-1, 6), 2: Fr(-1, 3), 3: Fr(-1, 2)}


# ------------------------------------------------------------------ Wilson-line enumeration

def column_groups(cols) -> list[list[int]]:
    """Coordinates grouped by equal columns (tuples of residues of V and earlier lines)."""
    g: dict = {}
    for i, c in enumerate(cols):
        g.setdefault(c, []).append(i)
    return [g[k] for k in sorted(g, key=str)]


def _res(x: Fr) -> Fr:
    return x % 1


def columns(V, lines) -> list[tuple]:
    return [tuple(_res(v[i]) for v in (V, *lines)) for i in range(16)]


def line_options(V, lines, kind: str):
    """All Wilson lines of `kind` ('w3', 'w2', 'w2s') up to permutations inside the column
    groups of (V, lines), with every lattice lift. Yields 16-tuples of Fractions."""
    vals = {"w3": (Fr(0), Fr(1, 3), Fr(2, 3)), "w2": (Fr(0), HALF),
            "w2s": (Fr(1, 4), Fr(3, 4))}[kind]
    groups = column_groups(columns(V, lines))
    per = [list(itertools.combinations_with_replacement(vals, len(g))) for g in groups]
    for choice in itertools.product(*per):
        x = [Fr(0)] * 16
        for g, vs in zip(groups, choice, strict=True):
            for i, v in zip(g, vs, strict=True):
                x[i] = v
        yield from _lifts(tuple(x), kind)


def _lifts(r: tuple, kind: str):
    """Lattice lifts of a residue vector: 3W in D16 (unique); 2W in D16 or D16 + s (two)."""
    if kind == "w3":
        x = list(r)
        if sum(3 * t for t in x) % 2:
            i = max(j for j, t in enumerate(x) if t)       # odd sum => some entry nonzero
            x[i] -= 1
        yield tuple(x)
        return
    if not c47.in_lattice(c47.scal(2, r)):
        return                     # odd number of 1/2 (or of 3/4) entries: no lift
    yield r
    y = list(r)
    y[0] += 1                      # the other coset of D16+ (e_1 is not in the lattice)
    yield tuple(y)


# ------------------------------------------------------------------ R921: 6A filters

def local_shifts(m: c47.Model) -> list[tuple]:
    """V_h of the 12 theta fixed-point classes."""
    return [c["Vh"] for c in m.classes(1)]


@cache
def _canon(v: tuple) -> tuple:
    return c50.canonical_shift(v)


def frame_ok(m: c47.Model) -> bool:
    """Every local theta twist is a 6A gauge frame (its shift class is one of the 7)."""
    return all(_canon(v) in SIXA_CLASSES for v in local_shifts(m))


def local_6a_count(m: c47.Model) -> int:
    """How many of the 12 local theta twists are 6A gauge frames."""
    return sum(_canon(v) in SIXA_CLASSES for v in local_shifts(m))


def energies(m: c47.Model) -> dict[int, Fr]:
    return {k: c56.left_energy(m, k) for k in (1, 2, 3)}


def energy_ok(m: c47.Model) -> bool:
    e = energies(m)
    return all(e[k] >= BOUNDS[k] for k in (1, 2, 3)) and e[1] == BOUNDS[1]


def p1_points(m: c47.Model) -> int:
    """Number of theta fixed-point classes with E_L = -1/6 (local P1)."""
    return sum(1 for c in m.classes(1) if c56.h_min(c["Vg"]) == Fr(19, 36))


def _units(v) -> tuple[int, ...]:
    return tuple(int(x * 12) for x in v)


def fast_modular(V, W, W5, W6) -> bool:
    """Integer version of core_fortyseven.Model.modular for lines produced by line_options (the
    lattice conditions 3W, 2W5, 2W6 in the lattice hold by construction): dot products in units
    1/144. 3 V.W, 2 V.W5, 2 V.W6, 3 W^2, 2 W5^2, 2 W6^2, W.W5, W.W6, 2 W5.W6 all in 2Z and
    6(V^2 - v^2) in 2Z (true for V*)."""
    v, w, a, b = (_units(x) for x in (V, W, W5, W6))

    def d(x, y):
        return sum(p * q for p, q in zip(x, y, strict=True))
    return (3 * d(v, w) % 288 == 0 and 2 * d(v, a) % 288 == 0 and 2 * d(v, b) % 288 == 0
            and 3 * d(w, w) % 288 == 0 and 2 * d(a, a) % 288 == 0 and 2 * d(b, b) % 288 == 0
            and d(w, a) % 288 == 0 and d(w, b) % 288 == 0 and 2 * d(a, b) % 288 == 0)


def prefilter(m: c47.Model) -> str | None:
    """None if the model passes modular invariance, the 6A frame test and the energy test;
    otherwise the name of the first failed test."""
    if not fast_modular(m.V, m.W, m.W5, m.W6) or not m.modular()["ok"]:
        return "modular"
    if not frame_ok(m):
        return "frame"
    if not energy_ok(m):
        return "energy"
    return None


# ------------------------------------------------------------------ gauge group naming

def group_label(m: c47.Model) -> str:
    """Simple factors (A_n, D_n by root counts) and the number of U(1)s."""
    out = []
    rank = 0
    for comp in c47.components(m):
        n = len(comp)
        rank += n
        cm = c47.c46.cartan(comp)
        nroots = 2 * len(c50.positive_roots([list(r) for r in cm]))
        if nroots == n * (n + 1):
            out.append(f"A{n}")
        elif nroots == 2 * n * (n - 1):
            out.append(f"D{n}")
        else:
            out.append(f"E{n}")
    out.sort(key=lambda s: (s[0], -int(s[1:])))
    u1 = 16 - rank
    return "+".join(out) + (f"+U1^{u1}" if u1 else "")


# ------------------------------------------------------------------ R922: SM detection

class SMEmbedding:
    """SU(3) x SU(2) x U(1)_Y on 5 signed coordinates (c, s): colour roots s0 e_c0 - s1 e_c1,
    s1 e_c1 - s2 e_c2; su(2) root s3 e_c3 - s4 e_c4; Y = diag(-1/3^3, 1/2^2), k_Y = 2 Y^2 = 5/3
    (level 1). Duck-typed for core_fortyseven.sm_from_weights (labels, y)."""

    def __init__(self, c, s):
        self.c, self.s = tuple(c), tuple(s)
        self.simple = [self._root(0, 1), self._root(1, 2), self._root(3, 4)]
        y = [Fr(0)] * 16
        for i, val in zip(range(5), [Fr(-1, 3)] * 3 + [HALF] * 2, strict=True):
            y[self.c[i]] += self.s[i] * val
        self.y = tuple(y)

    def _root(self, i, j) -> tuple:
        r = [Fr(0)] * 16
        r[self.c[i]] += self.s[i]
        r[self.c[j]] -= self.s[j]
        return tuple(r)

    def labels(self, p) -> tuple:
        a, b, w = (int(dot(p, r)) for r in self.simple)
        return (a, b, 0, w)

    def key(self) -> tuple:
        return (self.c, self.s)


def sm_embeddings(m: c47.Model) -> list[SMEmbedding]:
    """Level-1 SM embeddings up to colour/su(2) Weyl and the overall sign (Y -> -Y = conjugate
    reading). Y must commute with the whole unbroken group (Y.alpha = 0 for EVERY unbroken root);
    every root touching a colour or weak coordinate then is a colour or su(2) root, so colour is
    an A2 component and su(2) an A1 component supported on 3 and 2 coordinates."""
    roots = c47.gauge_roots(m)
    rset = set(roots)

    def ok(i, si, j, sj):
        r = [Fr(0)] * 16
        r[i] += si
        r[j] -= sj
        return tuple(r) in rset

    a2, a1 = [], []
    for comp in c47.components(m):
        sup = sorted({i for r in comp for i in range(16) if r[i]})
        if len(comp) == 2 and len(sup) == 3:
            c = sup
            for s in itertools.product((1, -1), repeat=3):
                if s[0] == 1 and ok(c[0], s[0], c[1], s[1]) and ok(c[1], s[1], c[2], s[2]) \
                        and ok(c[0], s[0], c[2], s[2]):
                    a2.append((tuple(c), s))
        elif len(comp) == 1 and len(sup) == 2:
            for s in ((1, 1), (1, -1)):
                if ok(sup[0], s[0], sup[1], s[1]):
                    a1.append((tuple(sup), s))
    out = []
    for (c3, s3), (c2, s2) in itertools.product(a2, a1):
        for sgn in (1, -1):
            e = SMEmbedding(c3 + c2, tuple(sgn * x for x in s3 + s2))
            if any(dot(e.y, r) for r in roots):
                continue
            out.append(e)
    return out


def gut_status(m: c47.Model, e: SMEmbedding) -> str:
    """'unbroken' if the SU(5) roots s_i e_ci - s_j e_cj (colour-weak) are unbroken, else
    'broken' (geometric breaking by the Wilson lines)."""
    rset = set(c47.gauge_roots(m))
    r = [Fr(0)] * 16
    r[e.c[2]] += e.s[2]
    r[e.c[3]] -= e.s[3]
    return "unbroken" if tuple(r) in rset else "broken"


FAMILY = {("3", 2, Fr(1, 6)): 1, ("3b", 1, Fr(-2, 3)): 1, ("3b", 1, Fr(1, 3)): 1,
          ("1", 2, Fr(-1, 2)): 1, ("1", 1, Fr(1)): 1}
CONJ = {"1": "1", "3": "3b", "3b": "3", "6": "6b", "6b": "6", "8": "8"}


def sm_counts(m: c47.Model, e) -> Counter:
    """{(colour, su(2) dim, Y): number} of all massless left-handed matter."""
    from strings4d.lie_weights import decompose
    w: Counter = Counter()
    for st in c47.spectrum(m):
        lab = e.labels(st["p"])
        w[(((lab[0], lab[1]), (lab[3],)), (dot(st["p"], e.y),))] += st["mult"]
    names3 = {(0, 0): "1", (1, 0): "3", (0, 1): "3b", (2, 0): "6", (0, 2): "6b", (1, 1): "8"}
    out: Counter = Counter()
    for ((c, s), (y,)), n in decompose(w, (2, 1)).items():
        out[(names3.get(tuple(c), str(c)), s[0] + 1, y)] += n
    return out


def net_index(counts: Counter) -> dict:
    """Net chiral index {irrep: n(R) - n(conj R)} over irreps with nonzero index (canonical
    member: the left-handed SM family member if it is one, otherwise the lexicographic min)."""
    out = {}
    done = set()
    for (c, s, y), n in counts.items():
        conj = (CONJ.get(c, c), s, -y)
        k = (c, s, y)
        if k in done or conj in done:
            continue
        done.add(k)
        idx = n - counts.get(conj, 0)
        if not idx:
            continue
        if conj in FAMILY or (k not in FAMILY and str(conj) < str(k)):
            k, idx = conj, -idx
        out[k] = idx
    return out


def family_number(idx: dict) -> dict:
    """{'fam': n if idx is exactly n x family (n may be negative = conjugate reading) else None,
    'q': net Q index, 'exotic': net-chiral irreps outside the family}."""
    q = idx.get(("3", 2, Fr(1, 6)), 0)
    exotic = {k: v for k, v in idx.items() if k not in FAMILY}
    fam = q if (not exotic and all(idx.get(k, 0) == q for k in FAMILY)) else None
    return {"fam": fam, "q": q, "exotic": {f"{a},{b},{c}": v for (a, b, c), v in exotic.items()}}


def anomalous_T(m: c47.Model) -> tuple:
    """T = sum over massless left-handed matter of mult * p: the direction of the (Green-Schwarz)
    anomalous U(1); a hypercharge must satisfy Y.T = 0 (core-49 convention)."""
    T = [Fr(0)] * 16
    for st in c47.spectrum(m):
        for i in range(16):
            T[i] += st["mult"] * st["p"][i]
    return tuple(T)


def charge_quantised(e: SMEmbedding) -> bool:
    """Premise of R720: Q_em + t/3 in Z on generators of the whole D16+ lattice (t = colour
    triality l1 + 2 l2), with T3 = (e_c3 - e_c4)/2 signed."""
    t3 = [Fr(0)] * 16
    t3[e.c[3]] += e.s[3] * HALF
    t3[e.c[4]] -= e.s[4] * HALF
    gens = []
    for i in range(15):
        x = [Fr(0)] * 16
        x[i], x[i + 1] = Fr(1), Fr(-1)
        gens.append(tuple(x))
    x = [Fr(0)] * 16
    x[14] = x[15] = Fr(1)
    gens.append(tuple(x))
    gens.append((HALF,) * 16)
    for g in gens:
        lab = e.labels(g)
        q = dot(g, e.y) + dot(g, tuple(t3))
        if (q + Fr(lab[0] + 2 * lab[1], 3)).denominator != 1:
            return False
    return True


# ------------------------------------------------------------------ level 2: diagonal SU(5)_2

def su5_blocks(m: c47.Model) -> list[tuple]:
    """Unbroken level-1 SU(5) factors on 5 signed coordinates (up to overall sign), as
    (coords, signs) with coords sorted."""
    rset = set(c47.gauge_roots(m))

    def ok(i, si, j, sj):
        r = [Fr(0)] * 16
        r[i] += si
        r[j] -= sj
        return tuple(r) in rset

    coords = [(i, s) for i in range(16) for s in (1, -1)]
    adj = {x: {y for y in coords if y[0] != x[0] and ok(x[0], x[1], y[0], y[1])} for x in coords}
    out, seen = [], set()

    def grow(cl, cand):
        if len(cl) == 5:
            key = frozenset(cl)
            neg = frozenset((i, -s) for i, s in cl)
            if key not in seen and neg not in seen:
                seen.add(key)
                cs = sorted(cl)
                out.append((tuple(i for i, _ in cs), tuple(s for _, s in cs)))
            return
        for y in sorted(cand):
            if cl and y <= cl[-1]:
                continue
            if any(y[0] == x[0] for x in cl):
                continue
            grow(cl + [y], cand & adj[y])

    for x in coords:
        grow([x], adj[x])
    return out


def su5_level1(m: c47.Model) -> list[dict]:
    """Every unbroken level-1 SU(5) block: SU(5) irreps of all massless matter, net 10 index
    (fam = n(10b) - n(10) as in core-47), 15 and 24 counts. Such an SU(5) has no massless
    adjoint (untwisted matter has p.V not in Z), so it cannot be broken in this vacuum."""
    from strings4d.lie_weights import cartan_a, decompose
    out = []
    comp_of = {}
    for n, comp in enumerate(c47.components(m)):
        for r in comp:
            for i in range(16):
                if r[i]:
                    comp_of[i] = n
    seen = set()
    for c, sg in su5_blocks(m):
        # one block per simple component: all SU(5) blocks of a component are conjugate under
        # its Weyl group up to conjugation (10 <-> 10b), and |fam| is what is reported
        if comp_of[c[0]] in seen:
            continue
        seen.add(comp_of[c[0]])
        simple = []
        for i in range(4):
            r = [Fr(0)] * 16
            r[c[i]] += sg[i]
            r[c[i + 1]] -= sg[i + 1]
            simple.append(tuple(r))
        w: Counter = Counter()
        for st in c47.spectrum(m):
            w[((tuple(int(dot(st["p"], r)) for r in simple),), ())] += st["mult"]
        cnt: Counter = Counter()
        for ((hw,), _), n in decompose(w, (4,)).items():
            cnt[c47.c46.rep_name(cartan_a(4), hw)] += n
        nt = c47.net(cnt)
        out.append({"c": list(c), "s": list(sg), "fam": abs(nt["fam"]), "n15": nt["n15"],
                    "n5": nt["n5"], "n24": nt["n24"], "other": nt["other"]})
    return out


def level2_candidates(m: c47.Model) -> list[dict]:
    """Diagonal SU(5)_2 of two disjoint unbroken SU(5) blocks with the core-47 bifundamental vev
    pair test (x_i = s_i e_ai - t_i e_bi and -x_i massless, both relative signs; the coordinate
    order inside a block is fixed by sorting, other orders are SU(5) Weyl images only when the
    vev pairs exist for them, so this is a necessary-condition search); SU(5)_2 counts and net
    indices (fam, n15, n24)."""
    blocks = su5_blocks(m)
    weights = {st["p"] for st in c47.spectrum(m)}

    @cache
    def vev(i, si, j, tj):
        x = [Fr(0)] * 16
        x[i] += si
        x[j] -= tj
        x = tuple(x)
        return x in weights and tuple(-t for t in x) in weights

    out = []
    for b1, b2 in itertools.combinations(blocks, 2):
        if set(b1[0]) & set(b2[0]):
            continue
        for sign in (1, -1):
            edge = [[vev(b1[0][i], b1[1][i], b2[0][j], sign * b2[1][j]) for j in range(5)]
                    for i in range(5)]
            if not all(any(r) for r in edge):
                continue
            for perm in itertools.permutations(range(5)):
                if not all(edge[i][perm[i]] for i in range(5)):
                    continue
                bb = tuple(b2[0][i] for i in perm)
                tt = tuple(sign * b2[1][i] for i in perm)
                d = c47.Diagonal(b1[0], bb, b1[1], tt)
                nt = c47.net(c47.diag_counts(m, d))
                out.append({"a": list(d.a), "b": list(d.b), "s": list(d.s), "t": list(d.t),
                            "fam": nt["fam"], "n15": nt["n15"], "n5": nt["n5"],
                            "n24": nt["n24"], "other": nt["other"]})
    return out


# ------------------------------------------------------------------ evaluation of one model

def lines_of(rec: dict) -> tuple:
    return tuple(tuple(Fr(x) for x in rec[k]) for k in ("W", "W5", "W6"))


def model_of(rec: dict) -> c47.Model:
    return c47.Model(VSTAR, *lines_of(rec))


def key_of(W, W5, W6) -> str:
    return json.dumps([[str(x) for x in v] for v in (W, W5, W6)])


def evaluate(m: c47.Model) -> dict:
    """Scan record: group, anomaly, energies, every level-1 SM embedding with its family index
    and GUT status, level-2 diagonal candidates."""
    rec = {"W": [str(x) for x in m.W], "W5": [str(x) for x in m.W5],
           "W6": [str(x) for x in m.W6]}
    rec["group"] = group_label(m)
    rec["anomaly_free"] = c47.anomalies_ok(m)
    rec["E_L"] = [str(c56.left_energy(m, k)) for k in (1, 2, 3)]
    rec["p1_points"] = p1_points(m)
    sm = []
    T = anomalous_T(m)
    for e in sm_embeddings(m):
        idx = net_index(sm_counts(m, e))
        fn = family_number(idx)
        sm.append({"c": list(e.c), "s": list(e.s), "gut": gut_status(m, e),
                   "y_dot_T": str(dot(e.y, T)), **fn})
    rec["sm"] = sm
    rec["gut1"] = su5_level1(m)
    rec["l2"] = level2_candidates(m)
    return rec


def is_three_family(rec: dict) -> bool:
    return any(x["fam"] in (3, -3) for x in rec.get("sm", [])) or any(
        abs(x["fam"]) == 3 and x["n15"] == 0 and not x["other"] for x in rec.get("l2", []))


def max_q(rec: dict) -> int:
    return max([abs(x["q"]) for x in rec.get("sm", [])] + [0])


def load_jsonl(path) -> list[dict]:
    return c50.load_jsonl(path)


# ------------------------------------------------------------------ R923: scan summary

DATA = ROOT / "tests" / "data" / "core57_scan.json"


def compact(rec: dict) -> dict:
    """The stored form of a scan record (tests/data/core57_scan.json)."""
    return {"W": rec["W"], "W5": rec["W5"], "W6": rec["W6"], "group": rec["group"],
            "anomaly_free": rec["anomaly_free"], "E_L": rec["E_L"],
            "p1_points": rec["p1_points"],
            "sm": [{"c": x["c"], "s": x["s"], "gut": x["gut"], "q": x["q"], "fam": x["fam"],
                    "y_dot_T": x["y_dot_T"], "exotic": x["exotic"]} for x in rec["sm"]],
            "gut1": [{"c": x["c"], "s": x["s"], "fam": x["fam"], "n15": x["n15"],
                      "other": x["other"]} for x in rec["gut1"]],
            "l2": rec["l2"]}


def summary(rows: list[dict]) -> dict:
    """Counts used in notes/core-57.md: models, anomaly-free, groups, SM embeddings by |Q index|,
    level-1 SU(5) blocks by |family index|, level-2 diagonal candidates, three-family models."""
    sm = Counter()
    g1 = Counter()
    for r in rows:
        for x in r["sm"]:
            sm[abs(x["q"])] += 1
        for x in r["gut1"]:
            g1[x["fam"]] += 1
    return {"models": len(rows), "anomaly_free": sum(r["anomaly_free"] for r in rows),
            "groups": len({r["group"] for r in rows}),
            "with_sm_embedding": sum(1 for r in rows if r["sm"]),
            "sm_by_abs_q": {str(k): v for k, v in sorted(sm.items())},
            "sm_exact_families": sum(1 for r in rows for x in r["sm"] if x["fam"]),
            "gut1_by_fam": {str(k): v for k, v in sorted(g1.items())},
            "max_gut1_fam": max(g1) if g1 else 0,
            "models_gut1_fam3": sum(1 for r in rows if any(x["fam"] == 3 for x in r["gut1"])),
            "l2_candidates": sum(len(r["l2"]) for r in rows),
            "three_family": sum(1 for r in rows if is_three_family(r))}


# ------------------------------------------------------------------ R925: reference running

def reference_unification(m_susy: float = 1.0e3) -> dict:
    """Quick one-loop reference for ANY level-1 model with the SU(5)-type hypercharge
    (k_Y = 5/3, k_2 = k_3 = 1) and only the SM / MSSM content below the string scale (no model
    of the scan qualifies, so this is the benchmark a candidate would have to meet):
      * with spacetime ('type-2') SUSY: gauge_running.ky_prediction(5/3), the string-scale
        prediction of sin^2 theta_W and alpha_s (MSSM above m_susy);
      * without it: SM one-loop running, the scale where alpha_1 = alpha_2 and the gap
        alpha_3^-1 - alpha_1^-1 there (zero = unification)."""
    import math

    from strings4d import gauge_running as gr
    susy = gr.ky_prediction(5 / 3, m_susy)
    s2, ainv = gr.SIN2_MZ, gr.ALPHA_EM_INV_MZ
    a0 = [0.6 * (1 - s2) * ainv, s2 * ainv, 1 / gr.ALPHA_S_MZ]
    b = gr.SM_B
    t12 = 2 * math.pi * (a0[0] - a0[1]) / (b[0] - b[1])
    a12 = a0[0] - b[0] / (2 * math.pi) * t12
    a3 = a0[2] - b[2] / (2 * math.pi) * t12
    return {"susy": {"sin2": susy["sin2"], "alpha_s": susy["alpha_s"],
                     "m_string": susy["m_string"], "alpha_u_inv": susy["alpha_u_inv"]},
            "nonsusy": {"m12": gr.M_Z * math.exp(t12), "alpha12_inv": float(a12),
                        "gap3": float(a3 - a12)}}

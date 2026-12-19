"""core-67 (R1020-): the 3-3-1 (and SU(4)_c) vev route in the 60 index-3 V* models of core-61.

Author: opus-5.5-high (2026-12-17), task #130. Note: notes/core-67.md. Only the primes 2 and 3.

core-61 (R964-R965): of the 6998 V* models passing the global 6A test, 60 have net (3, 2) index
3, and no hypercharge commuting with the whole unbroken group gives three families there,
because weak SU(2) sits inside an SU(3) (3-3-1) or colour inside an SU(4). Here that factor is
broken by vevs.

* R1020 `route_table`: content under (colour factor) x (weak factor) and the vev candidates.
* R1021 `solve` / `any_y`: an exact, complete hypercharge solver. Y lives in the span of the
  signed coordinate blocks of `y_blocks` (commuting with SU(3)_c x SU(2)_L and the kept
  factors). The net chiral SU(3)_c x SU(2)_L items (`net_items`) of each type must split into
  classes of equal Y: family values with the right net multiplicity, or classes of zero net
  index. Every such partition gives linear equations (`Affine`, exact fractions); zero-
  dimensional solutions are checked exactly (`exact_families`, core_fiftyseven), positive-
  dimensional ones are searched on the lattice 12 Y in D16+ with k_Y <= kmax.
* R1022 `d_flat_breaking`, `f_flat_check`: Cartan-level D-flat vacua with the FI term that break
  SU(3)_L / SU(4); F-terms with the literature rules (core_fiftyeight.rules_ok_lit).
* R1023-R1024 `d_flat_with_y`, `mass_analysis`, `yukawa`, `candidate_report`: Y-preserving
  vacua, mass matrices (generic coefficients: maximum matching) and the top Yukawa.
"""

from __future__ import annotations

import json
from collections import Counter
from fractions import Fraction
from functools import cache

from strings4d import core_fortyseven as c47
from strings4d import core_sixtyone as c61

Fr = Fraction
ZERO = Fr(0)


# ------------------------------------------------------------------ the 60 models

@cache
def models() -> tuple:
    """The 60 global-6A-pass V* models with net (3, 2) index 3 (core-61, R964)."""
    d = json.loads(c61.DATA.read_text())
    out = []
    for r in d["global_pass_q3"]:
        key = json.loads(r["key"])
        out.append((r["group"], c47.Model(c61.VSTAR, *(tuple(Fr(x) for x in k) for k in key))))
    return tuple(out)


def embeddings(m: c47.Model) -> list[dict]:
    """Level-1 SU(3)_c x SU(2)_L with |net (3, 2) index| = 3 (core_sixtyone.q_index_bound),
    with the type of the components holding colour and weak SU(2)."""
    comps = c61._component_supports(m)
    out = []
    for e in c61.q_index_bound(m)["embeddings"]:
        if abs(e["q"]) != 3:
            continue
        ca, cb = comps[e["colour"]], comps[e["weak"]]
        out.append({**e, "ctype": f"{ca[0]}{ca[1]}", "wtype": f"{cb[0]}{cb[1]}"})
    return out


def route(e: dict) -> str:
    """'331' (weak SU(2) inside an SU(3) factor), 'su4c' (colour inside SU(4)), 'commuting'
    (colour A2 and weak A1 are whole factors: already covered by core-61)."""
    if e["wtype"] == "A2":
        return "331"
    if e["ctype"] == "A3":
        return "su4c"
    return "commuting"


# ------------------------------------------------------------------ the Y space

def y_blocks(m: c47.Model, e: dict, general: bool = False) -> list[tuple]:
    """Signed block basis of the hypercharge directions commuting with SU(3)_c x SU(2)_L and
    with every OTHER non-abelian factor of the unbroken group, but not with the factors that
    hold colour or weak SU(2) (those are broken by vevs: the 3-3-1 / SU(4)_c route). Every
    constraint is a root +-e_i +-e_j: union-find with signs; a sign contradiction (D type)
    forces the block to zero. Returns the indicator vectors (entries 0, +-1).
    general=True: Y only commutes with SU(3)_c x SU(2)_L (every other factor may be broken too:
    the most general level-1 hypercharge of the embedding)."""
    comps = c61._component_supports(m)
    cons = list(e["simple"])
    for i, c in enumerate(comps):
        if not general and i not in (e["colour"], e["weak"]):
            cons += c[3]
    parent = list(range(16))
    sign = [1] * 16                       # y_i = sign[i] * y_root(i) along the tree
    bad = set()

    def find(i):
        s = 1
        while parent[i] != i:
            s *= sign[i]
            i = parent[i]
        return i, s
    for r in cons:
        nz = [i for i in range(16) if r[i]]
        if len(nz) != 2:
            raise ValueError(r)
        i, j = nz
        rel = -int(r[i]) * int(r[j])      # r_i y_i + r_j y_j = 0 -> y_j = rel * y_i (|r| = 1)
        (ri, si), (rj, sj) = find(i), find(j)
        if ri == rj:
            if si * rel != sj:
                bad.add(ri)
            continue
        parent[rj] = ri
        sign[rj] = si * rel * sj          # y_j = sj y_rj and y_j = rel si y_ri
    blocks: dict = {}
    for i in range(16):
        r, s = find(i)
        blocks.setdefault(r, {})[i] = s
    out = []
    for r, mem in sorted(blocks.items()):
        if find(r)[0] in bad:
            continue
        u = [ZERO] * 16
        for i, s in mem.items():
            u[i] = Fr(s)
        out.append(tuple(u))
    bad_roots = {find(b)[0] for b in bad}
    return [u for u in out if not any(find(i)[0] in bad_roots for i in range(16) if u[i])]


# ------------------------------------------------------------------ net chiral SM-type items

NAMES3 = {(0, 0): "1", (1, 0): "3", (0, 1): "3b", (2, 0): "6", (0, 2): "6b", (1, 1): "8"}
CONJ3 = {"3b": "3", "6b": "6"}


def sm_multiplets(m: c47.Model, e: dict, basis: list[tuple]) -> list[tuple]:
    """(colour, weak dim, charge vector in `basis`, multiplicity) of every SU(3)_c x SU(2)_L
    multiplet of the massless spectrum (left-handed chiral superfields)."""
    from strings4d.lie_weights import decompose
    w: Counter = Counter()
    for st in c47.spectrum(m):
        lab = tuple(int(c47.dot(st["p"], r)) for r in e["simple"])
        w[(((lab[0], lab[1]), (lab[2],)), tuple(c47.dot(st["p"], u) for u in basis))] += \
            st["mult"]
    return [(NAMES3.get(hw[0], str(hw[0])), hw[1][0] + 1, ex, n)
            for (hw, ex), n in decompose(w, (2, 1)).items()]


def net_items(mults: list[tuple]) -> dict:
    """Net chiral items per canonical type: {(colour, d): [(e, s)]}. Conjugate colour reps are
    turned into the canonical one with e -> -e and s -> -s. For colour-real types (1, 8) an
    item at e and one at -e are conjugate: they are merged with e taken lexicographically
    positive. Items that cancel for every hypercharge are dropped."""
    acc: dict = {}
    for c, d, ex, n in mults:
        s = 1
        if c in CONJ3:
            c, ex, s = CONJ3[c], tuple(-x for x in ex), -1
        if c in ("1", "8") and ex < tuple(-x for x in ex):
            ex, s = tuple(-x for x in ex), -s
        acc.setdefault((c, d), Counter())[ex] += s * n
    return {t: sorted((e, s) for e, s in cnt.items() if s) for t, cnt in acc.items()
            if any(cnt.values())}


# ------------------------------------------------------------------ exact family solver

# Targets of exactly 3 SM families, in the canonical orientation of net_items (colour 3 for
# triplets; colour-real types as f(y) = n(y) - n(-y)), times sigma = +-1 (sigma = -1: the
# conjugate reading, families as right-handed fields).
T_COMPLEX = {("3", 2): {Fr(1, 6): 3}, ("3", 1): {Fr(2, 3): -3, Fr(-1, 3): -3}}
T_REAL = {("1", 2): {Fr(-1, 2): 3}, ("1", 1): {Fr(1): 3}}


class Affine:
    """Incremental exact solution set {a in Q^n : rows a = rhs} (reduced row echelon)."""

    def __init__(self, n: int, rows=()):
        self.n = n
        self.piv: list = []         # (pivot column, row tuple, rhs)
        for r in rows:
            self.add(*r)

    def copy(self) -> Affine:
        c = Affine(self.n)
        c.piv = list(self.piv)
        return c

    def reduce(self, row, rhs):
        row = list(row)
        for p, pr, prhs in self.piv:
            f = row[p]
            if f:
                row = [x - f * y for x, y in zip(row, pr, strict=True)]
                rhs -= f * prhs
        return row, rhs

    def add(self, row, rhs) -> bool:
        """Add the equation row . a = rhs; False if inconsistent."""
        row, rhs = self.reduce(row, Fr(rhs))
        nz = [i for i, x in enumerate(row) if x]
        if not nz:
            return rhs == 0
        p = nz[0]
        f = row[p]
        row = tuple(x / f for x in row)
        rhs = rhs / f
        new = []
        for q, qr, qrhs in self.piv:
            g = qr[p]
            if g:
                qr = tuple(x - g * y for x, y in zip(qr, row, strict=True))
                qrhs = qrhs - g * rhs
            new.append((q, qr, qrhs))
        self.piv = new + [(p, row, rhs)]
        return True

    @property
    def dim(self) -> int:
        return self.n - len(self.piv)

    def free(self) -> list[int]:
        ps = {p for p, _, _ in self.piv}
        return [i for i in range(self.n) if i not in ps]

    def point(self, t: dict) -> tuple:
        """The solution with free coordinates t {col: value}."""
        a = [ZERO] * self.n
        for i, v in t.items():
            a[i] = Fr(v)
        for p, row, rhs in self.piv:
            a[p] = rhs - sum((row[i] * a[i] for i in t), ZERO)
        return tuple(a)


def _dot(e, a) -> Fraction:
    return sum((x * y for x, y in zip(e, a, strict=True)), ZERO)


def _complex_partitions(items, targets: dict, aff: Affine):
    """Every assignment of the items of a colour-complex type to target values (with the
    required net multiplicity) or to zero-sum classes of equal value, consistent with aff.
    Yields the refined Affine. Complete: the value classes of any valid hypercharge are one
    of the yielded assignments."""
    tv = list(targets)
    n = len(items)
    rest = [sum(abs(s) for _, s in items[j:]) for j in range(n + 1)]

    def rec(j, aff, tsum, blocks):
        if any(abs(targets[v] - tsum[v]) > rest[j] for v in tv):
            return
        if any(abs(b[1]) > rest[j] for b in blocks):
            return
        if j == n:
            if all(tsum[v] == targets[v] for v in tv) and all(b[1] == 0 for b in blocks):
                yield aff
            return
        e, s = items[j]
        for v in tv:
            a2 = aff.copy()
            if a2.add(e, v):
                yield from rec(j + 1, a2, {**tsum, v: tsum[v] + s}, blocks)
        for bi, (er, bs) in enumerate(blocks):
            a2 = aff.copy()
            if a2.add(tuple(x - y for x, y in zip(e, er, strict=True)), 0):
                nb = list(blocks)
                nb[bi] = (er, bs + s)
                yield from rec(j + 1, a2, tsum, nb)
        yield from rec(j + 1, aff, tsum, blocks + [(e, s)])
    yield from rec(0, aff, {v: 0 for v in tv}, [])


def _real_partitions(items, targets: dict, aff: Affine):
    """Colour-real types (f(y) = n(y) - n(-y)): each item goes to value 0 (no constraint), to
    +-(a target value) with net f equal to the target, or to a signed class with net 0."""
    tv = list(targets)
    n = len(items)
    rest = [sum(abs(s) for _, s in items[j:]) for j in range(n + 1)]

    def rec(j, aff, tsum, blocks):
        if any(abs(targets[v] - tsum[v]) > rest[j] for v in tv):
            return
        if any(abs(b[1]) > rest[j] for b in blocks):
            return
        if j == n:
            if all(tsum[v] == targets[v] for v in tv) and all(b[1] == 0 for b in blocks):
                yield aff
            return
        e, s = items[j]
        a2 = aff.copy()
        if a2.add(e, 0):
            yield from rec(j + 1, a2, tsum, blocks)
        for v in tv:
            for eps in (1, -1):
                a2 = aff.copy()
                if a2.add(e, eps * v):
                    yield from rec(j + 1, a2, {**tsum, v: tsum[v] + eps * s}, blocks)
        for bi, (er, bs) in enumerate(blocks):
            for eps in (1, -1):
                a2 = aff.copy()
                if a2.add(tuple(x - eps * y for x, y in zip(e, er, strict=True)), 0):
                    nb = list(blocks)
                    nb[bi] = (er, bs + eps * s)
                    yield from rec(j + 1, a2, tsum, nb)
        yield from rec(j + 1, aff, tsum, blocks + [(e, s)])
    yield from rec(0, aff, {v: 0 for v in tv}, [])


def anomalous_row(m: c47.Model, basis: list[tuple]) -> tuple:
    """Y . T = 0 as a row on the block coefficients (T: core_fiftyseven.anomalous_T)."""
    from strings4d import core_fiftyseven as c57
    T = c57.anomalous_T(m)
    return tuple(c47.dot(T, u) for u in basis)


def y_vector(a, basis) -> tuple:
    return tuple(sum((x * u[i] for x, u in zip(a, basis, strict=True)), ZERO) for i in range(16))


def exact_families(mults, a) -> dict:
    """core_fiftyseven.family_number on the full multiplet list at block coefficients a."""
    from strings4d import core_fiftyseven as c57
    cnt: Counter = Counter()
    for c, d, ex, n in mults:
        cnt[(c, d, _dot(ex, a))] += n
    return c57.family_number(c57.net_index(cnt))


def stage_solutions(items: dict, aff: Affine, sigma: int, log: list | None = None,
                    nstages: int | None = None, singlets: bool = False) -> list:
    """All refined affine spaces after the partition stages of every type except the colour
    singlets (1, 1) (handled by lattice enumeration). Exotic types must cancel completely."""
    order = [("3", 2), ("3", 1), ("1", 2)] + sorted(t for t in items if t not in
                                                     (("3", 2), ("3", 1), ("1", 2), ("1", 1)))
    order = order[:nstages] + ([("1", 1)] if singlets else [])
    sols = [aff]
    for t in order:
        its = items.get(t, [])
        if not its:
            if t in T_COMPLEX or t in T_REAL:
                return []          # a family type with no net items: no families at all
            continue
        new = []
        for af in sols:
            if af.dim == 0:
                new.append(af)
                continue
            if t[0] in ("1", "8"):
                tg = {v: sigma * n for v, n in T_REAL.get(t, {}).items()}
                new += list(_real_partitions(its, tg, af))
            else:
                tg = {v: sigma * n for v, n in T_COMPLEX.get(t, {}).items()}
                new += list(_complex_partitions(its, tg, af))
        sols = new
        if log is not None:
            log.append((f"{t[0]},{t[1]}", len(sols)))
    return sols


def _lattice_points(aff: Affine, basis: list[tuple], kmax: Fraction, den: int = 12):
    """Block coefficients a in aff with den*Y in D16+ (all den*a integer with even coordinate
    sum, or all half-odd when the blocks cover the 16 coordinates) and k_Y = 2 Y^2 <= kmax.
    Brute force over the free coordinates (aff.dim is small after the partition stages)."""
    import itertools
    import math
    sizes = [sum(1 for x in u if x) for u in basis]
    sums = [int(sum(u)) for u in basis]
    full = sum(sizes) == 16
    bound = kmax * den * den / 2                 # (den Y)^2 <= bound
    free = aff.free()
    for half in ((False, True) if full else (False,)):
        off = Fr(1, 2) if half else ZERO
        rngs = []
        for f in free:
            r = math.isqrt(int(bound / sizes[f])) + 1
            rngs.append([Fr(k) + off for k in range(-r - 1, r + 1)
                         if (Fr(k) + off) ** 2 * sizes[f] <= bound])
        for vals in itertools.product(*rngs):
            a = aff.point({f: v / den for f, v in zip(free, vals, strict=True)})
            n = [x * den for x in a]
            if any((x - off).denominator != 1 for x in n):
                continue
            if sum(x * s for x, s in zip(n, sums, strict=True)) % 2:
                continue
            if sum(x * x * s for x, s in zip(n, sizes, strict=True)) > bound:
                continue
            yield a


KSEARCH = Fr(6)


def solve(m: c47.Model, e: dict, kmax: Fraction = KSEARCH, anomaly_free: bool = True,
          general: bool = False) -> dict:
    """Every hypercharge of the vev route of embedding e (Y commuting with SU(3)_c x SU(2)_L and
    with the unbroken factors not holding colour or weak SU(2)), with 12 Y in D16+, k_Y <= kmax
    and (if anomaly_free) Y . T = 0, whose net chiral content is exactly 3 SM families
    (vector-like extras allowed). Exact: partition stages + lattice enumeration + exact check."""
    basis = y_blocks(m, e, general)
    mu = sm_multiplets(m, e, basis)
    items = net_items(mu)
    return solve_items(mu, items, basis, kmax, anomalous_row(m, basis) if anomaly_free else None)


def solve_items(mu, items, basis, kmax: Fraction = KSEARCH, arow=None) -> dict:
    """The solver on given multiplets (used by solve and by the positive control)."""
    hits, dims, nsp, logs = [], Counter(), 0, {}
    for sigma in (1, -1):
        aff = Affine(len(basis))
        if arow is not None and not aff.add(arow, 0):
            continue
        seen = set()
        logs[sigma] = []
        for af in stage_solutions(items, aff, sigma, logs[sigma]):
            key = tuple(af.piv)
            if key in seen:
                continue
            seen.add(key)
            nsp += 1
            dims[af.dim] += 1
            for a in _lattice_points(af, basis, kmax):
                fam = exact_families(mu, a)
                if fam["fam"] is not None and abs(fam["fam"]) == 3:
                    y = y_vector(a, basis)
                    hits.append({"a": a, "y": y, "k_Y": 2 * sum(x * x for x in y),
                                 "sigma": sigma})
    hits.sort(key=lambda h: h["k_Y"])
    return {"basis": basis, "items": {f"{c},{d}": len(v) for (c, d), v in items.items()},
            "subspaces": nsp, "dims": dict(dims), "stages": logs, "hits": hits}


# ------------------------------------------------------------------ R1020: 3-3-1 field content

def h_multiplets(m: c47.Model) -> list[tuple]:
    """Irreps of the whole unbroken group H (all simple factors, Dynkin labels per factor) with
    the commuting U(1) charges (core_sixtyone.commutant_basis): (hw, charges, multiplicity)."""
    from strings4d.lie_weights import decompose
    comps = c47.components(m)
    basis = c61.commutant_basis(m)
    w: Counter = Counter()
    for st in c47.spectrum(m):
        lab = tuple(tuple(int(c47.dot(st["p"], r)) for r in cp) for cp in comps)
        w[(lab, tuple(c47.dot(st["p"], u) for u in basis))] += st["mult"]
    return [(hw, ex, n) for (hw, ex), n in decompose(w, tuple(len(c) for c in comps)).items()]


def _rep(hw: tuple) -> str:
    from strings4d import core_fortysix as c46
    from strings4d.lie_weights import cartan_a
    return c46.rep_name(cartan_a(len(hw)), hw)


def _conj_hw(hw: tuple) -> tuple:
    return tuple(tuple(reversed(h)) for h in hw)


def route_table(m: c47.Model, e: dict) -> dict:
    """Field content under (colour factor) x (weak factor), counted with the dimension of the
    other simple factors and summed over the U(1) charges: {rep pair: [number, number of the
    conjugate pair, net index]}. For the 3-3-1 route this is SU(3)_c x SU(3)_L; for the SU(4)_c
    route SU(4) x SU(2)_L. Also the vev candidates of the breaking: H-multiplets that are
    colour singlets, singlets of every other factor, and non-trivial only under the weak
    factor (3-3-1) or only under the colour factor (SU(4)_c)."""
    from strings4d import core_fortysix as c46
    from strings4d.lie_weights import cartan_a
    a, b = e["colour"], e["weak"]
    brk = b if route(e) == "331" else a
    tot: Counter = Counter()
    cands: Counter = Counter()
    for hw, _ex, n in h_multiplets(m):
        dim = 1
        for i, h in enumerate(hw):
            if i not in (a, b):
                dim *= c46.irrep_dim(cartan_a(len(h)), h)
        k = (hw[a], hw[b])
        tot[k] += n * dim
        if all(not any(h) for i, h in enumerate(hw) if i != brk) and any(hw[brk]):
            cands[_rep(hw[brk])] += n
    out = {}
    done = set()
    for (ha, hb), n in sorted(tot.items(), key=lambda kv: (_rep(kv[0][0]), _rep(kv[0][1]))):
        if not any(ha) and not any(hb):
            continue
        kc = (tuple(reversed(ha)), tuple(reversed(hb)))
        if kc in done:
            continue
        done.add((ha, hb))
        nc = tot.get(kc, 0) if kc != (ha, hb) else n
        out[f"({_rep(ha)},{_rep(hb)})"] = [n, nc, n - nc]
    return {"pairs": out, "vev_candidates": dict(cands)}


# ------------------------------------------------------------------ R1022: D-flat breaking vevs

def breaking_direction(m: c47.Model, e: dict) -> tuple:
    """The Cartan direction of the broken factor that commutes with SU(3)_c x SU(2)_L: T8 of
    SU(3)_L (3-3-1) or T15 of SU(4) (SU(4)_c route), as a 16-vector (unnormalised)."""
    comps = c61._component_supports(m)
    brk = e["weak"] if route(e) == "331" else e["colour"]
    sup = comps[brk][2]
    roots = comps[brk][3]
    inner = set(e["simple"])
    # the vector in span(roots of brk) orthogonal to the colour / weak simple roots inside it
    import sympy
    rts = [r for r in roots]
    basis = []
    for r in rts:
        mrow = sympy.Matrix([[sympy.Rational(x.numerator, x.denominator) for x in b] for b in
                             basis + [r]])
        if mrow.rank() > len(basis):
            basis.append(r)
    sub = [r for r in e["simple"] if all(r[i] == 0 or i in sup for i in range(16))]
    G = sympy.Matrix([[sum(sympy.Rational(x * y) for x, y in zip(u, v, strict=True))
                       for v in basis] for u in sub])
    ns = G.nullspace()
    assert len(ns) == 1, (len(ns), inner)
    c = ns[0]
    t = [sum(sympy.Rational(c[j]) * sympy.Rational(basis[j][i]) for j in range(len(basis)))
         for i in range(16)]
    den = sympy.ilcm(*[sympy.fraction(x)[1] for x in t])
    return tuple(Fr(int(x * den)) for x in t)


def d_flat_breaking(m: c47.Model, e: dict) -> dict:
    """Cartan-level D-flatness with the FI term (core_fortyseven.fi_cancellation style): n_j >= 0
    on massless weights x_j that are singlets of SU(3)_c x SU(2)_L and of every factor not holding
    colour or weak SU(2) (zero Dynkin labels: by the norm argument these weights are genuine
    singlets), with sum_j n_j x_j = -T. Maximises the weight on the breaking candidates
    (x.t != 0, t = breaking_direction): a positive optimum means a D-flat vacuum that breaks
    SU(3)_L (or SU(4)) exists. Linear programming (scipy, HiGHS)."""
    import numpy as np
    from scipy.optimize import linprog

    from strings4d import core_fiftyseven as c57
    comps = c61._component_supports(m)
    keep_roots = list(e["simple"])
    for i, c in enumerate(comps):
        if i not in (e["colour"], e["weak"]):
            keep_roots += c[3]
    t = breaking_direction(m, e)
    T = c57.anomalous_T(m)
    cand: dict = {}
    for st in c47.spectrum(m):
        p = st["p"]
        if any(p) and all(c47.dot(p, r) == 0 for r in keep_roots):
            cand.setdefault(p, c47._sector_name(st))
    xs = sorted(cand)
    brk = np.array([1.0 if c47.dot(x, t) != 0 else 0.0 for x in xs])
    a_eq = np.array([[float(x[i]) for x in xs] for i in range(16)])
    b_eq = np.array([-float(v) for v in T])
    # sparse vertex: minimise sum n with sum n x = -T and weight >= 1 on the breaking weights
    res = linprog(np.ones(len(xs)), A_ub=-brk[None, :], b_ub=np.array([-1.0]), A_eq=a_eq,
                  b_eq=b_eq, bounds=(0, None), method="highs")
    res0 = linprog(np.ones(len(xs)), A_eq=a_eq, b_eq=b_eq, bounds=(0, None), method="highs")
    out = {"n_weights": len(xs), "n_breaking": int(brk.sum()), "fi_flat": res0.status == 0,
           "feasible": res.status == 0}
    if res.status == 0:
        sup = [(cand[xs[j]], xs[j], float(v)) for j, v in enumerate(res.x) if v > 1e-9]
        out.update({"support": [(s, p, round(v, 6)) for s, p, v in sup],
                    "breaks": any(c47.dot(p, t) != 0 for _, p, _ in sup)})
    return out


def f_flat_check(m: c47.Model, vev_weights: list[tuple], dmax: int = 6,
                 level: str = "lit") -> dict:
    """Superpotential terms X * prod(vev fields) of degree <= dmax that are gauge invariant and
    pass the literature rules (core_fiftyeight.rules_ok_lit) with X any massless field (the vev
    fields included): each such term can give F_X != 0 in the vacuum. Vev field = the first
    field (core_fortyeight.fields) carrying the weight. Returns the terms found (lowest degree
    first). None found = F-flat to that degree term by term."""
    import itertools

    from strings4d import core_fiftyeight as c58
    from strings4d import core_fortyeight as c48
    fs = c48.fields(m, None)
    rc = {}
    for f in fs:
        c = c58.corrections(m, f)
        rc[f.idx] = tuple(f.R[i] + c[i] for i in range(3))
    by_w: dict = {}
    for f in fs:
        for w in f.weights:
            by_w.setdefault(w, []).append(f)
    vf = [by_w[w][0] for w in vev_weights]
    terms = []
    nv = len(vev_weights)
    for deg in range(1, dmax):
        for combo in itertools.combinations_with_replacement(range(nv), deg):
            tot = [ZERO] * 16
            for j in combo:
                tot = [x + y for x, y in zip(tot, vev_weights[j], strict=True)]
            target = tuple(-x for x in tot)
            for X in by_w.get(target, []):
                flds = [X] + [vf[j] for j in combo]
                if len(flds) >= 3 and c58.rules_ok_lit(flds, rc, level):
                    terms.append({"degree": deg + 1, "X": X.name(), "X_is_vev": target in
                                  vev_weights, "vevs": list(combo)})
        if terms:
            break
    return {"dmax": dmax, "terms": terms}


# ------------------------------------------------------------------ R1023-: candidate vacua

def _kept_roots(m: c47.Model, e: dict) -> list[tuple]:
    comps = c61._component_supports(m)
    out = list(e["simple"])
    for i, c in enumerate(comps):
        if i not in (e["colour"], e["weak"]):
            out += c[3]
    return out


def vev_letters(m: c47.Model, e: dict, y: tuple, hidden: bool = True) -> list[tuple]:
    """Massless weights that are SM singlets (zero colour / weak labels, Y = 0) and singlets of
    every kept factor: the allowed vev directions of the vacuum with hypercharge y.
    hidden=False: the other factors may be broken too (only SM singlet weights required)."""
    kr = _kept_roots(m, e) if hidden else list(e["simple"])
    out = set()
    for st in c47.spectrum(m):
        p = st["p"]
        if any(p) and c47.dot(p, y) == 0 and all(c47.dot(p, r) == 0 for r in kr):
            out.add(p)
    return sorted(out)


def d_flat_with_y(m: c47.Model, e: dict, y: tuple, hidden: bool = True) -> dict:
    """Sparse Cartan-level D-flat vacuum with the FI term on vev_letters (so Y stays unbroken),
    with weight >= 1 on letters breaking the colour / weak factor (x . t != 0)."""
    import numpy as np
    from scipy.optimize import linprog

    from strings4d import core_fiftyseven as c57
    xs = vev_letters(m, e, y, hidden)
    t = breaking_direction(m, e)
    T = c57.anomalous_T(m)
    brk = np.array([1.0 if c47.dot(x, t) != 0 else 0.0 for x in xs])
    a_eq = np.array([[float(x[i]) for x in xs] for i in range(16)])
    b_eq = np.array([-float(v) for v in T])
    r0 = linprog(np.ones(len(xs)), A_eq=a_eq, b_eq=b_eq, bounds=(0, None), method="highs") \
        if xs else None
    out = {"letters": len(xs), "breaking_letters": int(brk.sum()),
           "fi_flat": bool(r0 is not None and r0.status == 0)}
    if not xs or not brk.any():
        return {**out, "feasible": False, "support": []}
    res = linprog(np.ones(len(xs)), A_ub=-brk[None, :], b_ub=np.array([-1.0]), A_eq=a_eq,
                  b_eq=b_eq, bounds=(0, None), method="highs")
    sup = [] if res.status else [xs[j] for j, v in enumerate(res.x) if v > 1e-9]
    return {**out, "feasible": res.status == 0, "support": sup,
            "weights": [] if res.status else [float(v) for v in res.x if v > 1e-9]}


def _sm_lowest(h: tuple, c: str, d: int, simple: list[tuple]) -> tuple:
    """Lowest weight of an SM multiplet of highest weight h (fundamentals only)."""
    sub = []
    if c != "1":
        sub += simple[:2]
    if d == 2:
        sub.append(simple[2])
    return tuple(x - sum((r[i] for r in sub), ZERO) for i, x in enumerate(h))


def sm_fields(m: c47.Model, e: dict, y: tuple) -> list[dict]:
    """SM multiplets of the massless spectrum: (field of core_fortyeight.fields, highest
    weight h, colour, weak dim, Y). Only colour 1, 3, 3b and weak 1, 2 are expected (asserted)."""
    from strings4d import core_fortyeight as c48
    simple = e["simple"]
    out = []
    for f in c48.fields(m, None):
        ws = set(f.weights)
        for w in f.weights:
            lab = tuple(int(c47.dot(w, r)) for r in simple)
            if min(lab) < 0:
                continue
            if any(tuple(a + b for a, b in zip(w, r, strict=True)) in ws for r in simple):
                continue
            c = NAMES3[(lab[0], lab[1])]
            assert c in ("1", "3", "3b") and lab[2] in (0, 1), (c, lab)
            out.append({"f": f, "h": w, "c": c, "d": lab[2] + 1, "y": c47.dot(w, y)})
    return out


def _monomials(letters: list[tuple], dmax: int) -> dict:
    """{total weight: [combo]} for products of 0..dmax letters (with repetition)."""
    import itertools
    out: dict = {}
    for deg in range(dmax + 1):
        for combo in itertools.combinations_with_replacement(range(len(letters)), deg):
            tot = tuple(sum((letters[j][i] for j in combo), ZERO) for i in range(16))
            out.setdefault(tot, []).append(combo)
    return out


def _rc(m: c47.Model) -> dict:
    from strings4d import core_fiftyeight as c58
    from strings4d import core_fortyeight as c48
    rc = {}
    for f in c48.fields(m, None):
        c = c58.corrections(m, f)
        rc[f.idx] = tuple(f.R[i] + c[i] for i in range(3))
    return rc


def _letter_fields(m: c47.Model, letters: list[tuple]) -> list:
    from strings4d import core_fortyeight as c48
    by_w: dict = {}
    for f in c48.fields(m, None):
        for w in f.weights:
            by_w.setdefault(w, []).append(f)
    return [by_w[w] for w in letters]


def coupling(m: c47.Model, fixed: list, weight: tuple, letters: list[tuple], table: dict,
             rc: dict, lf: list, level: str = "lit"):
    """Lowest degree of a term fixed * M (M a product of letters, total weight of the term 0)
    passing the literature rules; None if none up to the table degree. Every choice of field
    carrying each letter weight (o / n copies) is tried."""
    import itertools

    from strings4d import core_fiftyeight as c58
    target = tuple(-x for x in weight)
    best = None
    for combo in table.get(target, []):
        if len(fixed) + len(combo) < 3:
            continue
        deg = len(fixed) + len(combo)
        if best is not None and deg >= best:
            continue
        for choice in itertools.product(*[lf[j] for j in combo]):
            if c58.rules_ok_lit(list(fixed) + list(choice), rc, level):
                best = deg
                break
    return best


def mass_analysis(m: c47.Model, e: dict, y: tuple, letters: list[tuple], dmax: int = 6) -> dict:
    """Mass terms A B M (M a product of vev letters, total degree <= dmax) between SM-conjugate
    multiplets, by SM type; generic coefficients: the number of massive pairs is the maximum
    matching of the bipartite graph. Returns per type the chiral (canonical) and conjugate
    multiplet numbers, the massive pairs and the light remainder."""
    sf = sm_fields(m, e, y)
    rc = _rc(m)
    lf = _letter_fields(m, letters)
    table = _monomials(letters, dmax - 2)
    groups: dict = {}
    for s in sf:
        c, yy = s["c"], s["y"]
        if c == "3b" or (c == "1" and yy < 0):
            key, side = ((CONJ3.get(c, c), s["d"], -yy)), 1
        else:
            key, side = (c, s["d"], yy), 0
        if c == "1" and yy == 0:
            key, side = ("1", s["d"], ZERO), None
        groups.setdefault(key, ([], [], []))[2 if side is None else side].append(s)
    out = {}
    for key, (A, B, N) in sorted(groups.items(), key=lambda kv: str(kv[0])):
        if key[0] == "1" and key[1] == 1 and key[2] == 0:
            out[f"{key[0]},{key[1]},{key[2]}"] = {"n": len(N)}
            continue
        if key[2] == 0 and key[0] == "1":       # neutral doublets: pair among themselves
            A, B = N, N
        edges = {}
        for i, a in enumerate(A):
            for j, b in enumerate(B):
                if A is B and j <= i:
                    continue
                w = tuple(x + z for x, z in zip(a["h"], _sm_lowest(b["h"], b["c"], b["d"],
                                                                    e["simple"]), strict=True))
                deg = coupling(m, [a["f"], b["f"]], w, letters, table, rc, lf)
                if deg is not None:
                    edges.setdefault(i, []).append(j)
        rank = _matching(edges, len(B))
        out[f"{key[0]},{key[1]},{key[2]}"] = {"chiral": len(A), "conj": len(B),
                                               "massive_pairs": rank,
                                               "light": len(A) + len(B) - 2 * rank}
    return out


def _matching(edges: dict, ncols: int) -> int:
    match = {}

    def aug(i, seen):
        for j in edges.get(i, []):
            if j in seen:
                continue
            seen.add(j)
            if j not in match or aug(match[j], seen):
                match[j] = i
                return True
        return False
    return sum(1 for i in edges if aug(i, set()))


def yukawa(m: c47.Model, e: dict, y: tuple, letters: list[tuple], kinds=("Q", "u", "Hu"),
           dmax: int = 6) -> dict:
    """Lowest degree of Q u^c H_u (default; any three of Q, u, d, L, e, Hu, Hd) times vev
    letters, over every choice of the multiplets, with the literature rules. Components:
    highest weight of the first, lowest weights of the other two (colour and SU(2) contracted
    as 3 x 3b and 2 x 2). Returns {degree: number of triples} and the lowest degree."""
    want = {"Q": ("3", 2, Fr(1, 6)), "u": ("3b", 1, Fr(-2, 3)), "d": ("3b", 1, Fr(1, 3)),
            "L": ("1", 2, Fr(-1, 2)), "e": ("1", 1, Fr(1)), "Hu": ("1", 2, Fr(1, 2)),
            "Hd": ("1", 2, Fr(-1, 2))}
    sf = sm_fields(m, e, y)
    pick = [[s for s in sf if (s["c"], s["d"], s["y"]) == want[k]] for k in kinds]
    rc = _rc(m)
    lf = _letter_fields(m, letters)
    table = _monomials(letters, dmax - 3)
    degs: Counter = Counter()
    for a in pick[0]:
        for b in pick[1]:
            for c in pick[2]:
                w = tuple(x + u + v for x, u, v in zip(
                    a["h"], _sm_lowest(b["h"], b["c"], b["d"], e["simple"]),
                    _sm_lowest(c["h"], c["c"], c["d"], e["simple"]), strict=True))
                deg = coupling(m, [a["f"], b["f"], c["f"]], w, letters, table, rc, lf)
                if deg is not None:
                    degs[deg] += 1
    return {"degrees": dict(degs), "lowest": min(degs) if degs else None,
            "counts": [len(p) for p in pick]}


def _s(v) -> str:
    return [str(x) for x in v] if isinstance(v, tuple) else str(v)


def candidate_report(m: c47.Model, e: dict, kmax: Fraction = KSEARCH) -> dict:
    """For an embedding with exact three-family hypercharges: the k_Y values found, and per
    hypercharge the Y-preserving D-flat vacuum that breaks the colour / weak factor (hidden
    factors kept, then allowed to break). For the first hypercharge of each k_Y with a vacuum:
    F-terms of the minimal support (degree <= 6), masses in the minimal vacuum (degree <= 6) and
    with every Y-neutral letter on (degree <= 4, an upper bound on what any vacuum of these
    letters gives at that order), and the top Yukawa Q u^c H_u (lowest degree)."""
    r = solve(m, e, kmax, anomaly_free=True)
    out = {"k_Y": [str(h["k_Y"]) for h in r["hits"]], "vacua": []}
    done = set()
    for h in r["hits"]:
        y = h["y"]
        row = {"k_Y": str(h["k_Y"]), "y": _s(y)}
        for hidden in (True, False):
            d = d_flat_with_y(m, e, y, hidden)
            row["hidden_kept" if hidden else "hidden_broken"] = d["feasible"]
            if d["feasible"] and h["k_Y"] not in done:
                done.add(h["k_Y"])
                L = vev_letters(m, e, y, hidden)
                row["support"] = [_s(p) for p in d["support"]]
                row["f_terms"] = len(f_flat_check(m, d["support"], 6)["terms"])
                row["mass_min"] = mass_analysis(m, e, y, d["support"], 6)
                row["mass_all"] = mass_analysis(m, e, y, L, 4)
                row["top_cubic"] = yukawa(m, e, y, [], dmax=3)
                row["top_min"] = yukawa(m, e, y, d["support"], dmax=6)
                row["vacuum_kind"] = "hidden_kept" if hidden else "hidden_broken"
                break
        out["vacua"].append(row)
    return out


def singlet_stage(m: c47.Model, e: dict, general: bool = False) -> dict:
    """Run the partition stages including the colour-singlet weak-singlet type (1, 1) (the
    e^c stage), without any k_Y bound or quantisation: zero subspaces means no hypercharge of
    any normalisation gives exactly three families; a surviving subspace means the failure (if
    any) of `solve` comes from charge quantisation / the k_Y bound."""
    basis = y_blocks(m, e, general)
    items = net_items(sm_multiplets(m, e, basis))
    out = {}
    for sigma in (1, -1):
        log: list = []
        sols = stage_solutions(items, Affine(len(basis)), sigma, log, singlets=True)
        out[sigma] = {"stages": log, "dims": dict(Counter(a.dim for a in sols))}
    return out


def any_y(m: c47.Model, e: dict) -> dict:
    """Every hypercharge (any normalisation, any charge quantisation, anomalous or not) of the
    vev route with exactly three families: all partition stages including (1, 1); each
    zero-dimensional solution is checked exactly; positive-dimensional ones are reported (they
    are then searched on the lattice by `solve`)."""
    basis = y_blocks(m, e)
    mu = sm_multiplets(m, e, basis)
    items = net_items(mu)
    pts, exact, pos = set(), 0, 0
    for sigma in (1, -1):
        for af in stage_solutions(items, Affine(len(basis)), sigma, singlets=True):
            if af.dim:
                pos += 1
                continue
            a = af.point({})
            if a in pts:
                continue
            pts.add(a)
            f = exact_families(mu, a)
            if f["fam"] is not None and abs(f["fam"]) == 3:
                exact += 1
    return {"points": len(pts), "exact": exact, "positive_dim": pos}

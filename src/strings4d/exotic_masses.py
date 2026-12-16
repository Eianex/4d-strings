"""Masses for the vector-like exotics of the k_Y = 5/3 points of the N(E6^4) scan (R118, R175-).

Author: opus-5.5-high (2026-12-15), astra's line (#130). Note: notes/astra-line9.md.

R116 found 276 points of the N(E6^4) hidden-shift scan with an exact SM hypercharge Y and every
hidden group unbroken, 48 of them with k_Y = 5/3. Outside the 3 families everything is
SM-vector-like, but many of those states have fractional electric charge. Here:

* the full massless spectrum (vector-like states included) of a point, from
  `niemeier_e6_shift.all_sectors`, as left-handed chiral multiplets with twist label t and
  bosonic H-momentum r_B (`z6ii_flat.left_handed_with_r`), decomposed into irreps of the whole
  unbroken non-abelian group (`Field`);
* the selection rules of a superpotential monomial (`allowed`): all 22 charges add to zero (a
  singlet of the full group), the Z6 twist labels add to 0 mod 6, and the H-momentum rules
  derived from the right-only lattice symmetries (z6ii_flat), re-derived for this lattice with
  `z6ii_flat.fibre_scalar` (`RULES`): exact sum r_B = (1, 1, 1) for cubic terms;
  rule B (Z3 on plane 2, a scalar on every fibre here) for every monomial; rule A (theta^2 on
  the D4 block) without g^3 fields; rule C (theta^3 on the D4 block) without g^2/g^4 fields;
* D-flat vev sets of SM singlets that are also singlets of every non-abelian group (no
  non-abelian D-terms), cancelling the Fayet-Iliopoulos term of the anomalous U(1) with
  positive |vev|^2 (exact LP certificate);
* the F-term sources psi * prod phi^n and prod phi^n up to a degree;
* the generic rank of the mass matrix of every SM-vector-like class (structural rank of the
  bipartite graph of rule-passing mass monomials X Xbar prod phi^n).

"Allowed" means not forbidden by these rules; coefficients are not computed. Everything is exact
(Fractions), except the lattice enumeration inside all_sectors (rounded and asserted).
"""

from __future__ import annotations

import itertools
from collections import Counter, defaultdict
from dataclasses import dataclass
from fractions import Fraction

import numpy as np
import sympy as sp

from strings4d.three_family_point import LF, SCALE, Factor, charge, decompose

F = Fraction


# ------------------------------------------------------------------ fields

@dataclass(frozen=True)
class Field:
    """One left-handed chiral multiplet: an irrep of the unbroken non-abelian group."""

    hw: tuple            # 6 x highest weight (24 left coordinates)
    t: int               # twist label (0..5)
    rb: tuple            # bosonic H-momentum (3 Fractions)
    dims: tuple          # dimension under each factor (order of `factors`)
    u1: tuple            # U(1) part of the 24-dim momentum (Fractions): projection off all roots
    y: Fraction          # hypercharge
    n: int = 1           # multiplicity

    def nonabelian_singlet(self) -> bool:
        return all(d == 1 for d in self.dims)


def _root_projector(factors) -> sp.Matrix:
    """24 x 24 matrix P (rational) with p P = projection of p onto the span of all roots,
    LEFT_FORM-orthogonal."""
    rows = [sp.Matrix([[sp.Rational(int(x), SCALE) for x in r]]) for f in factors
            for r in f.simple]
    if not rows:
        return sp.zeros(24, 24)
    a = sp.Matrix.vstack(*rows)          # k x 24 (root coordinates)
    lf = sp.Matrix(LF.tolist())
    g = a * lf * a.T
    return lf * a.T * g.inv() * a        # p -> (p lf a^T) g^-1 a


def fields_of(sectors: dict, m, factors, y) -> list[Field]:
    """All left-handed multiplets of `sectors` (niemeier_e6_shift.all_sectors) as Fields."""
    from strings4d.hidden_neutral_scan import _fr
    from strings4d.z6ii_chirality import invariant_basis
    from strings4d.z6ii_flat import left_handed_with_r

    b1, g1 = invariant_basis(m, 1)
    wm = g1.inv() * b1[:, :24]
    wmf = [[_fr(x) for x in wm.row(i)] for i in range(wm.rows)]
    proj = _root_projector(factors)
    pf = [[_fr(proj[i, j]) for j in range(24)] for i in range(24)]
    groups: dict = defaultdict(Counter)
    for (q, t, rb), n in left_handed_with_r(sectors).items():
        if n <= 0:
            continue
        qf = [_fr(x) for x in q]
        p = [sum((x * wmf[i][j] for i, x in enumerate(qf) if x), F(0)) for j in range(24)]
        assert all((x * SCALE).denominator == 1 for x in p)
        groups[t, tuple(_fr(x) for x in rb)][tuple(int(x * SCALE) for x in p)] += n
    out = []
    for (t, rb), wts in groups.items():
        for hw, n in decompose(wts, factors).items():
            assert n > 0, (t, rb, hw, n)
            p = [F(x, SCALE) for x in hw]
            par = [sum((p[i] * pf[i][j] for i in range(24) if p[i]), F(0)) for j in range(24)]
            u1 = tuple(a - b for a, b in zip(p, par, strict=True))
            out.append(Field(hw, t, rb, tuple(f.dim(hw) for f in factors), u1, charge(hw, y), n))
    return out


def labels_of(f: Factor, hw) -> tuple[int, ...]:
    return f.labels(hw)


def conj_labels(f: Factor, hw) -> tuple[int, ...]:
    """Dynkin labels of the conjugate irrep: -w0(lambda), found by reflecting lambda to the
    antidominant chamber (exact, in 6 x root coordinates)."""
    w = np.array(hw, dtype=np.int64)
    while True:
        lab = f.dual @ w // SCALE
        i = next((i for i, x in enumerate(lab) if x > 0), None)
        if i is None:
            break
        w = w - int(lab[i]) * f.simple[i]
    return tuple(int(-x) for x in f.dual @ w // SCALE)


def rep_key(fl: Field, factors) -> tuple:
    return tuple(labels_of(f, fl.hw) for f in factors)


def conj_key(fl: Field, factors) -> tuple:
    return tuple(conj_labels(f, fl.hw) for f in factors)


# ------------------------------------------------------------------ selection rules
#
# Right-only lattice symmetries of N(E6^4) (z6ii_flat.fibre_scalar on this model, test):
#   rho_b = theta on A2 (angles (0, 1/3, 0)):      scalar on the g, g^2 and g^3 fibres (all);
#   rho_a^2 = theta^2 on D4 (angles (1/3, 0, -1)): scalar on g and g^2, not g^3;
#   rho_a^3 = theta^3 on D4 (angles (1/2, 0, -3/2)): scalar on g and g^3, not g^2.
# Calibrated on U1 U2 U3 (sum r_B = (1, 1, 1)) as in z6ii_flat:
#   rule B (every monomial):            sum r_B[1] = 1 mod 3;
#   rule A (no field with t = 3):        sum (r_B[0]/3 - r_B[2]) = 1/3 mod 1;
#   rule C (no field with t in {2, 4}):  sum (r_B[0] - 3 r_B[2]) / 2 = 0 mod 1;
#   cubic terms: sum r_B = (1, 1, 1) exactly (no picture-changing insertion).


def rules_ok(parts: list[tuple[int, int, tuple]]) -> str:
    """parts: [(power, t, r_B)] of a monomial. 'twist', 'H3', 'B', 'A', 'C' or 'pass'."""
    parts = [p for p in parts if p[0]]
    if sum(n * t for n, t, _ in parts) % 6:
        return "twist"
    deg = sum(n for n, _, _ in parts)
    tot = [sum(n * r[i] for n, _, r in parts) for i in range(3)]
    if deg == 3 and tot != [1, 1, 1]:
        return "H3"
    if (tot[1] - 1) % 3:
        return "B"
    ts = {t for _, t, _ in parts}
    if 3 not in ts and (tot[0] / 3 - tot[2] - F(1, 3)) % 1:
        return "A"
    if not ts & {2, 4} and ((tot[0] - 3 * tot[2]) / 2) % 1:
        return "C"
    return "pass"


# ------------------------------------------------------------------ monomials in the vevs

class VevTable:
    """Multisets of the vev fields S by their summed u1 charge: levels[d] maps a charge sum to
    the multisets of size d (d <= ceil(dmax / 2)); `find(target, dmin, dmax)` lists every
    multiset (sorted index tuple) of size dmin..dmax adding up to `target`, by splitting the size
    in two halves and looking one half up. Charges are scaled to integers."""

    def __init__(self, S: list[Field], dmax: int, scale: int = 72):
        self.S, self.dmax, self.scale = S, dmax, scale
        self.vecs = [self.key(f.u1) for f in S]
        self.levels: list[dict] = [{(0,) * 24: [()]}]
        for _ in range((dmax + 1) // 2):
            nxt: dict = defaultdict(list)
            for v, mss in self.levels[-1].items():
                for ms in mss:
                    for i in range(ms[-1] if ms else 0, len(S)):
                        nxt[tuple(a + b for a, b in zip(v, self.vecs[i], strict=True))].append(
                            ms + (i,))
            self.levels.append(dict(nxt))

    def key(self, u1) -> tuple:
        out = []
        for x in u1:
            y = x * self.scale
            assert y.denominator == 1, "raise VevTable.scale"
            out.append(int(y))
        return tuple(out)

    def find(self, target, dmin: int, dmax: int) -> list[tuple[int, ...]]:
        assert dmax <= self.dmax
        t = self.key(target)
        out = set()
        for d in range(max(dmin, 0), dmax + 1):
            d1, d2 = d // 2, d - d // 2
            for v1, l1 in self.levels[d1].items():
                l2 = self.levels[d2].get(tuple(a - b for a, b in zip(t, v1, strict=True)))
                if l2:
                    out.update(tuple(sorted(m1 + m2)) for m1 in l1 for m2 in l2)
        return sorted(out, key=lambda x: (len(x), x))


def _parts(fields: list[Field], ms, S) -> list[tuple[int, int, tuple]]:
    c = Counter(ms)
    return [(1, f.t, f.rb) for f in fields] + [(n, S[i].t, S[i].rb) for i, n in c.items()]


def d_flat_weights(S: list[Field], an) -> list[int] | None:
    """Integer w > 0 and lambda > 0 with sum w_i u1_i + lambda an = 0 (D-flat for every U(1),
    the FI term of the anomalous U(1) cancelled: Tr Q_A = an.an > 0 for Q_A = p.an), or None.
    Exact: an LP interior point, rounded and checked."""
    from strings4d.rigid_census_vacua import positive_weights
    vecs = [tuple(f.u1) for f in S] + [tuple(an)]
    w = positive_weights(vecs)
    if w is None:
        return None
    assert all(sum((wi * v[j] for wi, v in zip(w, vecs, strict=True)), F(0)) == 0
               for j in range(24))
    return w


def f_sources(fields: list[Field], S: list[Field], dmax: int, table=None) -> list[tuple]:
    """Rule-passing gauge-invariant monomials that make an F-term non-zero at the vevs S:
    psi * prod phi^n (psi a non-abelian singlet not in S, |n| >= 2) and prod phi^n (|n| >= 2),
    of degree <= dmax. Returns [(degree, psi index or None, multiset)]."""
    zero = tuple(F(0) for _ in range(24))
    tab = table or VevTable(S, dmax)
    out = []
    for ms in tab.find(zero, 2, dmax):
        if rules_ok(_parts([], ms, S)) == "pass":
            out.append((len(ms), None, ms))
    sid = {id(f) for f in S}
    for i, f in enumerate(fields):
        if id(f) in sid or not f.nonabelian_singlet():
            continue
        tgt = tuple(-x for x in f.u1)
        for ms in tab.find(tgt, 2, dmax - 1):
            if rules_ok(_parts([f], ms, S)) == "pass":
                out.append((len(ms) + 1, i, ms))
    return sorted(out, key=lambda x: x[0])


def sm_charged(fl: Field, colour: int, weak: int) -> bool:
    return fl.dims[colour] > 1 or fl.dims[weak] > 1 or fl.y != 0


def mass_classes(fields: list[Field], factors, colour: int, weak: int):
    """Pairs (class, conjugate class) of SM-charged fields: a class is (full irrep labels, Y);
    the conjugate class has the conjugate labels and -Y. Returns [(key, [i...], [j...])], each
    unordered pair once (self-conjugate classes have the same list twice)."""
    cls: dict = defaultdict(list)
    for i, f in enumerate(fields):
        if sm_charged(f, colour, weak):
            cls[rep_key(f, factors), f.y].append(i)
    done, out = set(), []
    for key, idx in sorted(cls.items(), key=str):
        if key in done:
            continue
        j = fields[idx[0]]
        ck = (conj_key(j, factors), -key[1])
        done |= {key, ck}
        out.append((key, idx, cls.get(ck, [])))
    return out


def mass_rank(fields: list[Field], xs, xbs, S: list[Field], dmax: int, self_conj: bool,
              table=None, cache=None):
    """(generic rank, number of X copies, number of Xbar copies, {(i, j): lowest degree}) of
    the mass matrix X_i Xbar_j prod phi^n (1 <= |n| <= dmax - 2, rule-passing). Copies of one
    multiplet (multiplicity n) are separate rows/columns with the same pattern. Edges are
    evaluated lazily inside the augmenting-path matching (the dict lists the evaluated ones)."""
    tab = table or VevTable(S, dmax - 2)
    rows = [i for i in xs for _ in range(fields[i].n)]
    cols = [j for j in xbs for _ in range(fields[j].n)]
    known: dict = {} if cache is None else cache

    def edge(i, j):
        if (i, j) not in known:
            tgt = tuple(-(a + b) for a, b in zip(fields[i].u1, fields[j].u1, strict=True))
            known[i, j] = None
            for ms in tab.find(tgt, 1, dmax - 2):
                if rules_ok(_parts([fields[i], fields[j]], ms, S)) == "pass":
                    known[i, j] = len(ms) + 2
                    break
        return known[i, j]

    match: dict = {}

    def aug(r, seen):
        for c, j in enumerate(cols):
            if c in seen or (self_conj and c == r) or edge(rows[r], j) is None:
                continue
            seen.add(c)
            if c not in match or aug(match[c], seen):
                match[c] = r
                return True
        return False

    rank = sum(aug(r, set()) for r in range(len(rows)))
    return rank, len(rows), len(cols), {k: v for k, v in known.items() if v is not None}


def net_sm_excess(fields: list[Field], factors, colour: int, weak: int) -> Counter:
    """For every pair (class, conjugate class) of SM-charged fields, the net number of states
    (multiplicity x dimension) that no mass term invariant under the kept group can lift:
    {(class key, sign): states}; sign +1 if the class itself is in excess."""
    out: Counter = Counter()
    for key, xs, xbs in mass_classes(fields, factors, colour, weak):
        d = int(np.prod(fields[xs[0]].dims))
        n = sum(fields[i].n for i in xs) - sum(fields[j].n for j in xbs)
        if xs is xbs:
            continue
        if n:
            out[key] += n * d
    return out


def excess_with_kept(fields: list[Field], factors, colour: int, weak: int,
                     kept: list[int]) -> Counter:
    """net_sm_excess for the subgroup with only the factors `kept` (indices into `factors`),
    from the fields of the full group (branching: an irrep of a removed factor gives dim
    copies). Keys use the labels of the kept factors in `kept` order; same output as
    net_sm_excess(fields_of(sectors, m, [factors[i] for i in kept], y), ...) (test)."""
    cnt: Counter = Counter()
    dim: dict = {}
    conj: dict = {}
    for f in fields:
        if not sm_charged(f, colour, weak):
            continue
        key = (tuple(factors[i].labels(f.hw) for i in kept), f.y)
        cnt[key] += f.n * int(np.prod([d for i, d in enumerate(f.dims) if i not in kept]))
        dim[key] = int(np.prod([f.dims[i] for i in kept]))
        conj[key] = (tuple(conj_labels(factors[i], f.hw) for i in kept), -f.y)
    out: Counter = Counter()
    done: set = set()
    for key in sorted(cnt, key=str):
        if key in done:
            continue
        done |= {key, conj[key]}
        if conj[key] != key and cnt[key] != cnt.get(conj[key], 0):
            out[key] += (cnt[key] - cnt.get(conj[key], 0)) * dim[key]
    return out


SM_FAMILY = {((0, 1), 2, Fraction(1, 6)): 3, ((1, 0), 1, Fraction(-2, 3)): 3,
             ((1, 0), 1, Fraction(1, 3)): 3, ((0, 0), 2, Fraction(-1, 2)): 3,
             ((0, 0), 1, Fraction(1)): 3}


def sm_projection(excess: Counter, factors, colour: int, weak: int) -> Counter:
    """The excess written as SM states {(colour labels, weak dim, Y, irrep of the rest): number},
    in the left-handed SM conventions (a (3,1) at -1/3 in excess counts as -1 d^c). Classes
    with different labels under the rest of the kept group are kept apart: they cannot pair."""
    out: Counter = Counter()
    for (labs, y), n in excess.items():
        col = labs[colour]
        wk = 2 if labs[weak] == (1,) else (1 if labs[weak] == (0,) else -1)
        rest = tuple(lab for i, lab in enumerate(labs) if i not in (colour, weak))
        per = (3 if col != (0, 0) else 1) * (wk if wk > 0 else 1)
        if (col, wk, y) in SM_FAMILY:
            out[col, wk, y, rest] += int(n) // per
        elif (col[::-1], wk, -y) in SM_FAMILY:
            out[col[::-1], wk, -y, rest] -= int(n) // per
        else:
            out[col, wk, y, rest] += int(n) // per
    return Counter({k: v for k, v in out.items() if v})


def exactly_three_families(excess: Counter, factors, colour: int, weak: int) -> bool:
    """True iff the unliftable excess is exactly 3 SM families, every state in a class of its
    own kind with positive sign (no cancellation between different irreps of the kept group)."""
    pr = sm_projection(excess, factors, colour, weak)
    tot: Counter = Counter()
    for (col, wk, y, _), n in pr.items():
        if n < 0 or (col, wk, y) not in SM_FAMILY:
            return False
        tot[col, wk, y] += n
    return tot == Counter(SM_FAMILY)


def fractional(fl: Field, factors, colour: int, weak: int) -> bool:
    """Electric charge outside the SM lattice: Q + triality/3 not an integer for some T3."""
    col = factors[colour].labels(fl.hw)
    tri = F((col[1] + 2 * col[0]) % 3, 3)     # the label (0, 1) is the 3 (classify)
    wk = factors[weak].labels(fl.hw)[0]
    return any((fl.y + F(wk - 2 * j, 2) + tri) % 1 for j in range(wk + 1))


def flat_support(S: list[Field], an) -> list[int]:
    """Indices of S that carry |vev|^2 > 0 in some D-flat solution (sum w_i u1_i = -lambda an,
    w >= 0, lambda > 0); the sum of such solutions has exactly this support (LP, floats; the
    final set is re-checked exactly with d_flat_weights)."""
    from scipy.optimize import linprog
    if not S:
        return []
    a = np.array([[float(f.u1[j]) for f in S] + [float(an[j])] for j in range(24)])
    out = []
    for i in range(len(S)):
        lb = [0.0] * (len(S) + 1)
        lb[i] = 1.0
        lb[-1] = 1e-3
        lp = linprog(np.zeros(len(S) + 1), A_eq=a, b_eq=np.zeros(24),
                     bounds=[(x, None) for x in lb], method="highs")
        if lp.status == 0:
            out.append(i)
    return out


def conflict_free(S: list[Field], factors_broken) -> bool:
    """No two vevs with the same (t, r_B) whose weights differ by a root of a broken factor
    (they could sit in one multiplet and give off-diagonal D-terms)."""
    roots = {tuple(int(x) for x in r) for f in factors_broken for r in f.pos}
    roots |= {tuple(-x for x in r) for r in roots}
    for a_, b_ in itertools.combinations(S, 2):
        if (a_.t, a_.rb) == (b_.t, b_.rb) and \
                tuple(int(x) - int(y) for x, y in zip(a_.hw, b_.hw, strict=True)) in roots:
            return False
    return True


def singlet_possible(fields: list[Field], factors) -> bool:
    """Necessary and (with at most two non-trivial irreps per factor) sufficient condition for
    the product of the irreps to contain a singlet: per factor the non-trivial irreps are none,
    or a conjugate pair. Returns False also when it cannot decide (three or more non-trivial)."""
    for f in factors:
        labs = [f.labels(x.hw) for x in fields]
        nt = [i for i, lab in enumerate(labs) if any(lab)]
        if not nt:
            continue
        if len(nt) != 2 or conj_labels(f, fields[nt[0]].hw) != labs[nt[1]]:
            return False
    return True


def coupling_degree(ext: list[Field], factors, S: list[Field], table, dmax: int,
                    colour: int | None = None):
    """Lowest degree <= dmax of a rule-passing monomial prod(ext) * prod phi^n (phi in S, the
    table built on S), or None. `colour` (index in factors): the three externals may be a
    3 x 3b x 1 of colour (any SU(3) has 3 x 3b ⊃ 1), handled by dropping colour from the
    singlet test when exactly two externals are coloured and conjugate."""
    facs = [f for i, f in enumerate(factors) if i != colour] if colour is not None else factors
    if colour is not None:
        cl = [factors[colour].labels(x.hw) for x in ext]
        nt = [i for i, lab in enumerate(cl) if any(lab)]
        if nt and (len(nt) != 2 or conj_labels(factors[colour], ext[nt[0]].hw) != cl[nt[1]]):
            return None
    if not singlet_possible(ext, facs):
        return None
    tgt = tuple(-sum((x.u1[j] for x in ext), F(0)) for j in range(24))
    if len(ext) >= 3 and all(x == 0 for x in tgt) and rules_ok(_parts(ext, (), S)) == "pass":
        return len(ext)
    lo = max(1, 3 - len(ext))
    for ms in table.find(tgt, lo, dmax - len(ext)):
        if rules_ok(_parts(ext, ms, S)) == "pass":
            return len(ext) + len(ms)
    return None

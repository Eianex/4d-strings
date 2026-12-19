"""core-48: the vacuum of the three-family level-2 SU(5) point P47 (R830-).

Author: opus-5.5-high (2026-12-17). Note: notes/core-48.md. Only the primes 2 and 3.

P47 (core-47, R825): Spin(32)/Z2 on T6/Z6-II (SU(3)^3 lattice, v = (1, 2, -3)/6) with
V = (1/6)(-1, 1^8, 2^5, 3, 0), W5 = (1/4)(-1, 1^4, -1, 3^3, -1^6, 3),
W6 = (1/2)(0^6, 1^3, 0^5, -1, 2);
gauge group SU(5)_a x SU(5)_b x SU(3) x U(1)^6, three net families of the diagonal SU(5)_2.

Fields. Every massless left-handed state of core_fortyseven.spectrum is grouped into fields:
(sector, plane, fixed-point label, gamma, right mover, oscillators, U(1) charges) -> one irrep of
SU(5)_a x SU(3) x SU(5)_b. A geometric multiplicity 2 (gamma = 0 in theta^2, theta^3, theta^4:
the plane-1 origin and the symmetric combination of the non-origin orbit) is split into two
fields with plane-1 class 'o' (origin) and 'n' (non-origin); gamma != 0 is class 'n'.

Selection rules for a superpotential term (all necessary conditions):
* gauge: the 16-dim weights sum to zero (every Cartan charge, the anomalous U(1) included);
* Z6: sectors sum to 0 mod 6;
* H-momentum (core_twentyeight.h_rule, Kobayashi-Parameswaran-Ramos-Sanchez-Zavala
  arXiv:1107.2137): with R = q_sh + 1/2 - oscillators per plane and Delta_i = sum R_i - 1,
  n = 3: Delta = 0; n > 3: Delta_i = 0 in every plane with fewer than 3 twisted fields and
  sum |Delta_i| <= n - 3 ("H"); "R" adds Delta_i = 0 mod (6, 3, 2) (discrete R symmetry of each
  plane of the factorisable SU(3)^3 lattice);
* gamma: the theta eigenphases sum to 0 mod 1;
* space group, plane 2 (order 3, no Wilson line in P47, so not implied by gauge invariance):
  sum over the fields twisted in plane 2 (k = 1, 2, 4, 5) of k * j = 0 mod 3, j the plane-2
  fixed point (l = (1 - theta^k) f = k f in Lambda/(1 - theta) Lambda = Z3);
* space group, plane 3 (order 2): sum over odd-k fields of (a5, a6) = 0 mod 2 (implied by gauge
  invariance through W5, W6; checked anyway);
* space group, plane 1: trivial if a theta or theta^5 field is present ((1 - theta) Lambda =
  Lambda) or if both theta^2/theta^4 and theta^3 fields are present (index 3 and 4 coprime);
  if all twisted fields are theta^3 (Z2 x Z2 rule) or all are theta^2/theta^4 (Z3 rule) the
  number of class-'n' fields must not be 1 (two or more non-origin points can always be chosen
  to sum to zero, one cannot).

Vacuum (R830): the plane-3 bifundamental Phi = (5, 5b) (weights x_i) and its conjugate
Phibar (weights -x_i), diagonal vevs phi_i = phibar_i = v_3 (i = 1, 2, 3), v_2 (i = 4, 5): for
v_3 = v_2 SU(5)_a x SU(5)_b -> SU(5)_2, for v_3 != v_2 the 24 direction -> SU(3) x SU(2) x U(1)_Y;
plus the FI singlet S0 (theta^3, label (1, 1), weight -T/12, T the anomalous direction).
"""

from __future__ import annotations

import itertools
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from fractions import Fraction
from functools import cache

from strings4d import core_fortyseven as c
from strings4d import core_fortysix as c46

Fr = Fraction
dot = c.dot
frac = c.frac
R_ORDER = (6, 3, 2)

P47 = c.Model(c.V47, W5=c.W5_47, W6=c.W6_47)
BL47 = [((0, 1, 2, 3, 4, 5, 6, 7, 8), (-1,) + (1,) * 8), ((9, 10, 11, 12, 13), (-1,) * 5)]


def diag47() -> c.Diagonal:
    (d,) = c.diag_candidates(P47, BL47)
    return d


def twisted_planes(k: int) -> tuple:
    return tuple(bool(frac(k * v)) for v in c.TWIST[1:])


# ------------------------------------------------------------------ fields

@dataclass(eq=False)
class Field:
    idx: int
    k: int
    plane: int
    label: tuple
    gamma: Fraction
    pclass: str | None
    R: tuple
    weights: list = field(repr=False)
    hw: tuple = ()
    charges: tuple = ()
    rep: str = ""          # SU(5)_a x SU(3) x SU(5)_b
    su5: Counter = field(default_factory=Counter)  # SU(5)_2 content

    @property
    def sector(self) -> str:
        return f"U{self.plane}" if self.k == 0 else f"T{self.k}"

    def name(self) -> str:
        lab = "".join(map(str, self.label))
        pc = self.pclass or ""
        g = "" if not self.gamma else f"g{self.gamma}"
        return f"{self.sector}[{lab}{g}{pc}]{self.rep}#{self.idx}"


def _u1_basis(model: c.Model) -> list[tuple]:
    import sympy
    rts = c.gauge_roots(model)
    m = sympy.Matrix([[sympy.Rational(x.numerator, x.denominator) for x in r] for r in rts])
    out = []
    for v in m.nullspace():
        out.append(tuple(Fr(int(sympy.fraction(x)[0]), int(sympy.fraction(x)[1])) for x in v))
    return out


@cache
def _fields_cached(key, dkey=None) -> tuple:
    model = c.Model(*key[:4], lattice=key[4])
    from strings4d.lie_weights import cartan_a, decompose
    comps = c.components(model)
    ranks = tuple(len(cp) for cp in comps)
    u1 = _u1_basis(model)
    d = c.Diagonal(*dkey) if dkey else None
    slots: dict = defaultdict(list)
    for st in c.spectrum(model):
        ch = tuple(dot(st["p"], u) for u in u1)
        key2 = (st["k"], c.plane_of(st), st["label"], st["gamma"], st["qs"], st["osc"], ch)
        slots[key2].append(st)
    out = []
    for key2 in sorted(slots, key=str):
        sts = slots[key2]
        k, plane, label, gamma, qs, osc, ch = key2
        mults = {s["mult"] for s in sts}
        assert len(mults) == 1, key2
        mult = mults.pop()
        w: Counter = Counter()
        for s in sts:
            w[(tuple(tuple(int(dot(s["p"], r)) for r in cp) for cp in comps), ())] += 1
        dec = decompose(w, ranks)
        assert sum(dec.values()) == 1, (key2, dec)   # one irrep per slot and charge
        ((hw, _),) = dec
        rep = "x".join(c46.rep_name(cartan_a(len(cp)), h) for cp, h in zip(comps, hw, strict=True))
        weights = [s["p"] for s in sts]
        su5: Counter = Counter()
        if d is not None:
            ww: Counter = Counter()
            for p in weights:
                ww[((d.labels(p),), ())] += 1
            for ((h5,), _), n in decompose(ww, (4,)).items():
                su5[c46.rep_name(cartan_a(4), h5)] += n
        st0 = sts[0]
        R = c.r_boson(st0)
        if mult == 2:
            classes = ["o", "n"]
        elif k in (2, 3, 4):
            classes = ["n" if gamma else "o"]
        else:
            classes = [None]
        for pc in classes:
            out.append(Field(len(out), k, plane, label, gamma, pc, R, weights, hw, ch, rep, su5))
    return tuple(out)


def fields(model: c.Model = P47, d: c.Diagonal | None = None) -> tuple:
    """Fields of `model`; SU(5)_2 content with respect to the diagonal d (default: P47's)."""
    if d is None and model.key() == P47.key():
        d = diag47()
    return _fields_cached(model.key(), (d.a, d.b, d.s, d.t) if d else None)


# ------------------------------------------------------------------ selection rules

def h_ok(fs, strong: bool = False) -> bool:
    """SUPERSEDED (core-58, R930): "H" lets Delta_i = +-1, +-2 through, which violates twist
    invariance (KPRZ arXiv:1107.2137 eq. twistinvfin); "R" (strong) ignores the gamma-phase
    terms of the R-charges (arXiv:1301.2322, arXiv:1308.3435). Kept unchanged for the old
    results; new work: core_fiftyeight.rules_ok_lit."""
    n = len(fs)
    delta = [sum((f.R[i] for f in fs), Fr(0)) - 1 for i in range(3)]
    if any(x.denominator != 1 for x in delta):
        return False
    if n == 3:
        return delta == [0, 0, 0]
    tw = [sum(twisted_planes(f.k)[i] for f in fs) for i in range(3)]
    if any(delta[i] and tw[i] < 3 for i in range(3)):
        return False
    if sum(abs(x) for x in delta) > n - 3:
        return False
    if strong and any(delta[i] % R_ORDER[i] for i in range(3)):
        return False
    return True


def geometry_ok(fs) -> bool:
    """Z6, gamma and the space-group rules of the three planes (module docstring)."""
    if sum(f.k for f in fs) % 6:
        return False
    if frac(sum((f.gamma for f in fs), Fr(0))):
        return False
    if sum(f.k * f.label[0] for f in fs if f.k in (1, 2, 4, 5)) % 3:
        return False
    odd = [f for f in fs if f.k % 2]
    for pos in (-2, -1):
        if sum(f.label[pos] for f in odd) % 2:
            return False
    ks = {f.k for f in fs if f.k}
    if ks and not ks & {1, 5}:
        if ks <= {3} or ks <= {2, 4}:
            if sum(1 for f in fs if f.k and f.pclass == "n") == 1:
                return False
    return True


def rules_ok(fs, rules: str = "H") -> bool:
    """Old rules (SUPERSEDED by core_fiftyeight.rules_ok_lit, R930): geometry (with a separate
    gamma-sum rule, not justified by arXiv:1301.2322 / 1308.3435) and h_ok."""
    return geometry_ok(fs) and h_ok(fs, strong=(rules == "R"))


def gauge_ok(weights) -> bool:
    return not any(sum(c_) for c_ in zip(*weights, strict=True))


# ------------------------------------------------------------------ the vacuum (R830)

def vev_fields(model: c.Model = P47, d: c.Diagonal | None = None) -> dict:
    if d is None:
        d = diag47()
    return _vev_fields_cached(model.key(), (d.a, d.b, d.s, d.t))


@cache
def _vev_fields_cached(key, dkey) -> dict:
    """Phi = U3 (5, 5b) with weights x_i, Phibar = U3 (5b, 5) with weights -x_i, and the FI
    singlets: the fields carrying the weights of the Cartan-level FI solution of
    core_fortyseven.fi_cancellation (for P47 one weight, -T/12: S0 in its two plane-1 copies)."""
    model = c.Model(*key[:4], lattice=key[4])
    d = c.Diagonal(*dkey)
    fs = fields(model, d)
    xs = d.vevs
    phi = [f for f in fs if f.k == 0 and all(x in f.weights for x in xs)]
    phib = [f for f in fs if f.k == 0 and all(tuple(-t for t in x) in f.weights for x in xs)]
    T = anomalous_T(model)
    fi = c.fi_cancellation(model, d)
    sw = [tuple(Fr(x) for x in s[1]) for s in fi["support"]] if fi["feasible"] else []
    s0 = [f for f in fs if any(w in f.weights for w in sw) and f.rep == "1x1x1"]
    assert len(phi) == 1 and len(phib) == 1, (phi, phib)
    return {"Phi": phi[0], "Phibar": phib[0], "S0": s0, "x": xs,
            "s0": sw[0] if len(sw) == 1 else None, "T": T, "fi": fi, "d": d}


def anomalous_T(model: c.Model = P47) -> tuple:
    T = [Fr(0)] * 16
    for st in c.spectrum(model):
        for i in range(16):
            T[i] += st["mult"] * st["p"][i]
    return tuple(T)


def _solve_exact(cols: list[tuple], t: tuple):
    """Unique rational solution y of sum_j y_j cols_j = t (cols linearly independent), or None
    (exact Gaussian elimination over Fractions)."""
    n = len(cols)
    rows = [[col[i] for col in cols] + [t[i]] for i in range(len(t))]
    piv = []
    r = 0
    for j in range(n):
        p = next((i for i in range(r, len(rows)) if rows[i][j]), None)
        if p is None:
            continue
        rows[r], rows[p] = rows[p], rows[r]
        inv = 1 / rows[r][j]
        rows[r] = [x * inv for x in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][j]:
                f = rows[i][j]
                rows[i] = [x - f * y for x, y in zip(rows[i], rows[r], strict=True)]
        piv.append(j)
        r += 1
    assert len(piv) == n
    if any(row[-1] for row in rows[r:]):
        return None
    return [rows[i][-1] for i in range(n)]


def vev_monomial(target: tuple, external: list, rules: str = "H", pmax: int = 3,
                 vf: dict | None = None):
    """Smallest product M of vev fields (Phi_i, Phibar_i, S0 o/n) with weight(M) = target such
    that external + M passes the selection rules. Returns (degree of M, c, pairs, m_o, m_n)
    with c_i = (#Phi_i - #Phibar_i) beyond the pairs, or None. Phi_i Phibar_i pairs (weight 0)
    pad the monomial (Tr (Phi Phibar)^p)."""
    vf = vf or vev_fields()
    sol = _solve_exact(list(vf["x"]) + [vf["s0"]], target)
    if sol is None or any(y.denominator != 1 for y in sol) or sol[-1] < 0:
        return None
    cvec, m = [int(y) for y in sol[:5]], int(sol[-1])
    u0 = sum(abs(y) for y in cvec)
    best = None
    for p in range(pmax + 1):
        for mn in range(m + 1):
            fs = list(external) + [vf["Phi"]] * (sum(y for y in cvec if y > 0) + p) + \
                [vf["Phibar"]] * (sum(-y for y in cvec if y < 0) + p) + \
                [vf["S0"][0]] * (m - mn) + [vf["S0"][1]] * mn
            if len(fs) < 3:
                continue
            if rules_ok(fs, rules):
                deg = u0 + 2 * p + m
                if best is None or deg < best[0]:
                    best = (deg, tuple(cvec), p, m - mn, mn)
        if best is not None:
            break
    return best


# ------------------------------------------------------------------ extended vacua (R831-R832)

def singlet_letters(model: c.Model = P47, triplets: bool = True) -> list:
    """Candidate vev weights beyond Phi, Phibar: every weight of a field that is a singlet of
    SU(5)_a x SU(5)_b (all its weights have zero SU(5) labels): full singlets (U1, theta,
    theta^3) and, with triplets=True, the weights of the hidden SU(3) (anti)triplets (U2, theta^3)
    (a vev of one weight of a 3 and of the opposite weight of a 3b is D-flat for SU(3)).
    Returns [(weight, [fields with that weight])] sorted by weight."""
    by_w: dict = defaultdict(list)
    for f in fields(model):
        if f.rep not in (("1x1x1", "1x3x1", "1x3bx1") if triplets else ("1x1x1",)):
            continue
        if f.k == 0 and f.plane == 3:
            continue
        for p in f.weights:
            if any(p):
                by_w[p].append(f)
    return sorted(by_w.items(), key=lambda kv: str(kv[0]))


def _key(p) -> bytes:
    return bytes((int(x * 12) + 128) for x in p)


def monomial_table(letters: list, dmax: int) -> dict:
    """{weight key: [tuple of letter indices (multiset)]} for all multisets of 1..dmax letters
    (weights of `letters` = [(weight, fields)])."""
    import numpy as np
    ws = [np.array([int(x * 12) for x in w], dtype=np.int16) for w, _ in letters]
    out: dict = defaultdict(list)
    level = [((), np.zeros(16, dtype=np.int16))]
    for _ in range(dmax):
        new = []
        for idx, s in level:
            start = idx[-1] if idx else 0
            for j in range(start, len(ws)):
                t = s + ws[j]
                nid = idx + (j,)
                new.append((nid, t))
                out[bytes((t + 128).astype(np.uint8))].append(nid)
        level = new
    return out


def _phi_split(target: tuple, vf: dict):
    """target = sum_i c_i x_i + r with r orthogonal to the SU(5)_a x SU(5)_b roots: returns the
    integer c0 (min_i c_i = 0 representative of c mod (1, ..., 1)) and r, or None."""
    d = vf["d"]
    xs = vf["x"]
    # coefficient of x_i read on the b-block coordinate b_i (x_i[b_i] = -t_i)
    tb = [target[d.b[i]] / (-d.t[i]) for i in range(5)]
    # the SU(5)_b part of target is tb - mean(tb); c_i - c_j = tb_i - tb_j must be integers
    diffs = [tb[i] - tb[0] for i in range(5)]
    if any(x.denominator != 1 for x in diffs):
        return None
    c0 = [int(x) for x in diffs]
    m = min(c0)
    c0 = [x - m for x in c0]
    r = tuple(target[j] - sum(c0[i] * xs[i][j] for i in range(5)) for j in range(16))
    return c0, r


def mass_terms(fa, fb, letters, table, wa, wb, rules: str = "H", dmax: int = 7,
               pmax: int = 2, lam=(-1, 0, 1), vf=None, allowed_fields=None):
    """Lowest-degree vev monomials M (Phi, Phibar, det Phi, det Phibar, singlet letters) with
    fa(wa) fb(wb) M allowed. Returns (degree, description) or None."""
    vf = vf or vev_fields()
    target = tuple(-x - y for x, y in zip(wa, wb, strict=True))
    sp = _phi_split(target, vf)
    if sp is None:
        return None
    c0, _ = sp
    w = tuple(sum(x[j] for x in vf["x"]) for j in range(16))
    best = None
    for la in lam:
        cvec = [x + la for x in c0]
        r = tuple(target[j] - sum(cvec[i] * vf["x"][i][j] for i in range(5)) for j in range(16))
        nphi = sum(x for x in cvec if x > 0)
        nphib = sum(-x for x in cvec if x < 0)
        base = nphi + nphib
        cands = [()] if not any(r) else table.get(_key(r), [])
        for mono in cands:
            deg0 = base + len(mono)
            if deg0 > dmax or (best and deg0 >= best[0]):
                continue
            choices = [letters[j][1] for j in mono]
            if allowed_fields is not None:
                choices = [[f for f in ch if f.idx in allowed_fields] for ch in choices]
            for assign in _assignments(mono, choices):
                for p in range(pmax + 1):
                    fs = [fa, fb] + [vf["Phi"]] * (nphi + p) + [vf["Phibar"]] * (nphib + p) + \
                        list(assign)
                    if len(fs) < 3:
                        continue
                    if rules_ok(fs, rules):
                        deg = deg0 + 2 * p
                        if best is None or deg < best[0]:
                            best = (deg, {"Phi": nphi + p, "Phibar": nphib + p,
                                          "letters": sorted(f.name() for f in assign)})
                        break
    del w
    return best


def _assignments(mono, choices):
    """Field choices for a multiset of letters: combinations with replacement per letter."""
    groups = Counter(mono)
    per = []
    for j, n in groups.items():
        ch = choices[list(mono).index(j)]
        per.append(list(itertools.combinations_with_replacement(ch, n)))
    for combo in itertools.product(*per):
        yield tuple(f for grp in combo for f in grp)


def vev_invariants(letters, table, rules: str = "H", pmax: int = 2, vf=None) -> list:
    """Allowed superpotential terms made only of candidate vev fields: weight-zero multisets of
    singlet letters (times (Phi Phibar)^p). Returns [(degree, sorted field indices, p)] with every
    field assignment that passes the rules (one per assignment and minimal p)."""
    vf = vf or vev_fields()
    out = []
    for mono in table.get(_key((Fr(0),) * 16), []):
        choices = [letters[j][1] for j in mono]
        for assign in _assignments(mono, choices):
            for p in range(pmax + 1):
                fs = list(assign) + [vf["Phi"]] * p + [vf["Phibar"]] * p
                if len(fs) >= 3 and rules_ok(fs, rules):
                    out.append((len(fs), tuple(sorted(f.idx for f in assign)), p))
                    break
    return sorted(set(out))


def terms_for(externals: list, letters, table, rules: str = "H", pmax: int = 2,
              lam=(-1, 0, 1), vf=None) -> list:
    """All allowed terms externals x M with M = Phi/Phibar part x singlet letters from `table`:
    one entry per field assignment, [(order, frozenset of singlet field indices, nPhi, nPhibar)]
    with the minimal number of Phi Phibar pairs. externals = [(field, weight)]."""
    vf = vf or vev_fields()
    target = tuple(-sum((w[j] for _, w in externals), Fr(0)) for j in range(16))
    sp = _phi_split(target, vf)
    if sp is None:
        return []
    c0, _ = sp
    ext = [f for f, _ in externals]
    out = {}
    for la in lam:
        cvec = [x + la for x in c0]
        r = tuple(target[j] - sum(cvec[i] * vf["x"][i][j] for i in range(5)) for j in range(16))
        nphi = sum(x for x in cvec if x > 0)
        nphib = sum(-x for x in cvec if x < 0)
        cands = ([()] if not any(r) else []) + list(table.get(_key(r), []))
        for mono in cands:
            choices = [letters[j][1] for j in mono]
            for assign in _assignments(mono, choices):
                for p in range(pmax + 1):
                    fs = ext + [vf["Phi"]] * (nphi + p) + [vf["Phibar"]] * (nphib + p) + \
                        list(assign)
                    if len(fs) >= 3 and rules_ok(fs, rules):
                        key = (frozenset(f.idx for f in assign), nphi + p, nphib + p)
                        order = len(fs)
                        if key not in out or order < out[key]:
                            out[key] = order
                        break
    return sorted(((o, k[0], k[1], k[2]) for k, o in out.items()), key=lambda t: (t[0], str(t)))


def singlet_candidates(model: c.Model = P47) -> list:
    """The SU(5)_a x SU(5)_b x SU(3) singlet fields that may get a vev (all but Phi, Phibar)."""
    return [f for f in fields(model) if f.rep == "1x1x1" and not (f.k == 0 and f.plane == 3)
            and any(f.weights[0])]


def vacuum_milp(cat: dict, f_order: int, m_order: int, force=(), forbid=(),
                delta: float = 0.05, big: float = 1000.0, time_limit: float = 120.0) -> dict:
    """Choose singlet vevs y_f in {0, 1} (Phi, Phibar always on) to maximise the number of
    massive vector-like SU(5)_2 pairs (a maximum matching of pairs with a mass term of order
    <= m_order made of vev fields, every SU(5)_2 component), subject to
      * Cartan D-flatness with the FI term: sum_f n_f w_f + d w = -T, delta y_f <= n_f <= big y_f;
      * F-flatness up to order f_order: no allowed term of order <= f_order made only of vev
        fields, and no allowed term X M (X not a vev, M vev fields) of order <= f_order.
    cat: output of catalogue(). Returns the vev set, the matching and the D-flat solution."""
    import numpy as np
    from scipy.optimize import Bounds, LinearConstraint, milp
    cands = singlet_candidates()
    ci = {f.idx: i for i, f in enumerate(cands)}
    nc = len(cands)
    vf = vev_fields()
    T = vf["T"]
    w = [sum(x[j] for x in vf["x"]) for j in range(16)]
    pairs = sorted(cat["mass"])
    # mass availability per pair: list of singlet sets (all components must have a term)
    ptermsets = []
    for pr in pairs:
        comps = cat["mass"][pr]
        sets_ = None
        for _, terms in comps:
            ss = {t[1] for t in terms if t[0] <= m_order}
            sets_ = ss if sets_ is None else {a | b for a in sets_ for b in ss}
            sets_ = _minimal_sets(sets_)
        ptermsets.append(sorted(sets_ or [], key=len))
    # variables: y (nc), n (nc), d (1), z per (pair, set), x per pair
    zlist = [(p, s) for p, sets_ in enumerate(ptermsets) for s in sets_]
    nz, npair = len(zlist), len(pairs)
    nv = 2 * nc + 1 + nz + npair
    iy, in_, id_, iz, ix = 0, nc, 2 * nc, 2 * nc + 1, 2 * nc + 1 + nz
    rows, lo, hi = [], [], []

    def add(coefs: dict, lb, ub):
        r = np.zeros(nv)
        for k, v in coefs.items():
            r[k] += v
        rows.append(r)
        lo.append(lb)
        hi.append(ub)

    for j in range(16):
        co = {in_ + i: float(f.weights[0][j]) for i, f in enumerate(cands) if f.weights[0][j]}
        co[id_] = float(w[j])
        add(co, -float(T[j]), -float(T[j]))
    for i in range(nc):
        add({in_ + i: 1, iy + i: -delta}, 0, np.inf)
        add({in_ + i: 1, iy + i: -big}, -np.inf, 0)
    bad = forbidden_sets(cat, f_order)
    for ext, s in bad:
        if any(i not in ci for i in s):
            continue
        co: dict = {}
        for i in s:
            co[iy + ci[i]] = co.get(iy + ci[i], 0) + 1
        if ext is not None and ext in ci:
            co[iy + ci[ext]] = co.get(iy + ci[ext], 0) - 1
        add(co, -np.inf, len(s) - 1)
    for k, (_, s) in enumerate(zlist):
        for i in s:
            add({iz + k: 1, iy + ci[i]: -1}, -np.inf, 0)
    for p in range(npair):
        co = {ix + p: 1}
        for k, (pp, _) in enumerate(zlist):
            if pp == p:
                co[iz + k] = -1
        add(co, -np.inf, 0)
    rowsets: dict = defaultdict(list)
    colsets: dict = defaultdict(list)
    for p, (a, b) in enumerate(pairs):
        rowsets[a].append(ix + p)
        colsets[b].append(ix + p)
    for grp in list(rowsets.values()) + list(colsets.values()):
        add({k: 1 for k in grp}, -np.inf, 1)
    lb = np.zeros(nv)
    ub = np.ones(nv)
    ub[in_:in_ + nc] = big
    lb[id_], ub[id_] = -big, big
    for i in force:
        lb[iy + ci[i]] = 1
    for i in forbid:
        ub[iy + ci[i]] = 0
    integ = np.zeros(nv)
    integ[iy:iy + nc] = 1
    integ[iz:] = 1
    cost = np.zeros(nv)
    cost[ix:] = -1.0
    cost[iy:iy + nc] = 1e-3
    res = milp(cost, constraints=LinearConstraint(np.array(rows), lo, hi), integrality=integ,
               bounds=Bounds(lb, ub), options={"time_limit": time_limit})
    if res.x is None:
        return {"status": res.status, "feasible": False}
    x = res.x
    vev = [cands[i].idx for i in range(nc) if x[iy + i] > 0.5]
    matched = [pairs[p] for p in range(npair) if x[ix + p] > 0.5]
    return {"status": res.status, "feasible": True, "vevs": vev, "matched": matched,
            "n": {cands[i].idx: round(float(x[in_ + i]), 4) for i in range(nc)
                  if x[iy + i] > 0.5},
            "imbalance": round(float(x[id_]), 4), "mip_gap": getattr(res, "mip_gap", None),
            "dual_bound": getattr(res, "mip_dual_bound", None)}


def _minimal_sets(sets_):
    out = []
    for s in sorted(sets_, key=len):
        if not any(o <= s for o in out):
            out.append(s)
    return set(out)


def forbidden_sets(cat: dict, f_order: int) -> list:
    """[(external singlet idx or None, singlet set)]: a vev set containing the set (and not the
    external) violates F-flatness at order <= f_order. Non-singlet externals never get a vev."""
    cands = {f.idx for f in singlet_candidates()}
    out = set()
    for o, s, _, _ in cat["inv"]:
        if o <= f_order:
            out.add((None, s))
    for x, lst in cat["F"].items():
        for _, (o, s, _, _) in lst:
            if o <= f_order:
                out.add((x if x in cands else None, s))
    return sorted(out, key=lambda t: (len(t[1]), str(t)))


# ------------------------------------------------------------------ Yukawa textures (R834)

def cubic_couplings(reps: tuple, rules: str = "H", vev_letters: int = 0, letters=None,
                    table=None, model: c.Model = P47, d: c.Diagonal | None = None) -> list:
    """Field triples (A, B, C) of SU(5)_2 reps `reps` (e.g. ('10b', '10b', '5b') for the up type
    in the conjugate reading) with a gauge-invariant weight combination wa + wb + wc (+ vev
    monomial if vev_letters > 0) passing the selection rules. Returns
    [(order, A.idx, B.idx, C.idx)] (A.idx <= B.idx when reps[0] == reps[1])."""
    by_rep = {r: [f for f in fields(model, d) if f.su5 == Counter({r: 1})] for r in set(reps)}
    out = []
    for a in by_rep[reps[0]]:
        for b in by_rep[reps[1]]:
            if reps[0] == reps[1] and b.idx < a.idx:
                continue
            for cc in by_rep[reps[2]]:
                best = None
                if vev_letters == 0:
                    if not rules_ok([a, b, cc], rules):
                        continue
                    wc = set(cc.weights)
                    if any(tuple(-x - y for x, y in zip(wa, wb, strict=True)) in wc
                           for wa in a.weights for wb in b.weights):
                        best = 3
                else:
                    for wa in a.weights:
                        for wb in b.weights:
                            for wc in cc.weights:
                                ts = terms_for([(a, wa), (b, wb), (cc, wc)], letters, table,
                                               rules)
                                if ts and (best is None or ts[0][0] < best):
                                    best = ts[0][0]
                if best is not None:
                    out.append((best, a.idx, b.idx, cc.idx))
    return out


# ------------------------------------------------------------------ variants (R835)

def _matching(edges: dict, rows, cols) -> int:
    """Maximum bipartite matching size (augmenting paths)."""
    match: dict = {}

    def aug(r, seen):
        for cc in edges.get(r, ()):
            if cc in seen:
                continue
            seen.add(cc)
            if cc not in match or aug(match[cc], seen):
                match[cc] = r
                return True
        return False
    return sum(1 for r in rows if aug(r, set()))


def minimal_vacuum_report(model: c.Model = P47, d: c.Diagonal | None = None,
                          dmax: int = 4, rules: str = "H") -> dict:
    """The minimal vacuum (Phi, Phibar, FI singlets) of a model: R2 charges of the vev fields,
    F-terms X M (M of vev fields, up to dmax FI singlets), the mass matrix of the vector-like
    SU(5)_2 pairs (5 - 5b and 10 - 10b; one component per pair) and its rank, and the
    renormalisable up-type couplings 10b 10b 5b."""
    if d is None:
        d = diag47()
    fs = fields(model, d)
    vf = vev_fields(model, d)
    sfields = vf["S0"]
    letters = sorted({w: [f for f in sfields if f.weights[0] == w]
                      for w in {f.weights[0] for f in sfields}}.items(), key=str)
    table = monomial_table(letters, dmax)
    vevs = [vf["Phi"], vf["Phibar"]] + list(sfields)
    out = {"vev_R2": sorted({str(f.R[1]) for f in vevs}),
           "fi_feasible": vf["fi"]["feasible"], "n_fi_fields": len(sfields)}
    fterms = []
    for f in fs:
        if f in vevs:
            continue
        for w in f.weights:
            if terms_for([(f, w)], letters, table, rules, vf=vf):
                fterms.append(f.idx)
                break
    out["F_terms"] = fterms
    inv = terms_for([], letters, table, rules, vf=vf)
    out["vev_invariants"] = len(inv)
    conj = {"5": "5b", "10": "10b"}
    A = [f for f in fs if f.su5 in (Counter({"5": 1}), Counter({"10": 1}))]
    B = [f for f in fs if f.su5 in (Counter({"5b": 1}), Counter({"10b": 1}))]
    edges: dict = defaultdict(list)
    for a in A:
        ra = next(iter(a.su5))
        for b in B:
            if conj[ra] != next(iter(b.su5)):
                continue
            wa = a.weights[0]
            la = d.labels(wa)
            wb = [w for w in b.weights if d.labels(w) == tuple(-x for x in la)][0]
            if terms_for([(a, wa), (b, wb)], letters, table, rules, vf=vf):
                edges[a.idx].append(b.idx)
    rank = _matching(edges, [a.idx for a in A], [b.idx for b in B])
    n = Counter()
    for f in fs:
        for r, k in f.su5.items():
            n[r] += k
    out.update({"n5": n["5"], "n5b": n["5b"], "n10": n["10"], "n10b": n["10b"],
                "rank": rank, "pairs": min(n["5"], n["5b"]) + min(n["10"], n["10b"]),
                "light_pairs": min(n["5"], n["5b"]) + min(n["10"], n["10b"]) - rank})
    up = cubic_couplings(("10b", "10b", "5b"), rules, model=model, d=d)
    byf = {f.idx: f for f in fs}
    diag_up = [(a, cc) for _, a, b, cc in up if a == b]
    degen = 0
    for (a1, c1), (a2, c2) in itertools.combinations(diag_up, 2):
        f1, f2 = byf[a1], byf[a2]
        if c1 == c2 and f1.k == f2.k and f1.label == f2.label and f1.weights == f2.weights \
                and {f1.pclass, f2.pclass} == {"o", "n"}:
            degen += 1
    out["up_cubics"] = len(up)
    out["up_degenerate_o_n"] = degen
    return out


def d_flat(vev_ids, model: c.Model = P47, delta: float = 1e-3) -> dict:
    """Cartan D-flatness with the FI term for singlet vevs vev_ids (plus Phi, Phibar with a
    common imbalance): LP for n_f >= delta (|vev|^2 in FI units) with sum n_f w_f + d w = -T.
    Non-Cartan D-terms vanish: the singlets are non-abelian singlets and x_i - x_j is no root."""
    import numpy as np
    from scipy.optimize import linprog
    byf = {f.idx: f for f in fields(model)}
    vf = vev_fields(model)
    w = [sum(x[j] for x in vf["x"]) for j in range(16)]
    cols = [[float(byf[i].weights[0][j]) for j in range(16)] for i in vev_ids]
    a = np.array(cols + [[float(x) for x in w], [-float(x) for x in w]]).T
    b = -np.array([float(x) for x in vf["T"]])
    nv = len(vev_ids)
    res = linprog(np.r_[np.ones(nv), 0, 0], A_eq=a, b_eq=b,
                  bounds=[(delta, None)] * nv + [(0, None)] * 2, method="highs")
    return {"feasible": res.status == 0,
            "n": dict(zip(vev_ids, [round(float(x), 4) for x in res.x[:nv]], strict=True))
            if res.status == 0 else None}


def check_vacuum(vev_ids, dmax: int = 6, rules: str = "H", model: c.Model = P47) -> dict:
    """Exact check of a vacuum Phi, Phibar + singlets vev_ids, with monomials of up to dmax
    singlet vevs (any number of Phi's): (i) allowed pure-vev terms (W and its derivatives) and
    (ii) allowed X M terms for every non-vev field X (F_X), each with its lowest order;
    (iii) the vector-like mass matrix (every pair, one SU(5)_2 component, lowest order) and the
    order-by-order rank (maximum matching)."""
    byf = {f.idx: f for f in fields(model)}
    vf = vev_fields(model)
    vset = set(vev_ids)
    groups: dict = defaultdict(list)
    for i in vev_ids:
        groups[byf[i].weights[0]].append(byf[i])
    letters = sorted(groups.items(), key=str)
    table = monomial_table(letters, dmax)
    inv = terms_for([], letters, table, rules, vf=vf)
    fterms = {}
    for f in fields(model):
        if f.idx in vset or f in (vf["Phi"], vf["Phibar"]):
            continue
        best = None
        for w in f.weights:
            ts = terms_for([(f, w)], letters, table, rules, vf=vf)
            if ts and (best is None or ts[0][0] < best):
                best = ts[0][0]
        if best is not None:
            fterms[f.idx] = best
    d = vf["d"]
    conj = {"5": "5b", "10": "10b"}
    fs = fields(model)
    A = [f for f in fs if f.su5 in (Counter({"5": 1}), Counter({"10": 1}))]
    B = [f for f in fs if f.su5 in (Counter({"5b": 1}), Counter({"10b": 1}))]
    order: dict = {}
    for a in A:
        for b in B:
            if conj[next(iter(a.su5))] != next(iter(b.su5)):
                continue
            wa = a.weights[0]
            wb = [w for w in b.weights if d.labels(w) == tuple(-x for x in d.labels(wa))][0]
            ts = terms_for([(a, wa), (b, wb)], letters, table, rules, vf=vf)
            if ts:
                order[(a.idx, b.idx)] = ts[0][0]
    ranks, ranks_by_rep = {}, {}
    rep_of = {f.idx: next(iter(f.su5)) for f in A + B}
    for o in sorted(set(order.values())):
        edges: dict = defaultdict(list)
        for (a, b), oo in order.items():
            if oo <= o:
                edges[a].append(b)
        ranks[o] = _matching(edges, [a.idx for a in A], [b.idx for b in B])
        ranks_by_rep[o] = {r: _matching(edges, [a.idx for a in A if rep_of[a.idx] == r],
                                        [b.idx for b in B])
                           for r in ("5", "10")}
    return {"invariants": sorted({t[0] for t in inv}), "n_invariants": len(inv),
            "min_invariant_order": min((t[0] for t in inv), default=None),
            "F_terms": fterms, "min_F_order": min(fterms.values(), default=None),
            "mass_order": order, "rank_by_order": ranks, "rank_by_rep": ranks_by_rep,
            "d_flat": d_flat(list(vev_ids), model)}


def clear_caches():
    _fields_cached.cache_clear()
    _vev_fields_cached.cache_clear()


def component_structure(vev_ids, dmax: int = 4, rules: str = "H", model: c.Model = P47) -> dict:
    """Doublet-triplet test (R833): for every 5 - 5b pair with a mass term made of the vevs, the
    lowest terms of each SU(5)_2 component (order, singlet set, number of Phi and Phibar). Returns
    {pair: True if all five components have the same structure (the doublet entry is the triplet
    entry with phi_i -> v2)} and the pairs whose terms carry Phi (entries proportional to
    v_3 or v_2)."""
    byf = {f.idx: f for f in fields(model)}
    vf = vev_fields(model)
    d = vf["d"]
    groups: dict = defaultdict(list)
    for i in vev_ids:
        groups[byf[i].weights[0]].append(byf[i])
    letters = sorted(groups.items(), key=str)
    table = monomial_table(letters, dmax)
    fs = fields(model)
    A = [f for f in fs if f.su5 == Counter({"5": 1})]
    B = [f for f in fs if f.su5 == Counter({"5b": 1})]
    same, with_phi = {}, []
    for a in A:
        for b in B:
            per = []
            for wa in a.weights:
                wb = [w for w in b.weights if d.labels(w) == tuple(-x for x in d.labels(wa))][0]
                ts = terms_for([(a, wa), (b, wb)], letters, table, rules, vf=vf)
                per.append(frozenset((t[0], t[1], t[2] + t[3]) for t in ts if t[0] == ts[0][0])
                           if ts else None)
            if any(p is not None for p in per):
                same[(a.idx, b.idx)] = len(set(per)) == 1
                if any(t[2] for p in per if p for t in p):
                    with_phi.append((a.idx, b.idx))
    return {"same": same, "with_phi": with_phi}

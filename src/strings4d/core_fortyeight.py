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
def _fields_cached(key) -> tuple:
    model = c.Model(*key[:4], lattice=key[4])
    from strings4d.lie_weights import cartan_a, decompose
    comps = c.components(model)
    ranks = tuple(len(cp) for cp in comps)
    u1 = _u1_basis(model)
    d = c.diag_candidates(model, BL47)[0] if model.key() == P47.key() else None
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


def fields(model: c.Model = P47) -> tuple:
    return _fields_cached(model.key())


# ------------------------------------------------------------------ selection rules

def h_ok(fs, strong: bool = False) -> bool:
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
    return geometry_ok(fs) and h_ok(fs, strong=(rules == "R"))


def gauge_ok(weights) -> bool:
    return not any(sum(c_) for c_ in zip(*weights, strict=True))


# ------------------------------------------------------------------ the vacuum (R830)

def vev_fields(model: c.Model = P47) -> dict:
    return _vev_fields_cached(model.key())


@cache
def _vev_fields_cached(key) -> dict:
    """Phi = U3 (5, 5b) with weights x_i, Phibar = U3 (5b, 5) with weights -x_i, and the two
    copies (plane-1 classes o, n) of the FI singlet S0 (theta^3 weight -T/12)."""
    model = c.Model(*key[:4], lattice=key[4])
    d = diag47()
    fs = fields(model)
    xs = d.vevs
    phi = [f for f in fs if f.k == 0 and all(x in f.weights for x in xs)]
    phib = [f for f in fs if f.k == 0 and all(tuple(-t for t in x) in f.weights for x in xs)]
    T = anomalous_T(model)
    s0w = tuple(-t / 12 for t in T)
    s0 = [f for f in fs if f.weights == [s0w]]
    assert len(phi) == 1 and len(phib) == 1 and len(s0) == 2, (phi, phib, s0)
    return {"Phi": phi[0], "Phibar": phib[0], "S0": s0, "x": xs, "s0": s0w, "T": T}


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
    d = diag47()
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

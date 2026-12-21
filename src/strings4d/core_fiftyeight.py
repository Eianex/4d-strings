"""core-58: the literature coupling selection rules for Z6-II and the R-symmetry census (R930-).

Author: opus-5.5-high (2026-12-17). Note: notes/core-58.md. Only the primes 2 and 3.

What the literature says (read from the arXiv sources, equation labels as in the TeX):

* Kobayashi-Parameswaran-Ramos-Sanchez-Zavala, arXiv:1107.2137 (KPRZ), sec. 2.2: gauge
  invariance, the space-group rule (eq. SGSR), H-momentum conservation (eq. Hmomentum:
  sum_a q_sh^i - Nbar_R^i = 1 with Nbar_R^i >= 0 and sum_i Nbar_R^i = L - 3) and twist invariance
  (eq. twistinv / twistinvfin: N_L^i - Nbar_L^i - Nbar_R^i = 0 mod N^i) combine into R-charge
  conservation (eq. Rconservation): sum_a R_a^i = 1 mod N^i, R^i = q_sh^i - N_L^i + Nbar_L^i.
  Rules 4 (lattice automorphism, all twisted fields at one fixed point: mod 6 in the Z3 plane)
  and 5 (existence of holomorphic / anti-holomorphic instantons) are extra; they can be evaded
  by effective couplings from the Kahler potential, R-charge conservation cannot (sec. 3.4).
* Cabo Bizet-Kobayashi-Mayorga Pena-Parameswaran-Schmitz-Zavala, arXiv:1301.2322, sec. 3.3.1:
  R-charge conservation re-derived from instanton symmetries; for Z6-II (no Wilson lines) three
  independent laws mod 6, 3, 2, with a gamma-phase term 6 gamma in the plane-1 charge.
* Nilles-Ramos-Sanchez-Ratz-Vaudrevange, arXiv:1308.3435 (NRRV), eq. Reff: with Wilson lines,
  R^j = q_sh^j + Delta N^j - N^j gamma(g, theta^(j)), sum = -1 mod N^j (their sign convention),
  gamma(g, theta^(2)) = -k (n3 + n4) gamma(g, e3) (sec. 2.3.1), gamma(g, theta^(3)) =
  n5 gamma(g, e5) + n6 gamma(g, e6) (sec. 2.3.2), gamma(g, theta^(1)) = gamma(g, theta) -
  gamma(g, theta^(2)) - gamma(g, theta^(3)) (sec. 2.3.3); gamma(g, h) from the invariance
  condition eq. orbifoldinvariance. The gamma contributions cannot in general be separated off
  (end of sec. 2.3): a separate "sum of gamma = 0 mod 1" rule is not justified.

In the conventions of this repository (core_fortyseven: Phi_h + gamma == 0 with
R = q_sh + 1/2 - oscillators, sum R = 1 for an allowed cubic) this gives, per field,

    Rc^1 = R^1 - 6 gamma                    (gamma: the theta eigenphase of the repo; the
                                             plane-2 and plane-3 pieces cancel mod 1),
    Rc^2 = R^2 + 3 j gamma(e3)              (j the plane-2 fixed point, k = 1, 2, 4, 5),
    Rc^3 = R^3 - 2 (a5 gamma(e5) + a6 gamma(e6))   (odd k),

    gamma(e_t) = -(p_sh . W_t - V_g . W_t / 2) mod 1,

and the laws sum Rc^i = 1 mod (6, 3, 2). The signs are fixed by NRRV's consistency identity
(sum of (Rc^1 + 2 Rc^2 - 3 Rc^3) = 0 mod 6 follows from gauge + space group alone): it holds on
every gauge- and space-group-allowed monomial only with these signs (test_r931).

Rule levels used here:
* "lit"  (necessary, robust): Z6, space group (core_fortyeight.geometry_ok without the separate
  gamma sum), the three corrected R laws, H-momentum (Nbar_R^i = sum q_sh^i - 1 a non-negative
  integer, from the bosonic H-momenta without oscillators);
* "lit5": "lit" plus KPRZ Rule 5 (only removes terms).
Old rules (core_fortyeight.h_ok "H" and "R", core_twentyeight.h_rule) are superseded (R930):
"H" allows Delta_i = +-1, +-2 (violates twist invariance), "R" imposes Delta_i = 0 mod N_i on the
uncorrected charges plus the gamma sum (correct only where the gamma corrections vanish: plane 2
without a plane-2 Wilson line, as in P47).
"""

from __future__ import annotations

from collections import Counter
from fractions import Fraction
from functools import cache

import numpy as np

from strings4d import core_fiftyfive as c55
from strings4d import core_fiftyone as c51
from strings4d import core_fortyeight as c48
from strings4d import core_fortyseven as c47

Fr = Fraction
N_ORDER = (6, 3, 2)
TWIST3 = (Fr(1, 6), Fr(1, 3), Fr(-1, 2))
MODELS = ("P47", "P50a", "P50b")


# ------------------------------------------------------------------ charges per field

def q_boson(f) -> tuple:
    """Bosonic H-momentum without oscillators: untwisted U_j -> e_j, theta^k -> {k v}."""
    if f.k == 0:
        return tuple(Fr(int(i == f.plane - 1)) for i in range(3))
    return tuple((f.k * v) % 1 for v in TWIST3)


def gammas(model: c47.Model, f) -> tuple:
    """(gamma(g, e3), gamma(g, e5), gamma(g, e6)) of field f (NRRV eq. orbifoldinvariance with
    h a lattice translation: p_sh . W_t - V_g . W_t / 2 + gamma == 0 mod 1)."""
    cl = {tuple(c["label"]): c for c in model.classes(f.k)}[tuple(f.label)]
    out = []
    for wt in (model.W, model.W5, model.W6):
        g = {c47.frac(-(c47.dot(p, wt) - c47.dot(cl["Vg"], wt) / 2)) for p in f.weights}
        assert len(g) == 1, f.name()
        out.append(g.pop())
    return tuple(out)


def corrections(model: c47.Model, f, signs=(1, 1)) -> tuple:
    """The gamma-phase corrections (c1, c2, c3) added to the repo charges R of field f.
    signs = (s1, s2) only for the sign test (the literature signs are (1, 1))."""
    g3, g5, g6 = gammas(model, f)
    c1 = -6 * f.gamma * signs[0]
    c2 = 3 * f.label[0] * g3 * signs[1] if f.k in (1, 2, 4, 5) else Fr(0)
    c3 = -2 * (f.label[-2] * g5 + f.label[-1] * g6) if f.k % 2 else Fr(0)
    return (c1, c2, c3)


@cache
def charges(name: str, signs=(1, 1)) -> dict:
    """{field idx: (Rc1, Rc2, Rc3)} for model name (core_fiftyfive.ctx)."""
    cx = c55.ctx(name)
    out = {}
    for f in cx.fs:
        c = corrections(cx.model, f, signs)
        out[f.idx] = tuple(f.R[i] + c[i] for i in range(3))
    return out


# ------------------------------------------------------------------ the rules

def space_group_ok(fs) -> bool:
    """core_fortyeight.geometry_ok without the separate gamma-sum condition."""
    if sum(f.k for f in fs) % 6:
        return False
    if sum(f.k * f.label[0] for f in fs if f.k in (1, 2, 4, 5)) % 3:
        return False
    odd = [f for f in fs if f.k % 2]
    for pos in (-2, -1):
        if sum(f.label[pos] for f in odd) % 2:
            return False
    ks = {f.k for f in fs if f.k}
    if ks and not ks & {1, 5} and (ks <= {3} or ks <= {2, 4}):
        if sum(1 for f in fs if f.k and f.pclass == "n") == 1:
            return False
    return True


def r_laws_ok(fs, rc: dict) -> bool:
    """sum Rc^i = 1 mod (6, 3, 2) (KPRZ eq. Rconservation, NRRV eq. Reff)."""
    for i in range(3):
        s = sum((rc[f.idx][i] for f in fs), Fr(0)) - 1
        if s.denominator != 1 or s.numerator % N_ORDER[i]:
            return False
    return True


def nbar_r(fs) -> list | None:
    """KPRZ eq. Hmomentum: Nbar_R^i = sum q_sh^i - 1, integers >= 0 (else None)."""
    out = []
    for i in range(3):
        s = sum((q_boson(f)[i] for f in fs), Fr(0)) - 1
        if s.denominator != 1 or s < 0:
            return None
        out.append(int(s))
    return out


def rule5_ok(fs, nr: list) -> bool:
    """KPRZ sec. 3.3.1 / algorithm step 3 (per plane; untwisted fields count as kappa = 1 for
    the holomorphic and 0 for the anti-holomorphic test)."""
    for i in range(3):
        kap = [(f.k * TWIST3[i]) % 1 for f in fs]
        hol = 1 + sum(-1 + k for k in kap if k) < 0
        anti = 1 - sum(kap) < 0
        osc = [q_boson(f)[i] - f.R[i] for f in fs]    # net holomorphic - antiholomorphic
        nl = sum(max(o, 0) for o in osc)
        nlb = sum(max(-o, 0) for o in osc)
        if hol and anti:
            continue
        if hol and nl < nlb:
            return False
        if anti and nl > nlb + nr[i]:
            return False
        if not hol and not anti and nl != nlb + nr[i]:
            return False
    return True


def rule4_ok(fs, nr: list) -> bool:
    """KPRZ Rule 4 (algorithm steps 4-5, eq. Fdecomp): if every field twisted in plane 2 (or 3)
    sits at the same fixed point of that plane, N_L - Nbar_L - Nbar_R = 0 mod 6 there (Z3 and Z2
    twists on the A2 lattice, automorphism group Z6). Derived without Wilson lines (sensitivity
    check only: not a symmetry, KPRZ sec. 3.4)."""
    for i, pos, tw in ((1, (0,), (1, 2, 4, 5)), (2, (-2, -1), (1, 3, 5))):
        twf = [f for f in fs if f.k in tw]
        if not twf or len({tuple(f.label[p] for p in pos) for f in twf}) != 1:
            continue
        osc = sum(q_boson(f)[i] - f.R[i] for f in fs)
        if (osc - nr[i]) % 6:
            return False
    return True


def rules_ok_lit(fs, rc: dict, level: str = "lit") -> bool:
    """Literature rules for a term with fields fs (gauge invariance checked by the caller).
    level: 'lit' (necessary), 'lit5' (+ Rule 5), 'lit45' (+ Rules 4 and 5)."""
    if not space_group_ok(fs) or not r_laws_ok(fs, rc):
        return False
    nr = nbar_r(fs)
    if nr is None:
        return False
    if level in ("lit5", "lit45") and not rule5_ok(fs, nr):
        return False
    if level == "lit45" and not rule4_ok(fs, nr):
        return False
    return True


def rules_ok(fs, rc: dict, rules: str) -> bool:
    """One entry point: 'H', 'R' (old, core_fortyeight) or 'lit', 'lit5' (this module)."""
    if rules in ("H", "R"):
        return c48.rules_ok(fs, rules)
    return rules_ok_lit(fs, rc, rules)


# ------------------------------------------------------------------ census

def catalogue(name: str, dmax: int = 5, pmax: int = 3, rules: str = "lit") -> dict:
    """core_fiftyfive.catalogue with the given rules: singlet monomials M of degree 2..dmax with
    total weight 0, with the p in 0..pmax for which M (Phi Phibar)^p passes the rules."""
    cx = c55.ctx(name)
    rc = charges(name)
    var = cx.var
    phi, phib = cx.vf["Phi"], cx.vf["Phibar"]
    terms = []
    for dg, lst in c51.zero_weight_multisets(var, dmax).items():
        for t in lst:
            fs = [cx.byf[var[i][0]] for i in t]
            ps = [p for p in range(pmax + 1)
                  if dg + 2 * p >= 3 and rules_ok(fs + [phi] * p + [phib] * p, rc, rules)]
            if ps:
                terms.append((t, ps))
    return {"var": var, "terms": terms, "ctx": cx, "rules": rules}


def identity_census(name: str, dmax: int = 4, signs=(1, 1)) -> Counter:
    """NRRV consistency: over every gauge- (weight 0) and space-group-allowed singlet monomial,
    count whether sum (Rc^1 + 2 Rc^2 - 3 Rc^3) = 0 mod 6."""
    cx = c55.ctx(name)
    rc = charges(name, signs)
    out = Counter()
    for _, lst in c51.zero_weight_multisets(cx.var, dmax).items():
        for t in lst:
            fs = [cx.byf[cx.var[i][0]] for i in t]
            if not space_group_ok(fs):
                continue
            s = sum(rc[f.idx][0] + 2 * rc[f.idx][1] - 3 * rc[f.idx][2] for f in fs)
            out[s % 6 == 0] += 1
    return out


def r2_census(cat, corrected: bool = True) -> dict:
    """{(degree, sum of plane-2 charges)} over the catalogue terms (p = 0 part); corrected=True
    uses Rc^2, otherwise the repo's R^2 (core_fiftyfive.r2_census)."""
    cx, var = cat["ctx"], cat["var"]
    rc = charges(cx.name)
    out = Counter()
    for t, _ in cat["terms"]:
        fs = [cx.byf[var[i][0]] for i in t]
        s = sum(((rc[f.idx][1] if corrected else f.R[1]) for f in fs), Fr(0))
        out[(len(t), str(s))] += 1
    return dict(sorted(out.items()))


def r_symmetry(cat, p0_only: bool = True) -> dict:
    """core_fiftyfive.r_symmetry_by_degree: {dmax: residual of N r = 1}; < 1e-9 means an exact
    (accidental) continuous R-symmetry of the truncated singlet superpotential."""
    return c55.r_symmetry_by_degree(cat, p0_only)


def r_charge_solution(cat, dmax: int | None = None) -> np.ndarray | None:
    """An explicit R-charge vector r (N r = 1 on all p = 0 terms up to dmax) or None."""
    var = cat["var"]
    rows = [t for t, ps in cat["terms"] if 0 in ps and (dmax is None or len(t) <= dmax)]
    if not rows:
        return None
    N = np.zeros((len(rows), len(var)))
    for i, t in enumerate(rows):
        for v in t:
            N[i, v] += 1
    r, *_ = np.linalg.lstsq(N, np.ones(len(rows)), rcond=None)
    return r if float(np.abs(N @ r - 1).max()) < 1e-9 else None


def compare(name: str, dmax: int = 5, pmax: int = 3) -> dict:
    """Term counts by degree under H, R, lit, lit5, the inclusions between the sets, and the
    R-symmetry residuals: the R930/R932 summary for one model."""
    cats = {r: catalogue(name, dmax, pmax, r) for r in ("H", "R", "lit", "lit5")}
    sets = {r: {t for t, _ in c["terms"]} for r, c in cats.items()}
    out = {"by_degree": {r: dict(sorted(Counter(len(t) for t in s).items()))
                         for r, s in sets.items()},
           "lit_minus_H": len(sets["lit"] - sets["H"]),
           "H_minus_lit": len(sets["H"] - sets["lit"]),
           "lit_minus_R": len(sets["lit"] - sets["R"]),
           "R_minus_lit": len(sets["R"] - sets["lit"]),
           "lit5_in_lit": sets["lit5"] <= sets["lit"],
           "r_symmetry": {r: {d: (v < 1e-9) for d, v in r_symmetry(c).items()}
                          for r, c in cats.items()},
           "r2_lit": r2_census(cats["lit"])}
    return out


def r2_constant(name: str, dmax: int = 5, rules: str = "lit") -> bool:
    """True iff every catalogue term (p = 0 or not) has corrected plane-2 sum exactly 1: then
    Rc^2 itself is an exact continuous R-charge of the truncated singlet superpotential."""
    cat = catalogue(name, dmax, 3, rules)
    return set(r2_census(cat).keys()) <= {(d, "1") for d in range(2, dmax + 1)}


# ------------------------------------------------------------------ old code under the new rules

class use_rules:
    """Context manager: inside it, core_fortyeight.rules_ok (used by core_fortyeight,
    core_fiftyone and core_fiftyfive) applies the literature rules of model `name` whatever
    rules string it receives. Used to re-run core-55 checks (mass orders) under R930."""

    def __init__(self, name: str, level: str = "lit"):
        self.rc = charges(name)
        self.level = level
        self._old = None

    def __enter__(self):
        self._old = c48.rules_ok
        rc, level = self.rc, self.level
        c48.rules_ok = lambda fs, rules="H": rules_ok_lit(fs, rc, level)
        c55._mono_table.cache_clear()
        return self

    def __exit__(self, *exc):
        c48.rules_ok = self._old
        c55._mono_table.cache_clear()
        return False


def minimal_vacuum_orders(name: str, rules: str = "lit") -> dict:
    """R901 under the given rules: structural ranks of the 5 - 5b doublet (D) and 10 - 10b (Q)
    mass matrices in the minimal vacuum (S0 + Phi, Phibar; up to 4 S0, p <= 2)."""
    cx = c55.ctx(name)
    vev = [f.idx for f in cx.vf["S0"]]
    if rules in ("H", "R"):
        po = c55.pair_orders(cx, vev, dmax=4, pmax=2)
    else:
        with use_rules(name, rules):
            po = c55.pair_orders(cx, vev, dmax=4, pmax=2)
    return {k: {"shape": tuple(int(x) for x in v["shape"]), "ranks": v["ranks"]}
            for k, v in po.items()}

"""core-60: the E8 x E8 Z6-II k_Y = 5/3 point under the literature selection rules (R950-).

Author: opus-5.5-high (2026-12-17). Note: notes/core-60.md. Only the primes 2 and 3.

core-58 (R930) replaced the repository's H-momentum rule ("H", core_twentyeight.h_rule) by the
literature rule (arXiv:1107.2137, 1301.2322, 1308.3435): R-charge conservation mod (6, 3, 2) per
plane with gamma-phase / Wilson-line corrections, plus H-momentum (Nbar_R^i >= 0), the space-group
rule and gauge invariance. core-59 rechecked P47. Here: the E8 x E8 point D4 + E7 + E8 with colour
and su(2)_L inside su(6)_1 (k_Y = 5/3; core-30, core-35, core-40), whose couplings (R671-R673,
R751-R755) used "H".

The data of that point (tests/data/core35_tri.json) is the chi-free lattice spectrum: sector k and
untwisted plane j of every weight state, no fixed-point labels, no oscillator numbers, no gamma
phases. So the corrected R charges cannot be computed. What is known exactly per field: its
uncorrected charge differs from the bosonic H-momentum r_B (core_twentyeight.r_b) by an integer,
and the gamma / oscillator corrections are integers that exist only in the planes where the field
is twisted (plane 1: k != 0; plane 2: k in {1, 2, 4, 5}; plane 3: k odd; core_fiftyeight
.corrections). Hence, with Delta_i = sum_fields r_B^i - 1:

* "hmom": Z6 + H-momentum, Delta_i a non-negative integer (KPRZ eq. Hmomentum). Necessary for
  any orbifold, whatever its R symmetries;
* "litp" (lit-plus): hmom + Delta_i = 0 mod N_i (N = (6, 3, 2)) in every plane in which no field
  of the term is twisted (there the R charge is r_B exactly, no correction). It contains every
  term the literature rule allows (it drops the space-group rule and the R laws of the planes with
  unknown corrections), so a degree computed with litp is a LOWER bound on the literature degree,
  and absence under litp is absence under the literature rule;
* "lit0": hmom + Delta_i = 0 mod N_i in every plane: the literature rule if every gamma and
  oscillator correction vanished (a reference instance, not a bound).

Inclusions (exact, on terms of sectors 0..4): H subset litp subset hmom ("H" forces Delta_i >= 0
through sum |Delta_i| <= n - 3 = sum Delta_i, and Delta_i = 0 in planes with < 3 twisted fields),
R subset lit0 subset litp. Cubics: all five rules coincide (Delta = 0); untwisted cubics also pass
every corrected R law (no corrections), so untwisted cubics are literature-exact.

Caveat: this point is a lattice (asymmetric) orbifold (R550 assumed "no per-plane discrete R
symmetry"); the literature R laws were derived for symmetric orbifolds with Wilson lines. Their
necessary core holds here: H-momentum (right-moving superconformal structure) and, in a plane where
no field is twisted, exact conservation (free right-moving bosons, p_R = 0 for massless states:
Delta_i = 0, which implies the litp condition). Anything else can only remove terms. So
"hmom" and "litp" are valid supersets whatever the extra rules of the point are.

Monotonicity used throughout: if A subset B, "no term" statements proven with B hold for A and
"a term exists" statements proven with A hold for B. The literature set lit satisfies
lit subset litp; it is NOT comparable with H.
"""

from __future__ import annotations

import contextlib
from fractions import Fraction

import numpy as np

from strings4d import core_forty as c40
from strings4d import core_thirtyfive as c35
from strings4d import core_twentyeight as c28

F = Fraction
N_ORDER = (6, 3, 2)
RULES = ("H", "R", "hmom", "litp", "lit0")


def deltas(rbs) -> list | None:
    """Delta_i = sum r_B^i - 1 as integers, or None if not integral."""
    out = []
    for i in range(3):
        s = sum((F(r[i]) for r in rbs), F(0)) - 1
        if s.denominator != 1:
            return None
        out.append(int(s))
    return out


def twisted_any(ks) -> tuple:
    """Per plane: is any field of the term twisted there?"""
    return tuple(any(c28.twisted_planes(k)[i] for k in ks) for i in range(3))


def rule_ok(ks, rbs, rule: str) -> bool:
    """One selection rule (Z6 included) for a term with sectors ks and H-momenta rbs."""
    if sum(ks) % 6:
        return False
    if rule in ("H", "R"):
        if len(ks) == 3:
            return [sum(r[i] for r in rbs) for i in range(3)] == [1, 1, 1]
        return _ORIG_H_RULE(ks, rbs, strong=(rule == "R"))
    d = deltas(rbs)
    if d is None or min(d) < 0:
        return False
    if rule == "hmom":
        return True
    if rule == "lit0":
        return all(d[i] % N_ORDER[i] == 0 for i in range(3))
    if rule == "litp":
        tw = twisted_any(ks)
        return all(tw[i] or d[i] % N_ORDER[i] == 0 for i in range(3))
    raise ValueError(rule)


_ORIG_H_RULE = c28.h_rule


@contextlib.contextmanager
def use_rule(rule: str):
    """Inside: core_twentyeight.h_rule (called by core_thirtyfive.lowest for n >= 4, and so by
    core_forty's tables) applies `rule`. 'H' / 'R' leave the old code as it was."""
    old = c28.h_rule
    if rule not in ("H", "R"):
        c28.h_rule = lambda ks, rbs, strong=False: rule_ok(ks, rbs, rule)
    try:
        yield
    finally:
        c28.h_rule = old


def tables(states, fl, vev, rule: str, down: bool = True) -> dict:
    """core_forty.build_tables under `rule` ('H' or 'R' -> rules H / R; others -> use_rule)."""
    if rule in ("H", "R"):
        return c40.build_tables(states, fl, vev, rules=rule, down=down)
    with use_rule(rule):
        return c40.build_tables(states, fl, vev, rules="H", down=down)


def inclusion_census(states, nmax: int = 6) -> dict:
    """Exact check of H subset litp subset hmom and R subset lit0 subset litp on every multiset
    of (sector, plane) keys of size 3..nmax that occurs in the spectrum (gauge not imposed: the
    rules only see keys). Returns the counts per rule and the violations (should be empty)."""
    import itertools

    keys = sorted({st[2] for st in states})
    out = {r: 0 for r in RULES}
    bad = []
    for n in range(3, nmax + 1):
        for combo in itertools.combinations_with_replacement(keys, n):
            ks = [k for k, _ in combo]
            rbs = [c28.r_b(k, j) for k, j in combo]
            ok = {r: rule_ok(ks, rbs, r) for r in RULES}
            for r, v in ok.items():
                out[r] += v
            if (ok["H"] and not ok["litp"]) or (ok["litp"] and not ok["hmom"]) \
                    or (ok["R"] and not ok["lit0"]) or (ok["lit0"] and not ok["litp"]):
                bad.append(combo)
    return {"counts": out, "violations": bad}


def compare_tables(a: dict, b: dict) -> dict:
    """Entry-by-entry comparison of two degree-table dicts (same shapes): entries where b is
    lower than a (None = absent counts as infinity), where b is higher, and equal ones."""
    lower, higher, same = [], [], 0
    for name in a:
        if name not in b:
            continue
        x, y = np.array(a[name], dtype=object), np.array(b[name], dtype=object)
        for ix in np.ndindex(x.shape):
            u = 99 if x[ix] is None else x[ix]
            v = 99 if y[ix] is None else y[ix]
            if v < u:
                lower.append((name, ix, x[ix], y[ix]))
            elif v > u:
                higher.append((name, ix, x[ix], y[ix]))
            else:
                same += 1
    return {"lower": lower, "higher": higher, "same": same}


def untwisted_term(states, fixed_idx, rule: str = "litp", vev_idx=None) -> bool:
    """Is there a degree-3 term fixed_idx (2 states) x phi with phi an untwisted singlet among
    vev_idx (weights summing to zero, Z6, H-momentum exact)? Such a term is literature-exact."""
    n = len(states[0][0])
    tgt = tuple(-sum(states[t][0][i] for t in fixed_idx) for i in range(n))
    pool = vev_idx if vev_idx is not None else [k for k, s in enumerate(states) if s[4]]
    for p in pool:
        if states[p][2][0] != 0 or states[p][0] != tgt:
            continue
        keys = [states[t][2] for t in (*fixed_idx, p)]
        if all(k == 0 for k, _ in keys) and c35.cubic_rules(keys):
            return True
    return False


# ------------------------------------------------------------------ textures under each rule

def texture_medians(tab: dict, cub: dict, eps_list=(0.3, 0.1, 0.03), seeds: int = 60,
                    split: bool = False) -> dict:
    """core_forty.light_textures medians over `seeds` seeds for one table set: m_c/m_t, m_u/m_t,
    m_s/m_b, m_d/m_b, |V_us|, |V_cb| per eps (the R753/R754 tropical model)."""
    out = {}
    for eps in eps_list:
        rs = [c40.light_textures(tab, cub, eps, seed=s, split=split) for s in range(seeds)]
        up = np.array([r["up"] for r in rs])
        dn = np.array([r["down"] for r in rs])
        ck = np.array([r["ckm"] for r in rs])
        out[eps] = {"mc_mt": float(np.median(up[:, 1] / up[:, 0])),
                    "mu_mt": float(np.median(up[:, 2] / up[:, 0])),
                    "ms_mb": float(np.median(dn[:, 1] / dn[:, 0])),
                    "md_mb": float(np.median(dn[:, 2] / dn[:, 0])),
                    "Vus": float(np.median(ck[:, 0, 1])), "Vcb": float(np.median(ck[:, 1, 2]))}
    return out


# ------------------------------------------------------------------ P50a / P50b cubics (R855)

def p50_cubics(name: str) -> dict:
    """Renormalisable up (10b 10b 5b) and down (10b 5 5) field triples of P47, P50a or P50b under
    the old rule 'H' and the literature rule 'lit' (core_fiftyeight.use_rules), with their
    sector patterns."""
    from collections import Counter

    from strings4d import core_fiftyeight as c58
    from strings4d import core_fiftyfive as c55
    from strings4d import core_fortyeight as c48

    mdl, d = c55.model_of(name)
    cx = c55.ctx(name)
    out = {}
    for rule in ("H", "lit"):
        cm = contextlib.nullcontext() if rule == "H" else c58.use_rules(name, "lit")
        with cm:
            up = c48.cubic_couplings(("10b", "10b", "5b"), model=mdl, d=d)
            dn = c48.cubic_couplings(("10b", "5", "5"), model=mdl, d=d)
        out[rule] = {
            "up": sorted(t[1:] for t in up), "down": sorted(t[1:] for t in dn),
            "up_sectors": dict(Counter(" ".join(sorted(cx.byf[i].sector for i in t[1:]))
                                       for t in up)),
            "down_sectors": dict(Counter(" ".join(sorted(cx.byf[i].sector for i in t[1:]))
                                         for t in dn))}
    return out


# ------------------------------------------------------------------ certain (untwisted) masses

def untwisted_mass_table(states, bars: list, unbars: list) -> list:
    """1 where bar_i unbar_j has a degree-3 mass term with an untwisted singlet and all three
    fields untwisted (literature-exact presence), else None."""
    return [[1 if any(untwisted_term(states, [a, b]) for a in br["idx"] for b in ub["idx"])
             else None for ub in unbars] for br in bars]


def e7_vacua_flat(dmax: int = 8) -> dict:
    """R551/R553 vacua of the E7 point (core_twentyeight): F-term sources up to degree dmax under
    every rule (empty list = F-flat by absence)."""
    vac = {"R551": [3, 9, 35, 305, 309, 329], "VAC3": list(c28.VAC3)}
    out = {}
    for name, v in vac.items():
        for r in ("H", "hmom", "litp", "lit0"):
            if r == "H":
                out[(name, r)] = c28.f_sources(v, dmax, "H")
            else:
                with use_rule(r):
                    out[(name, r)] = c28.f_sources(v, dmax, "H")
    return out

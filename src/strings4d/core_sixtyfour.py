"""core-64 (R990-R998): audit of the filters used in our scans; honest versions; re-runs.

Author: opus-5.5-high (2026-12-17), task #130. Note: notes/core-64.md. Only the primes 2 and 3.

Owner direction (2026-12-17): a model that contains our universe exactly (three SM families with
their charges, the SM forces) plus anything extra (more families, extra states, hidden forces,
dark-matter candidates) is as valid as one without extras. Only experimentally established facts
may reject a model.

What this module does.

1. `FILTERS`: the catalogue of the filters used in our scans and verdicts, each with the registry
   IDs and code that use it, its class ('experiment', 'consistency', 'assumption', 'framework':
   the project's own D = 4 hypothesis) and its honest replacement.
2. Honest k_Y (R991). The window 1.26 <= k_Y <= 1.7 assumed that nothing but the SM (1.26) or the
   MSSM (5/3) runs between M_Z and M_string. With light extra matter the value of k_Y that the
   measured couplings require moves. `ky_interval` gives, at one loop, the set of k_Y reachable by
   a menu of extra multiplets with masses between an experimental lower bound and M_string, the
   string relation alpha_a^-1 = k_a alpha_string^-1 (+ threshold <= delta) and a perturbative
   string coupling. It is a linear programme at fixed alpha_string.
3. Census re-run (R992). Every reading of the level-1 E8 x E8 census (core-32/39/45) that had no
   three-family search without the 1.7 cap gets one (scripts/core64_census.py); `census_verdict`
   classifies every reading by what really rejects it.
4. core-57 (R993-R995). `q_bound`: an upper bound on the net Q index under ANY hypercharge (any k_Y,
   hidden groups free to break), over every level-1 colour and su(2) placement: if it is < 3 the
   model cannot carry three chiral families whatever Y is. `flipped_search`: the 16 three-family
   SU(5) near misses of R924 tried with the flipped hypercharge Y = -Y5/5 + x (k_Y > 5/3), which
   core-57 never tested because only k_Y = 5/3 was in the window.
"""

from __future__ import annotations

import itertools
import json
import math
from collections import Counter
from fractions import Fraction
from pathlib import Path

import numpy as np

Fr = Fraction
ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "tests" / "data" / "core64.json"

# ------------------------------------------------------------------ 1. the filter catalogue

EXPERIMENT, CONSISTENCY, ASSUMPTION, FRAMEWORK = "experiment", "consistency", "assumption", \
    "framework"

FILTERS = [
    {"name": "k_Y window 1.26-1.7", "cls": ASSUMPTION,
     "ids": ["R371", "R580-R582", "R620", "R731", "R735", "R741", "R744", "R805", "R870",
             "R922"],
     "code": ["hypercharge_price.py", "core_thirtytwo.BUDGET", "core_thirtyeight.window_glue",
              "core_fortytwo", "core_fortythree.confined_scan(cap=1.7)",
              "scripts/core39_census.py UB"],
     "why": "the measured couplings fix k_Y only once the light spectrum between M_Z and "
            "M_string is fixed: 1.26 is pure SM, 5/3 is MSSM at 1 TeV",
     "honest": "k_Y must equal the value that the model's OWN light spectrum requires "
               "(ky_interval); a scan without a vacuum can only use the reachable interval"},
    {"name": "exactly 3 families (no other net-chiral SM state)", "cls": EXPERIMENT,
     "ids": ["R855", "R921", "R922", "R924"],
     "code": ["core_fiftyseven.family_number", "core_fifty (exactly_3_sm_families)"],
     "why": "a 4th chiral SM family gets its mass from the Higgs: excluded by the Higgs rates "
            "(arXiv:1204.1252, arXiv:1209.1101) and direct searches; light 4th neutrino "
            "excluded by the Z width (arXiv:hep-ex/0509008)",
     "honest": "net SM chiral index exactly 3; vector-like (net-zero) extras of any kind allowed"},
    {"name": "at least 3 families (five net indices >= 3)", "cls": EXPERIMENT,
     "ids": ["R620", "R741", "R744"], "code": ["core_thirty.floor"],
     "why": "three chiral families are observed", "honest": "unchanged"},
    {"name": "no chiral exotics", "cls": EXPERIMENT,
     "ids": ["R855", "R922", "R924"], "code": ["core_fiftyseven.family_number"],
     "why": "a state chiral under the SM can only get mass from electroweak breaking, so it is "
            "lighter than ~ 4 pi v / sqrt(N) and coloured or charged ones are excluded by the "
            "Higgs rates and LHC/LEP searches",
     "honest": "no net-chiral SM exotics; states chiral only under hidden groups are allowed"},
    {"name": "no free fractional charges", "cls": "mixed",
     "ids": ["R720", "R730", "R743", "R855", "R922"],
     "code": ["core_thirtynine.reading_audit", "core_fiftyseven.charge_quantised",
              "core_thirtyeight"],
     "why": "chiral fractional charges are light and stable (experiment excludes them); "
            "vector-like ones can be heavy; R720 only says SOME massless state is fractional",
     "honest": "no CHIRAL free fractional charge; vector-like fractional states allowed if heavy "
               "(collider bounds) and diluted or confined (cosmology)"},
    {"name": "R730 confined window", "cls": ASSUMPTION,
     "ids": ["R730", "R731", "R734", "R780-R784"],
     "code": ["core_thirtyeight", "core_fortythree.confined_scan"],
     "why": "R730 itself is a theorem (consistency); restricting it to k_Y in [1.26, 1.7] "
            "inherits the window assumption",
     "honest": "the ladder k_Y = k_min(h_c) + 4m at any k_Y the light spectrum allows"},
    {"name": "unification at M_string with SM/MSSM content only", "cls": ASSUMPTION,
     "ids": ["R371", "R402", "R870", "R891-R894", "R906", "R925"],
     "code": ["ky_running", "gauge_running", "nosusy_unif"],
     "why": "the heterotic relation alpha_a k_a = g_string^2 is consistency; the content of the "
            "running is an assumption",
     "honest": "fit with the model's own light states (masses above collider bounds)"},
    {"name": "proton decay (X/Y mass)", "cls": EXPERIMENT, "ids": ["R893", "R894"],
     "code": ["string_thresholds"],
     "why": "tau(p -> e+ pi0) > 2.4e34 yr (arXiv:2010.16098)", "honest": "unchanged"},
    {"name": "level 1 colour and su(2) (k3 = k2 = 1)", "cls": ASSUMPTION,
     "ids": ["R620", "R741", "R920-R925", "R870"], "code": ["core_fiftyseven.sm_embeddings"],
     "why": "computational choice; level 2 (SU(5)_2 diagonal) was scanned separately (P47)",
     "honest": "any level allowed by c <= 22; k3 = k2 is the tree-level string relation, broken "
               "only by thresholds and light extras"},
    {"name": "SU(5)-type Y only (k_Y = 5/3) in core-57", "cls": ASSUMPTION,
     "ids": ["R922", "R924"], "code": ["core_fiftyseven.SMEmbedding"],
     "why": "chosen because 5/3 was the only level-1 value in the window",
     "honest": "any Y commuting with SU(3) x SU(2), non-anomalous: flipped_search, q_bound"},
    {"name": "unbroken / unbreakable SU(5)", "cls": EXPERIMENT,
     "ids": ["R622", "R804", "R923", "R924"], "code": ["core_thirtytwo.gut_obstruction"],
     "why": "massless X/Y bosons and proton decay are excluded",
     "honest": "stands for the SU(5) hypercharge; breaking with another Y (flipped, k_Y > 5/3) "
               "is a separate question (R622 computed its price; R995 tests flipped)"},
    {"name": "anomalous hypercharge (Y.T != 0)", "cls": EXPERIMENT,
     "ids": ["R922"], "code": ["core_fiftyseven.anomalous_T"],
     "why": "a Y mixed with the anomalous U(1) gets a Stueckelberg mass: the photon would be "
            "massive", "honest": "unchanged"},
    {"name": "modular invariance, anomaly freedom, level matching", "cls": CONSISTENCY,
     "ids": ["R800", "R801", "R850", "R920", "R921"],
     "code": ["core_fortyseven.Model.modular", "core_fiftyseven.fast_modular"],
     "why": "string consistency", "honest": "unchanged"},
    {"name": "6A frame at every fixed point", "cls": FRAMEWORK,
     "ids": ["R910-R915", "R920-R925"], "code": ["core_fiftyseven.frame_ok"],
     "why": "the project's D = 4 mechanism (R134): not phenomenology",
     "honest": "keep as the definition of the D = 4 programme; models that fail it are valid "
               "string vacua outside that programme"},
    {"name": "energy bound and P1", "cls": FRAMEWORK, "ids": ["R911", "R914", "R920", "R924"],
     "code": ["core_fiftyseven.energy_ok", "core_fiftyseven.p1_points"],
     "why": "necessary conditions for the 6A form and the 1/6 vacuum of the D = 4 chain",
     "honest": "same as the 6A frame"},
    {"name": "no spacetime SUSY required", "cls": ASSUMPTION, "ids": ["R371", "R906"],
     "code": ["nosusy_unif"], "why": "owner decision; both cases are computed",
     "honest": "both kept"},
    {"name": "top Yukawa renormalisable / no fine tuning", "cls": ASSUMPTION,
     "ids": ["R855", "R894", "R905", "R930-R936"], "code": ["core_fiftyeight"],
     "why": "naturalness", "honest": "record the tuning, do not reject"},
]


def filter_classes() -> Counter:
    return Counter(f["cls"] for f in FILTERS)


# ------------------------------------------------------------------ 2. honest k_Y (R991)

M_Z = 91.1876
ALPHA_EM_INV = 127.951          # MS-bar, M_Z (PDG 2024)
SIN2 = 0.23121
ALPHA_S = 0.1180
KAPLUNOVSKY = 5.27e17           # M_string = g_string * 5.27e17 GeV (arXiv:hep-th/9205070)
# alpha_a^-1(M_Z) with the UNNORMALISED hypercharge (Q = T3 + Y): a = Y, 2, 3
ALPHA_INV_MZ = (ALPHA_EM_INV * (1 - SIN2), ALPHA_EM_INV * SIN2, 1 / ALPHA_S)
B_SM = (41 / 6, -19 / 6, -7.0)  # d alpha^-1 / d ln mu = -b / 2 pi
B_MSSM = (11.0, 1.0, -3.0)


def _db(d3: int, d2: int, y: Fraction, kind: str) -> tuple:
    """(Delta b_Y, Delta b_2, Delta b_3) of one extra multiplet. kind: 'vl' = vector-like pair
    of Weyl fermions R + Rbar; 'weyl' = one Weyl fermion in a real representation (y = 0);
    'chiral_pair' = a pair of chiral superfields R + Rbar (SUSY)."""
    t2 = {1: 0, 2: 0.5, 3: 2.0}[d2] * d3
    t3 = {1: 0, 3: 0.5, 8: 3.0}[d3] * d2
    ty = float(y) ** 2 * d3 * d2
    f = {"vl": 4 / 3, "weyl": 2 / 3, "chiral_pair": 2.0}[kind]
    return (f * ty, f * t2, f * t3)


# menu entries: name -> (d3, d2, y, kind)
MENU_VL = {"Q": (3, 2, Fr(1, 6), "vl"), "U": (3, 1, Fr(2, 3), "vl"), "D": (3, 1, Fr(-1, 3), "vl"),
           "L": (1, 2, Fr(-1, 2), "vl"), "E": (1, 1, Fr(1), "vl")}
MENU_ADJ = {"octet": (8, 1, Fr(0), "weyl"), "triplet": (1, 3, Fr(0), "weyl")}
MENU_SUSY = {k: (a, b, y, "chiral_pair") for k, (a, b, y, _) in MENU_VL.items()}


def ky_interval(menu: dict, counts: dict | int = 3, susy: bool = False, m_min: float = 2.0e3,
                m_susy: float = 2.0e3, delta: float = 1.0, alpha_max: float = 0.25,
                grid: int = 200, k_low: float = 1.0) -> tuple | None:
    """(k_min, k_max) of the hypercharge normalisation k_Y that the measured couplings allow at
    one loop when the extra multiplets of `menu` (at most counts[name] copies each, every copy
    with its own mass in [m_min, M_string]) are added to the SM (or MSSM above m_susy).

    alpha_a^-1(M_Z) = k_a A + b_a L + sum_i Db_a,i l_i + d_a,   k_2 = k_3 = 1,
    A = alpha_string^-1 >= 1 / alpha_max, M_string = 5.27e17 g_string, l_i = ln(M_str/M_i)/2 pi,
    |d_a| <= delta (string thresholds and two-loop terms, in alpha^-1 units), k_Y >= k_low
    (k_low = 1: below it no level-1 construction of the project has three families, R721 7/6).
    At fixed A this is a linear programme in (sum of l over the copies of each entry, d_a);
    k_Y = (alpha_Y^-1 - b_Y L - sum Db_Y l - d_Y) / A. Union over a grid of A. None if empty."""
    from scipy.optimize import linprog

    names = sorted(menu)
    cnt = {k: (counts if isinstance(counts, int) else counts.get(k, 0)) for k in names}
    db = np.array([_db(*menu[k]) for k in names]).reshape(len(names), 3)
    lo, hi = math.inf, -math.inf
    for a_inv in np.linspace(1 / alpha_max, 80.0, grid):
        ms = KAPLUNOVSKY * math.sqrt(4 * math.pi / a_inv)
        if susy:
            lsm = math.log(m_susy / M_Z) / (2 * math.pi)
            lss = math.log(ms / m_susy) / (2 * math.pi)
            rhs = [ALPHA_INV_MZ[i] - B_SM[i] * lsm - B_MSSM[i] * lss for i in range(3)]
            lmax = math.log(ms / max(m_min, m_susy)) / (2 * math.pi)
        else:
            ll = math.log(ms / M_Z) / (2 * math.pi)
            rhs = [ALPHA_INV_MZ[i] - B_SM[i] * ll for i in range(3)]
            lmax = math.log(ms / m_min) / (2 * math.pi)
        if lmax <= 0:
            continue
        n = len(names)
        # variables: X_0..X_{n-1}, d_Y, d_2, d_3
        a_eq = np.zeros((2, n + 3))
        b_eq = np.zeros(2)
        for row, a in ((0, 1), (1, 2)):
            a_eq[row, :n] = db[:, a] if n else []
            a_eq[row, n + a] = 1.0
            b_eq[row] = rhs[a] - a_inv
        bounds = [(0, cnt[k] * lmax) for k in names] + [(-delta, delta)] * 3
        c = np.zeros(n + 3)
        c[:n] = db[:, 0] if n else []
        c[n] = 1.0
        # alpha_Y^-1(M_string) = k_Y A >= k_low A (no U(1) Landau pole; k_Y >= k_low)
        a_ub = c.reshape(1, -1)
        b_ub = np.array([rhs[0] - k_low * a_inv])
        vals = []
        for sgn in (1, -1):
            r = linprog(sgn * c, A_ub=a_ub, b_ub=b_ub, A_eq=a_eq, b_eq=b_eq, bounds=bounds,
                        method="highs")
            if r.status == 0:
                vals.append(sgn * r.fun)
        if len(vals) < 2:
            continue
        ks = [(rhs[0] - v) / a_inv for v in vals]
        lo, hi = min(lo, *ks), max(hi, *ks)
    return None if lo == math.inf else (lo, hi)


def ky_table() -> dict:
    """The honest k_Y intervals of R991 (one loop, delta = 1, alpha_string <= 1/4)."""
    rows = {
        "SM only": ({}, 0, False),
        "MSSM (2 TeV)": ({}, 0, True),
        "SM + vector-like Q,U,D,L,E (<= 3 each, >= 2 TeV)": (MENU_VL, 3, False),
        "SM + octet and triplet Weyl (<= 3 each, >= 2 TeV)": (MENU_ADJ, 3, False),
        "SM + both (<= 3 each)": ({**MENU_VL, **MENU_ADJ}, 3, False),
        "MSSM + vector-like pairs (<= 3 each)": (MENU_SUSY, 3, True),
    }
    out = {}
    for name, (menu, n, susy) in rows.items():
        r = ky_interval(menu, n, susy=susy)
        out[name] = None if r is None else [round(r[0], 3), round(r[1], 3)]
    return out


def ky_fits(k_y: float, menu: dict, counts, susy: bool = False, **kw) -> bool:
    r = ky_interval(menu, counts, susy=susy, **kw)
    return r is not None and r[0] - 1e-9 <= k_y <= r[1] + 1e-9


def minimal_adjoint_content(k_y: float, susy: bool = False, n_max: int = 6) -> tuple | None:
    """Smallest (n_octet, n_triplet) of hypercharge-neutral Weyl adjoints (>= 2 TeV) that make
    k_Y fit (lexicographic in the total number)."""
    for tot in range(0, 2 * n_max + 1):
        for n8 in range(0, min(tot, n_max) + 1):
            n3 = tot - n8
            if n3 > n_max:
                continue
            if ky_fits(k_y, MENU_ADJ, {"octet": n8, "triplet": n3}, susy=susy, grid=120):
                return (n8, n3)
    return None


# ------------------------------------------------------------------ 3. census verdicts (R992)

def census_verdict(row: dict) -> str:
    """What rejects a census reading. row: {'uc': three-u^c price or None, 'floor': uncapped
    three-family floor (str), None (no three-family Y at any k_Y) or 'cap', 'audit': optional}.
    """
    if row.get("frame_invalid"):
        return "consistency: invalid orbifold frame"
    if row.get("uc_none") or row.get("floor") is None:
        return "experiment: no hypercharge gives three families (any k_Y)"
    if row["floor"] == "cap":
        return "open: search capped"
    if row.get("su5"):
        return ("experiment: unbroken SU(5) at 5/3; its breaking flats have chiral fractional "
                "charges")
    a = row.get("audit")
    if a is not None and a.get("chiral_fractional"):
        return "experiment at the floor: chiral fractional-charge exotics (higher Y untested)"
    if a is not None and not a.get("attained", True):
        return "experiment: floor not attained, exactly two families at the infimum"
    return "assumption only: k_Y outside the old window"


# ------------------------------------------------------------------ 4. core-57 (R993-R995)

def _c57():
    from strings4d import core_fiftyseven as c57
    from strings4d import core_fortyseven as c47
    return c57, c47


def _root(i, si, j, sj) -> tuple:
    r = [Fr(0)] * 16
    r[i] += si
    r[j] -= sj
    return tuple(r)


def placements(m) -> list:
    """Every level-1 colour su(3) (three unbroken roots s0e0 - s1e1, s1e1 - s2e2, s0e0 - s2e2)
    and su(2) (an unbroken root on two other coordinates), up to the overall sign: hidden groups
    are NOT required to commute with Y (they may be broken)."""
    c57, c47 = _c57()
    rset = set(c47.gauge_roots(m))
    a2 = []
    for c in itertools.combinations(range(16), 3):
        for perm in itertools.permutations(c):
            if perm[0] != c[0]:
                continue
            for s in itertools.product((1, -1), repeat=3):
                if s[0] != 1:
                    continue
                if all(_root(perm[i], s[i], perm[j], s[j]) in rset
                       for i, j in ((0, 1), (1, 2), (0, 2))):
                    a2.append((perm, s))
    seen, out = set(), []
    for (c3, s3) in a2:
        key3 = (frozenset(c3), frozenset(_root(c3[i], s3[i], c3[j], s3[j])
                                          for i, j in ((0, 1), (1, 2), (0, 2))))
        for i, j in itertools.combinations([k for k in range(16) if k not in c3], 2):
            for sj in (1, -1):
                if _root(i, 1, j, sj) not in rset:
                    continue
                key = (key3, (i, j, sj))
                if key in seen:
                    continue
                seen.add(key)
                out.append((tuple(c3) + (i, j), tuple(s3) + (1, sj)))
    return out


def q_bound(m, spec=None) -> int:
    """Upper bound, over all level-1 placements and ALL hypercharges, of |net Q index|: the
    number of (3, 2) multiplets left after cancelling exact conjugate pairs (3bar, 2) with
    opposite charge vector q (the weight projected orthogonally to colour and su(2); Y . p = Y . q
    for every Y commuting with colour and su(2)). Each (3, 2) or (3bar, 2) is counted by its
    highest weight; a spectrum with a larger colour or su(2) irrep raises an error (none at the
    massless level here). Vectorised over the placements."""
    c57, c47 = _c57()
    spec = spec if spec is not None else c47.spectrum(m)
    P = np.array([[float(x) for x in st["p"]] for st in spec])
    mu = np.array([st["mult"] for st in spec])
    best = 0
    for c, s in placements(m):
        a1 = P[:, c[0]] * s[0] - P[:, c[1]] * s[1]
        a2 = P[:, c[1]] * s[1] - P[:, c[2]] * s[2]
        w = P[:, c[3]] * s[3] - P[:, c[4]] * s[4]
        if a1.max() > 1.5 or a2.max() > 1.5 or w.max() > 1.5 or (a1 + a2).max() > 1.5:
            raise ValueError("colour or su(2) irrep beyond (3, 2): use decompose")
        q = P.copy()
        tc = (P[:, c[0]] * s[0] + P[:, c[1]] * s[1] + P[:, c[2]] * s[2]) / 3
        tw = (P[:, c[3]] * s[3] + P[:, c[4]] * s[4]) / 2
        for i in range(3):
            q[:, c[i]] = s[i] * tc
        for i in (3, 4):
            q[:, c[i]] = s[i] * tw
        hw3 = (np.abs(a1 - 1) < 1e-9) & (np.abs(a2) < 1e-9) & (np.abs(w - 1) < 1e-9)
        hw3b = (np.abs(a1) < 1e-9) & (np.abs(a2 - 1) < 1e-9) & (np.abs(w - 1) < 1e-9)
        n32: Counter = Counter()
        for i in np.nonzero(hw3)[0]:
            n32[tuple(np.round(q[i] * 60).astype(int))] += int(mu[i])
        for i in np.nonzero(hw3b)[0]:
            n32[tuple(np.round(-q[i] * 60).astype(int))] -= int(mu[i])
        pos = sum(v for v in n32.values() if v > 0)
        neg = -sum(v for v in n32.values() if v < 0)
        best = max(best, pos, neg)
    return best


def su5_multiplets(m, c, s, spec=None) -> Counter:
    """{(su(5) name, charge vector q): number}: SU(5) multiplets of all massless matter with
    q = projection of the weight orthogonal to the su(5) roots."""
    c57, c47 = _c57()
    from strings4d.lie_weights import decompose
    roots = [_root(c[i], s[i], c[i + 1], s[i + 1]) for i in range(4)]
    w: Counter = Counter()
    for st in (spec if spec is not None else c47.spectrum(m)):
        p = st["p"]
        lab = tuple(int(c47.dot(p, r)) for r in roots)
        t = sum(s[i] * p[c[i]] for i in range(5)) / 5
        q = tuple(t * s[c.index(j)] if j in c else p[j] for j in range(16))
        w[((lab,), (q,))] += st["mult"]
    names = {(0, 0, 0, 0): "1", (1, 0, 0, 0): "5", (0, 0, 0, 1): "5b", (0, 1, 0, 0): "10",
             (0, 0, 1, 0): "10b"}
    out: Counter = Counter()
    for ((lab,), (q,)), n in decompose(w, (4,)).items():
        out[(names.get(tuple(lab), str(lab)), q)] += n
    return out


def _solve(rows: list, vals: list, n: int):
    """Minimum-norm solution of rows . x = vals, found in floating point (lstsq), rounded to
    denominators <= 3600 and verified EXACTLY (None if inconsistent or not verified)."""
    if not rows:
        return [Fr(0)] * n
    a = np.array([[float(x) for x in r] for r in rows])
    b = np.array([float(v) for v in vals])
    x, *_ = np.linalg.lstsq(a, b, rcond=None)
    if np.abs(a @ x - b).max() > 1e-8:
        return None
    xf = [Fr(float(v)).limit_denominator(3600) for v in x]
    if any(sum(r[i] * xf[i] for i in range(n)) != v for r, v in zip(rows, vals, strict=True)):
        return None
    return xf


def flipped_search(m, c, s, keep_hidden: bool = True, max_e: int = 1) -> list:
    """Flipped SU(5) x U(1)_X on the level-1 SU(5) block (c, s): Y = -Y5/5 + x, x orthogonal to
    the su(5) roots, x.q(10) = 1/5 for the family 10 class (so the 10's (1,1) component has Y = 0
    and a 10 + 10bar vev breaks SU(5) x U(1) -> SM), x.q(5bar) = -3/5 for one 5bar class
    (u^c + L), x.q = 1 for up to `max_e` singlet classes (e^c), x.T = 0 (non-anomalous Y; Y5.T is
    computed), and, if keep_hidden, x orthogonal to every unbroken root outside SU(5) (the
    hidden group is kept; SU(7) roots that touch the su(5) coordinates are allowed to break).
    Returns the solutions found with their net SM content and k_Y."""
    c57, c47 = _c57()
    spec = c47.spectrum(m)
    mult = su5_multiplets(m, c, s, spec)
    T = c57.anomalous_T(m)
    y5 = [Fr(0)] * 16
    for i, v in zip(range(5), [Fr(-1, 3)] * 3 + [Fr(1, 2)] * 2, strict=True):
        y5[c[i]] += s[i] * v
    cs = set(c)
    base = []                                       # x is orthogonal to the su(5) roots
    for i in range(4):
        base.append(list(_root(c[i], s[i], c[i + 1], s[i + 1])))
    base_vals = [Fr(0)] * 4
    if keep_hidden:
        for r in c47.gauge_roots(m):
            if not any(r[j] for j in cs):
                base.append(list(r))
                base_vals.append(Fr(0))
    base.append(list(T))
    base_vals.append(-sum(-a / 5 * b for a, b in zip(y5, T, strict=True)))
    tens = Counter()
    for (nm, q), n in mult.items():
        if nm == "10":
            tens[q] += n
        elif nm == "10b":
            tens[tuple(-x for x in q)] -= n
    fives = Counter()
    for (nm, q), n in mult.items():
        if nm == "5b":
            fives[q] += n
        elif nm == "5":
            fives[tuple(-x for x in q)] -= n
    sing = sorted({q for (nm, q), n in mult.items() if nm == "1" and any(q)})
    out = []
    for q10, n10 in tens.items():
        if n10 < 3:
            continue
        for q5, n5 in fives.items():
            if n5 < 1:
                continue
            for k in range(0, max_e + 1):
                for es in itertools.combinations(sing, k):
                    rows = base + [list(q10), list(q5)] + [list(e) for e in es]
                    vals = base_vals + [Fr(1, 5), Fr(-3, 5)] + [Fr(1)] * k
                    x = _solve(rows, vals, 16)
                    if x is None:
                        continue
                    y = [-a / 5 + b for a, b in zip(y5, x, strict=True)]
                    res = _net_with_y(m, c, s, y, spec)
                    if res["min_index"] >= 3:
                        res.update({"q10": [str(v) for v in q10], "e_classes": k,
                                    "k_y": str(2 * sum(v * v for v in y)),
                                    "y": [str(v) for v in y]})
                        out.append(res)
                if out:
                    break
    return out


def _net_with_y(m, c, s, y, spec) -> dict:
    c57, _ = _c57()
    e = c57.SMEmbedding(c, s)
    e.y = tuple(y)
    idx = c57.net_index(_sm_counts(spec, e))
    fam = {k: idx.get(t, 0) for k, t in (("Q", ("3", 2, Fr(1, 6))), ("u", ("3b", 1, Fr(-2, 3))),
                                         ("d", ("3b", 1, Fr(1, 3))), ("L", ("1", 2, Fr(-1, 2))),
                                         ("e", ("1", 1, Fr(1))))}
    exotic = {f"{a},{b},{v}": n for (a, b, v), n in idx.items() if (a, b, v) not in c57.FAMILY}
    frac = {k: v for k, v in exotic.items() if _fractional(k)}
    return {"index": fam, "min_index": min(fam.values()), "exotic": exotic,
            "chiral_fractional": frac}


def _sm_counts(spec, e) -> Counter:
    from strings4d.lie_weights import decompose
    w: Counter = Counter()
    for st in spec:
        lab = e.labels(st["p"])
        y = sum(a * b for a, b in zip(st["p"], e.y, strict=True))
        w[(((lab[0], lab[1]), (lab[3],)), (y,))] += st["mult"]
    names3 = {(0, 0): "1", (1, 0): "3", (0, 1): "3b", (2, 0): "6", (0, 2): "6b", (1, 1): "8"}
    out: Counter = Counter()
    for ((cl, sl), (y,)), n in decompose(w, (2, 1)).items():
        out[(names3.get(tuple(cl), str(cl)), sl[0] + 1, y)] += n
    return out


def _fractional(key: str) -> bool:
    """Does the irrep 'colour,dim2,Y' violate SM charge quantisation Q + triality/3 in Z (with
    Q = T3 + Y, T3 = (dim2 - 1)/2; triality 1 for 3, 2 for 3bar and 6, 1 for 6bar, 0 for 1, 8)?
    Then its colour-singlet bound states carry fractional electric charge."""
    col, d2, y = key.split(",")
    tri = {"3": 1, "3b": 2, "6": 2, "6b": 1}.get(col, 0)
    return (Fr(y) + Fr(int(d2) - 1, 2) + Fr(tri, 3)).denominator != 1


# ------------------------------------------------------------------ data

def load() -> dict:
    return json.loads(DATA.read_text())


def general_point(m, c, s, spec=None):
    """core_thirty.Point of a Spin(32)/Z2 model (core_fortyseven) for the level-1 placement
    (c, s): orthonormal D16 coordinates, charge = p . y, k_Y = 2 y . y (metric 2 I), Tr Y = 0.
    The hypercharge is any Cartan direction commuting with colour and su(2)_L: hidden groups
    are free to break (core-39 convention)."""
    from strings4d import core_thirty as c30
    c57, c47 = _c57()
    spec = spec if spec is not None else c47.spectrum(m)
    e = c57.SMEmbedding(c, s)
    a, b, al = (list(r) for r in e.simple)
    ws, ok = [], []
    for st in spec:
        lab = e.labels(st["p"])
        for j in range(st["mult"]):      # a multiplet's weights share sector data and copy j
            ws.append((list(st["p"]), (lab[0], lab[1]), lab[3],
                       (st["k"], str(st["gamma"]), st["osc"], st["qs"], j)))
            ok.append(True)
    metric = [[Fr(2) if i == j else Fr(0) for j in range(16)] for i in range(16)]
    ta = c57.anomalous_T(m)
    pt = c30._reduce("c47", ws, metric, [a, b, al], ta, ok, True, {"states": len(ws)})
    return pt


_ARR: dict = {}


def _arrays(m, spec):
    """(weights, anomalous T, multiplicities) as float arrays, cached per spectrum."""
    key = id(spec)
    if key not in _ARR:
        P = np.array([[float(x) for x in st["p"]] for st in spec])
        mu = np.array([st["mult"] for st in spec], dtype=float)
        _ARR.clear()
        _ARR[key] = (P, mu @ P, mu)
    return _ARR[key]


_FP_K = np.random.default_rng(64).normal(size=(12, 5)) * np.array([1.0, 1.1, 0.9, 0.37, 0.013])


def placement_fingerprint(m, c, s, spec) -> tuple:
    """A Weyl-invariant fingerprint of a placement: the sorted multiset of (colour and su(2)
    Dynkin labels, |q|^2, q . T) over the massless weights (q: projection orthogonal to colour
    and su(2); T: anomalous direction). Placements related by the unbroken Weyl group have the
    same fingerprint; equal fingerprints are treated as one class (heuristic in the converse
    direction, as core_thirtytwo.problem_key). Implemented as 12 random symmetric functions
    sum_weights mult * cos(k . features) (fixed seed)."""
    P, T, mu = _arrays(m, spec)
    a1 = P[:, c[0]] * s[0] - P[:, c[1]] * s[1]
    a2 = P[:, c[1]] * s[1] - P[:, c[2]] * s[2]
    w = P[:, c[3]] * s[3] - P[:, c[4]] * s[4]
    q = P.copy()
    tc = (P[:, c[0]] * s[0] + P[:, c[1]] * s[1] + P[:, c[2]] * s[2]) / 3
    tw = (P[:, c[3]] * s[3] + P[:, c[4]] * s[4]) / 2
    for i in range(3):
        q[:, c[i]] = s[i] * tc
    for i in (3, 4):
        q[:, c[i]] = s[i] * tw
    rows = np.stack([a1, a2, w, (q * q).sum(1), q @ T], 1)
    feats = mu @ np.cos(rows @ _FP_K.T)            # symmetric functions of the weight multiset
    return tuple(np.round(feats, 6).tolist())


def audit_net(net: dict) -> dict:
    """Read a core_thirtynine.net_spectrum dict: SM indices, excess over 3 per SM type, net-chiral
    exotics and the subset with fractional electric charge (Q + triality/3 not integer)."""
    idx = {t: net.get(t, 0) - net.get(t + "*", 0) for t in ("Q", "u", "d", "L", "e")}
    exotic = {k: v for k, v in net.items() if k.rstrip("*") not in idx}
    frac = {}
    for k, v in exotic.items():
        hw, nl, y = k.rsplit(",", 2)
        p, q = (int(x) for x in hw.strip("()").split(","))
        tri = (p + 2 * q) % 3
        if (Fr(y) + Fr(int(nl), 2) + Fr(tri, 3)).denominator != 1:
            frac[k] = v
    return {"index": idx, "excess": {t: n - 3 for t, n in idx.items() if n > 3},
            "exotic": exotic, "chiral_fractional": frac,
            "clean": not exotic and all(n == 3 for n in idx.values())}


def _floor_timed(pt, max_nodes: int, seconds: int):
    import signal

    from strings4d import core_thirty as c30

    def _alarm(*_):
        raise TimeoutError

    if seconds:
        signal.signal(signal.SIGALRM, _alarm)
        signal.alarm(seconds)
    try:
        return c30.floor(pt, 3, max_nodes=max_nodes)
    finally:
        if seconds:
            signal.alarm(0)


def general_floor(m, max_nodes: int = 200_000, spec=None, seconds: int = 0) -> dict:
    """Exact three-family floor of k_Y (core_thirty.floor, no cap, both readings) over every
    class of level-1 placements (placement_fingerprint), with the net chiral content at the
    minimiser of the best one. Returns {'floor': str or None (no three-family Y at any k_Y in
    any finished search), 'placements', 'classes', 'capped', 'best': [c, s, reading],
    'audit': audit_net at the minimiser}."""
    from strings4d import core_thirty as c30
    from strings4d import core_thirtynine as c39
    c57, c47 = _c57()
    spec = spec if spec is not None else c47.spectrum(m)
    pl = placements(m)
    fps = {}
    for c, s in pl:
        fps.setdefault(placement_fingerprint(m, c, s, spec), (c, s))
    best, capped = None, 0
    for c, s in fps.values():
        base = general_point(m, c, s, spec)
        for rd, pt in (("direct", base), ("conj", c30.conjugate(base))):
            try:
                r = _floor_timed(pt, max_nodes, seconds)
            except (RuntimeError, TimeoutError):
                capped += 1
                continue
            if r.get("exact") is not None and (best is None or r["exact"] < best[0]):
                best = (r["exact"], [list(c), list(s), rd], c39.net_spectrum(pt, r["x"]),
                        r.get("attained"))
    out = {"floor": None if best is None else str(best[0]), "placements": len(pl),
           "classes": len(fps), "capped": capped}
    if best is not None:
        out.update({"best": best[1], "attained": best[3], "audit": audit_net(best[2])})
    return out

"""R092 and R093. Continues astra's #130 while astra is offline (owner, 2026-12-15).

R092: the hidden gauge groups of the non-6A completions IV^2 and IV^3 of R090. The standard
lift of a Weyl element is inner, and notes/niemeier-e6-z6ii.md §3b found the unique shift W
equivalent to element IV. Here the lift of IV^p is checked to be the shift pW (traces on V_L
for every power), so the hidden gauge algebra is read off from the roots with pW.alpha integral,
and cross-checked by the orbit count of the twisted picture.

R093: why the twisted norm-two shells of R090 are 1/2 (IV^2) or a third of the labels (IV^3) of
the R067 diagnostic. Per left momentum both counts are a right-moving table evaluated at one
Z6 phase j(p): the completion's table does not depend on the E6 centre class c of p, the R067
shell's does, and on c = 0 they differ by the factors -1/2, 1, 1/2, 1, -1/2 in the sectors
1..5. The completion's numbers do not depend on the hidden twist.
"""

import os
from collections import Counter, defaultdict
from functools import cache
from itertools import product

import numpy as np
import pytest
import sympy as sp

from strings4d.niemeier_completion import fixed_algebra_dimensions
from strings4d.niemeier_e6 import (
    LEFT_FORM,
    OMEGA1,
    GluedModelE6,
    a2_2_plane_in_component,
    element,
    even_orbit_signs_trivial,
    massless_untwisted_roots,
)
from strings4d.niemeier_e6_shift import _LF, _osc, equivalent_shifts, l_vectors, shift_trace
from test_left_untwisted_spectrum import weyl_orbit_e6
from test_orbit_index import LATTICE, METRIC
from test_orbit_twist import G, W, shifted_shell
from test_other_completions import ORDER_SIX, ORDER_THREE, glued, rows_for, untwisted_left_index
from test_power_completions import completed, power_model

SLOW = os.environ.get("STRINGS4D_SLOW") == "1"
E6_BLOCKS = [("E", 6, 6*c) for c in range(4)]
TYPES = {(1, 2): "A1", (2, 6): "A2", (3, 12): "A3", (4, 24): "D4", (5, 30): "A5", (6, 72): "E6"}


def lift_trace(g, k):
    """Tr_{V_L}(g_hat^k q^{L0}) to order q^2 for the standard lift g_hat of g (any matrix
    preserving L = N(E6^4) ∩ F^perp and fixing F), as niemeier_e6_shift.twisted_trace."""
    v, nrm = l_vectors()
    gk = np.linalg.matrix_power(g, k)
    ex = sorted(np.angle(np.linalg.eigvals(gk))/(2*np.pi),
                key=lambda x: abs(np.exp(2j*np.pi*x)-1))[2:]       # drop F
    fix = np.all(np.abs(v@gk-v) < 1e-9, axis=1)
    th = np.zeros(3, dtype=complex)
    for p, n in zip(v[fix], nrm[fix], strict=True):
        d, x = 1, p@g
        while np.max(np.abs(x-p)) > 1e-9:
            x, d = x@g, d+1
        sgn = -1 if d % 2 == 0 and round(p@np.linalg.matrix_power(g, d//2)@_LF@p) % 2 else 1
        th[int(round(n/2))] += sgn**(k//d)
    return np.convolve(th, _osc(ex))[:3]


def shift_factors(w, copy):
    """Simple factors (type) of the roots alpha of one copy, orthogonal to F, with w.alpha in Z."""
    m = GluedModelE6(*a2_2_plane_in_component(element("IV"), 0), element("IV"))
    roots = [np.array([float(x) for x in r]) for r, _ in massless_untwisted_roots(m)]
    rs = [r for r in roots if np.any(r[6*copy:6*copy+6])
          and abs(r@_LF@w-round(r@_LF@w)) < 1e-9]
    comps: list = []
    for v in rs:
        hit = [c for c in comps if any(abs(v@_LF@u) > 1e-9 for u in c)]
        comps = [c for c in comps if all(c is not h for h in hit)]
        comps.append([v]+[u for h in hit for u in h])
    return sorted(TYPES[np.linalg.matrix_rank(np.array(c)), len(c)] for c in comps)


def test_power_lift_is_the_shift_pw():
    """The standard lift of IV^p has the same V_L traces as the shift pW, p = 2, 3, all powers
    k = 1..5, to order q^2 (60 936 lattice vectors): IV^p is the left shift pW + h."""
    (w,) = equivalent_shifts()
    w = np.array([float(x) for x in w])
    g = np.array(element("IV").tolist(), dtype=float)
    for p in (2, 3):
        gp = np.linalg.matrix_power(g, p)
        for k in range(1, 6):
            assert np.allclose(lift_trace(gp, k), shift_trace(p*w, k), atol=1e-6)


def test_hidden_gauge_groups():
    """Hidden algebra per copy (copy 1 is the visible E6, broken by the visible shift only):
    IV   U(1)^4 | SU(2)^4 x U(1)^2 | SU(3)^3          (notes/niemeier-e6-z6ii.md, S3)
    IV^2 SU(2)^3 x U(1) | SO(8) x U(1)^2 | SU(3)^3
    IV^3 SU(2)^4 | SU(6) x SU(2) | E6
    Rank 4 + 6 + 6 = 16 in every case (inner automorphisms keep the rank). The dimensions agree
    with the twisted picture: w-fixed Cartan directions plus one state per root orbit."""
    (w,) = equivalent_shifts()
    w = np.array([float(x) for x in w])
    expected = {1: {0: [], 2: ["A1"]*4, 3: ["A2"]*3},
                2: {0: ["A1"]*3, 2: ["D4"], 3: ["A2"]*3},
                3: {0: ["A1"]*4, 2: ["A1", "A5"], 3: ["E6"]}}
    dims = {"A1": 3, "A2": 8, "D4": 28, "A5": 35, "E6": 78}
    rank = {"A1": 1, "A2": 2, "D4": 4, "A5": 5, "E6": 6}
    for p, groups in expected.items():
        m = GluedModelE6(*a2_2_plane_in_component(element("IV"), 0), element("IV")**p)
        assert even_orbit_signs_trivial(m)
        counted = fixed_algebra_dimensions(m.element, LEFT_FORM, m.ku, m.kw, E6_BLOCKS,
                                           massless_untwisted_roots(m))
        for copy, facs in groups.items():
            assert shift_factors(p*w, copy) == facs
            hidden_rank = 4 if copy == 0 else 6
            u1 = hidden_rank-sum(rank[f] for f in facs)
            assert sum(counted[copy]) == sum(dims[f] for f in facs)+u1
    # IV^p for p = 2, 3 has 1^6 3^6 and 1^8 2^8 shapes; their lifts still have order 3 and 2.
    assert all(abs(round(6*x) - 6*x) < 1e-9 for x in w)


# ------------------------------------------------------------------ R093: the factor 1/2

def diagnostic_phases(rep, s, half=-6, orientation=1):
    """Per left momentum p of the R067 diagnostic in sector s: [(c, glue, j)] with c the E6
    centre class (coset L + cW), glue in {0, 6} and j the Z6 phase that selects the right shell
    states; and the shell tables {(c, glue): {j: net 2 x helicity}} (test_orbit_index)."""
    shift = [int(v) for v in 2*sp.Matrix([rep])*LATTICE]
    center = [int(v) for v in 12*W*LATTICE]
    per, tables = defaultdict(list), {}
    for c, glue in product(range(3), (0, 6)):
        hel = Counter()
        for v, j in shifted_shell(s, half, 6, c*orientation):
            hel[j] += v[8]//6
        tables[c, glue] = {j: n for j, n in hel.items() if n}
        opts = [[n for n in range(-16, 17) if (n-s*u-c*r-glue) % 12 == 0]
                for u, r in zip(shift, center, strict=True)]
        for p in product(*opts):
            if sum(p[:6]) or sum(n*n for n in p)+p[-1]**2 != 288:
                continue
            ph = sum((2*n-s*u)*u for n, u in zip(p, shift, strict=True))
            ph += (2*p[-1]-s*shift[-1])*shift[-1]
            per[p].append((c, glue, ph//48 % 6))
    return per, tables


# The completion's right table R_s(j) per diagnostic sub-sector s (sector k = {s, 6 - s}).
COMPLETION_TABLE = {1: {0: 1}, 2: {0: 1, 3: -1}, 3: {2: -1, 4: 1}, 4: {0: -1, 3: 1},
                    5: {0: -1}}
# The R067 shell on the root coset c = 0 (both glue values).
SHELL_C0 = {1: {0: -2}, 2: {0: 1, 3: -1}, 3: {2: -2, 4: 2}, 4: {0: -1, 3: 1}, 5: {0: 2}}


def norm_two_part(labels, rep):
    rows = rows_for(rep)
    inv = (G*rows.T).inv()
    out = {}
    for key, n in labels.items():
        lam = sp.Matrix([key])*inv
        if (lam*G*lam.T)[0] == 2:
            out[key] = n
    return out


def check_factorisation(sectors, rep):
    """sectors: {k: {label: net}} of a completion with g^k trivial on the left for the given k.
    Asserts n(p) = sum_s R_s(j_s(p)) on every diagnostic label and no norm-two label beyond."""
    rows = rows_for(rep)
    full = rows*LATTICE
    for k, got in sectors.items():
        pred = Counter()
        for s in sorted({k, 6-k}):
            per, tables = diagnostic_phases(rep, s)
            assert tables[0, 0] == tables[0, 6] == SHELL_C0[s]
            for p, hits in per.items():
                assert len(hits) == 1          # one coset (c, glue) and one phase per momentum
                _, _, j = hits[0]
                pred[tuple(sp.Matrix([p])*METRIC*full.T/12)] += COMPLETION_TABLE[s].get(j, 0)
        assert norm_two_part(got, rep) == {key: n for key, n in pred.items() if n}


@cache
def model(p):
    return power_model(p)


@pytest.fixture(scope="module")
def untwisted_six():
    return untwisted_left_index(glued(None), ORDER_SIX)[0]


@pytest.fixture(scope="module")
def powers_six():
    return {p: completed(model(p), p, ORDER_SIX) for p in (2, 3)}


def test_shell_and_completion_tables():
    """The R067 shell tables: on c = 0 the completion table times -1/2, 1, 1/2, 1, -1/2; on
    c = 1, 2 the shell sits at phases where the completion table vanishes (the R067 symmetric
    example glues the left centre class to the right movers; a completion does not)."""
    factor = {1: sp.Rational(-1, 2), 2: 1, 3: sp.Rational(1, 2), 4: 1, 5: sp.Rational(-1, 2)}
    for s in range(1, 6):
        _, tables = diagnostic_phases(ORDER_SIX, s)
        assert {j: factor[s]*n for j, n in SHELL_C0[s].items()} == COMPLETION_TABLE[s]
        for c in (1, 2):
            assert all(COMPLETION_TABLE[s].get(j, 0) == 0 for j in tables[c, 0])
    # The total weights |R_s| are the right-moving ground-state counts: D_k = 1, 1, 2 fixed
    # points (det'(1 - theta^k)/|disc| = 12/12, 9/9, 16/4 for the left-untwisted completion).
    assert [sum(abs(n) for n in COMPLETION_TABLE[s].values()) for s in (1, 2, 3)] == [1, 2, 2]


def test_left_untwisted_completion_factorises(untwisted_six):
    """In the left-untwisted completion every sector is left-trivial: its norm-two part is
    sum_s R_s(j_s(p)) on the diagnostic momenta, with R independent of the centre class."""
    check_factorisation({k: untwisted_six[k] for k in (1, 2, 3)}, ORDER_SIX)


def test_hidden_twist_does_not_change_the_norm_two_part(untwisted_six, powers_six):
    """IV^2 (sector 3) and IV^3 (sector 2) have exactly the norm-two part of the left-untwisted
    completion: the hidden twist drops out where g^k is trivial on the left. Hence the 1/2 of
    R090 (IV^2) and the 54 of 162 labels (IV^3) are the R_3 and R_2 tables."""
    for p, k in ((2, 3), (3, 2)):
        _, two, _, _ = powers_six[p]
        assert two[k] == norm_two_part(untwisted_six[k], ORDER_SIX)
        check_factorisation({k: two[k]}, ORDER_SIX)


def test_iv3_hidden_e6_chirality(powers_six):
    """IV^3 leaves the copy-3 E6 unbroken (R092). For 000123 its states are 27-type only and
    count 27 - 27b = -4 (R091 convention, one representative per conjugate pair)."""
    _, b1, g1, _ = model(3)
    gi = g1.inv()
    w27 = weyl_orbit_e6(list(OMEGA1))
    total = powers_six[3][3]
    cnt = Counter()
    for q, n in total.items():
        lam = tuple((sp.Matrix([q])*gi*b1)[0, 18+j] for j in range(6))
        if lam in w27:
            cnt[27] += n
        elif tuple(-v for v in lam) in w27:
            cnt[-27] += n
        else:
            assert not any(lam)
    assert (cnt[27]-cnt[-27])/27 == -4


@pytest.mark.skipif(not SLOW, reason="slow; set STRINGS4D_SLOW=1")
def test_factorisation_order_three_coset():
    out = untwisted_left_index(glued(None), ORDER_THREE)[0]
    check_factorisation({k: out[k] for k in (1, 2, 3)}, ORDER_THREE)
    for p, k in ((2, 3), (3, 2)):
        two = completed(model(p), p, ORDER_THREE)[1]
        assert two[k] == norm_two_part(out[k], ORDER_THREE)

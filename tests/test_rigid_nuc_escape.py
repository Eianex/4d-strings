"""The nu^c-bar obstruction (B) in closed form, and why it does not depend on the stage structure.

opus-5.5-high (subagent), 2026-12-15; notes/rigid-nuc-escape.md. Notes/d4-rigidity.md 7.4, 7.7 and
7.8 found that every Pati-Salam-like hypercharge Y (k_Y = 8/3 or 5/3) stops at SU(4)_C x SU(2)_L
x ...: the Cartan D-terms of the stage-one unbroken group switch off the nu^c-like directions.
Here the certificate is written in closed form and checked on the WHOLE massless spectrum (420 or
436 states, stage-one vevs and would-be Goldstones included), with exact arithmetic:

- the certificate generators are B - L (a Cartan element of the colour SU(n)) and the T3s of the
  extra SU(2) factors. They are Cartan elements of non-abelian factors, so they are orthogonal to
  the FI vector L, and they vanish on the stage-one vevs (they lie in the unbroken torus);
- for a fixed Y they are of one sign on every SU(3) x SU(2)_L singlet weight with Y = 0 of the
  whole spectrum. A Cartan D-term holds for ANY vev, D_h = sum_q |c_q|^2 <h, q> + <h, xi>, so no
  D-flat configuration of massless fields that keeps SU(3) x SU(2)_L x U(1)_Y - one stage or
  several, single weights or not, FI included - can switch the nu^c-like directions on;
- two families (u1a, R036 of class V, "60"): the certificate is B - L itself (equal to -2 T3_R on
  the candidates). The nu^c-bar quantum numbers (SM singlet, Y = 0, B - L opposite to the nu^c)
  occur NOWHERE in the massless string spectrum: the (4bar, 1, 2) partner is simply absent;
- one family (s5a, "60"): a nu^c-bar weight DOES exist, but each nu^c-like weight is one component
  of a doublet of an extra SU(2)' whose T3' enters Y, so its doublet partner has Y = +-1. D_{T3'}
  switches the nu^c-like weights off, and then D_{B-L} (or the T3 of another SU(2)) switches off the
  lone nu^c-bar. A single certificate h = M h1 + h2 exists and is checked.
"""

import functools
import itertools
import sys
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))

import test_rigid_block_rules as br  # noqa: E402
import test_rigid_vi_u1 as u  # noqa: E402

H = Fr(1, 2)

# Exact hypercharges found by the search of test_rigid_vi_u1 (scratch: agents/opus-5.5-high/rigid/,
# nuc-escape); every one is re-checked below to give exactly n Standard-Model families.
_Y_U1A = tuple(map(Fr, (0, 0, 0, 0, "-1/2", "1/2", "1/6", 0, "-1/6", "1/6", 0, 0, "1/2", "1/2", 0,
                        "1/2", 0, -7, 6, 0, -1, 0)))  # u1a, c1-L1w, two families
_Y_S5A = tuple(map(Fr, (-1, "1/2", "-1/2", -1, "1/2", 0, "1/6", "-1/6", "-1/2", "2/3", 0, 0, 0, 0,
                        0, "-1/3", 0, "11/3", "-10/3", 0, "2/3", "1/2")))  # s5a, c1-L2, one family


@functools.cache
def _spectrum(a):
    qs = u._model(a)[0]
    return qs, tuple(sum(q[i] for q in qs) for i in range(22))


def _pos(qs, rows):
    import sympy as sp

    return tuple(sorted(qs.index(tuple(Fr(str(sp.Rational(x))) for x in r.split())) for r in rows))


def _setup(a, sup, key):
    qs, L = _spectrum(a)
    V = u._vac_of(qs, sup)
    col, lr = u._embeddings(V)[key]
    fc = next(i for i, c in enumerate(V["comps"]) if col[0] in c)
    return qs, L, V, col, lr, fc


def _families(V, col, lr, y):
    content = u._sm_content(V, col, lr, y)
    return [n for n in (1, 2, 3) for t in u._targets(1)
            if content == {k: n * m for k, m in t.items()}]


def _b_minus_l(V, fc, y):
    """B - L of the colour SU(n): diag(1/3, 1/3, 1/3, -1 on the lepton index j, 0, ...), with j the
    index where the colour-factor diagonal of the Pati-Salam-like Y is -+1/2."""
    d = u._diag(V, fc, y)
    s = 1 if d[0] == Fr(1, 6) else -1
    assert d[:3] == (s * Fr(1, 6),) * 3
    j = next(i for i in range(3, len(d)) if d[i] == -s * H)
    spec = tuple(Fr(1, 3) if i < 3 else (Fr(-1) if i == j else Fr(0)) for i in range(len(d)))
    return u._y_from(V, {fc: spec}), s


def _candidates(qs, col, lr, y):
    """Every weight of the WHOLE spectrum that is an SU(3) x SU(2)_L singlet with Y = 0."""
    t3 = tuple(sum(r[i] for r in lr) for i in range(22))
    return [q for q in qs if u._ip(q, col[0]) == 0 and u._ip(q, col[1]) == 0
            and u._ip(q, t3) == 0 and u._ip(q, y) == 0]


def _t3(V, f):
    """T3 of the SU(2) factor f (half its root)."""
    return tuple(x / 2 for x in V["chains"][f][0])


def _check_generator(V, L, h):
    assert u._ip(h, L) == 0  # no FI term along a non-abelian Cartan generator
    assert all(u._ip(h, v) == 0 for v in V["vev"])  # it lies in the stage-one unbroken torus


def _su4_survives(V, cands, forced, col):
    """Roots orthogonal to every candidate that is not forced to vanish: they stay unbroken in
    every vacuum with this Y. Returns the size of the factor containing colour."""
    rest = [q for q in cands if q not in forced]
    roots = u._model_vi()[3]
    st = frozenset(r for r in roots if all(u._ip(r, q) == 0 for q in rest))
    return next(len(c) for c in u.vi._factors(st) if col[0] in c)


def test_two_family_certificate_is_b_minus_l_and_the_partner_is_absent_from_the_spectrum():
    """u1a (class VI, SU(6) x SU(2) x U(1)^2, SU(3) x SU(2)_L inside the SU(6)): the two-family
    hypercharge Y = diag(1/6, 1/6, 1/6, 0, 0, -1/2) + Y_U(1) (|Y_U(1)|^2 = 1 plays T3_R; k_Y = 8/3).
    Over all 436 states, B - L is >= 0 on every SM-singlet weight with Y = 0 and = +1 on exactly
    two, the nu^c-like ones (T3_R = Y - (B - L)/2 = -1/2). No weight of the whole spectrum is an SM
    singlet with Y = 0 and B - L = -1: the nu^c-bar is not a light-vs-heavy question, it does not
    exist. The B - L = -1 singlets exist, but all have Y != 0 (T3_R != +1/2). D_{B-L} = 0 then
    kills the nu^c-like vevs at any stage, and SU(4)_C (12 roots) survives."""
    qs, L, V, col, lr, fc = _setup(br.A_CLASS_VI, u.U1_VACUA["u1a"], "c1-L1w")
    y = _Y_U1A
    assert all(u._ip(y, v) == 0 for v in V["vev"]) and _families(V, col, lr, y) == [2]
    assert u._norm2(y) / (2 * H**2) == Fr(8, 3)  # k_Y, sin^2 theta_W = 3/11
    bl, _ = _b_minus_l(V, fc, y)
    _check_generator(V, L, bl)
    cands = _candidates(qs, col, lr, y)
    vals = Counter(u._ip(bl, q) for q in cands)
    assert vals == {0: len(cands) - 2, 1: 2}  # one sign on the whole spectrum
    nu = [q for q in cands if u._ip(bl, q) == 1]
    assert all(u._ip(y, q) - u._ip(bl, q) / 2 == -H for q in nu)  # T3_R = -1/2
    assert sorted(u._forced_zero(V, [q for q in cands if q not in V["vev"]])) == sorted(nu)
    t3 = tuple(sum(r[i] for r in lr) for i in range(22))
    singlets = [q for q in qs if u._ip(q, col[0]) == 0 and u._ip(q, col[1]) == 0
                and u._ip(q, t3) == 0]
    partners = Counter(u._ip(y, q) for q in singlets if u._ip(bl, q) == -1)
    assert partners and 0 not in partners  # B - L = -1 exists, never with Y = 0
    assert _su4_survives(V, cands, nu, col) == 12


def test_class_v_r036_certificate_is_t3_r():
    """R036/R038 (class V, notes 7.3-7.4), the original obstruction (B), in the same form. Y =
    diag(1/6, 1/6, 1/6, 0, 0, -1/2) on the SU(6) from SU(7) (weak = indices 3, 4) - T3 of one extra
    SU(2) (either one works, with either sign; it plays SU(2)_R), two families, k_Y = 5/3. On the
    whole 420-state spectrum T3_R is of one sign on the SM singlets with Y = 0 and nonzero exactly
    on two of them; on every candidate B - L = -2 T3_R, and no SM singlet with Y = 0 has the
    opposite B - L (those states all have T3_R = 0, Y = -1/2: scratch facts in the note)."""
    import test_rigid_non_chiral as rn

    qs, L = _spectrum(br.A_CLASS_V)
    sup = _pos(qs, rn._PS_VACUUM)
    qs, L, V, col, lr, fc = _setup(br.A_CLASS_V, sup, "c3-L3w")
    su2 = [f for f, ch in enumerate(V["chains"]) if len(ch) == 1]
    assert len(su2) == 2 and [len(ch) + 1 for ch in V["chains"]] == [2, 2, 6, 6]
    found = 0
    for sg, fr, c in itertools.product((1, -1), su2, (1, -1)):
        base = tuple(sg * (Fr(1, 6) if i < 3 else (-H if i == 5 else Fr(0))) for i in range(6))
        y = u._y_from(V, {fc: base, fr: c})
        if _families(V, col, lr, y) != [2]:
            continue
        found += 1
        assert u._norm2(y) / (2 * H**2) == Fr(5, 3)  # sin^2 theta_W = 3/8
        bl, s = _b_minus_l(V, fc, y)
        t3r = _t3(V, fr)
        _check_generator(V, L, bl)
        _check_generator(V, L, t3r)
        cands = _candidates(qs, col, lr, y)
        hv = Counter(c * u._ip(t3r, q) for q in cands)
        assert set(hv) in ({0, H}, {0, -H}) and len(cands) - hv[0] == 2
        nu = [q for q in cands if u._ip(t3r, q)]
        assert all(u._ip(bl, q) == -2 * s * c * u._ip(t3r, q) for q in cands)  # B - L = -2 T3_R
        assert all(u._ip(bl, q) == s for q in nu)  # nu^c-like weights: B - L = sign of the family
        assert all(u._ip(bl, q) in (0, s) for q in cands)  # no partner with B - L = -s, Y = 0
        assert _su4_survives(V, cands, nu, col) == 12
    assert found == 4  # either extra SU(2) as SU(2)_R, with either sign of its T3


def _lexicographic(V, L, cands, gens):
    """Apply one-sign generators in turn: each must be >= 0 on the remaining candidates; the ones
    where it is > 0 are forced to vanish. Returns the forced sets, in order."""
    rest, out = list(cands), []
    for h in gens:
        _check_generator(V, L, h)
        vals = [u._ip(h, q) for q in rest]
        assert min(vals) >= 0 and max(vals) > 0
        out.append([q for q, v in zip(rest, vals, strict=True) if v > 0])
        rest = [q for q, v in zip(rest, vals, strict=True) if v == 0]
    return out


def _one_family_case(V, L, qs, col, lr, y, fc, prime, second):
    """Shared checks of the one-family obstruction. prime: (factor, sign) of the extra SU(2)' whose
    T3' kills the two nu^c-like weights; second: the generator that then kills the nu^c-bar."""
    assert _families(V, col, lr, y) == [1]
    assert u._norm2(y) / (2 * H**2) == Fr(8, 3)  # k_Y = 8/3, sin^2 theta_W = 3/11
    bl, _ = _b_minus_l(V, fc, y)
    cands = _candidates(qs, col, lr, y)
    vals = Counter(u._ip(bl, q) for q in cands)
    s = next(v for v, m in vals.items() if m == 2)  # B - L of the nu^c-like weights
    assert vals == {0: len(cands) - 3, s: 2, -s: 1}  # the partner exists
    if second is None:
        second = tuple(-s * x for x in bl)
    f, sg = prime
    h1 = tuple(sg * x for x in _t3(V, f))
    nu, bar = _lexicographic(V, L, cands, [h1, second])
    assert len(nu) == 2 and all(u._ip(bl, q) == s for q in nu)
    assert len(bar) == 1 and u._ip(bl, bar[0]) == -s
    # each nu^c-like weight is the T3' = +1/2 end of an SU(2)' doublet; the other end has Y != 0
    r = V["chains"][f][0]
    for q in nu:
        other = next(p for p in (u._add(q, r), u._sub(q, r)) if p in set(qs))
        assert u._ip(y, other) != 0
    # one certificate: h = M h1 + h2 is >= 0 on every candidate and > 0 on all three
    m = next(m for m in itertools.count(1)
             if all(u._ip(h1, q) * m + u._ip(second, q) >= 0 for q in cands)
             and all(u._ip(h1, q) * m + u._ip(second, q) > 0 for q in nu + bar))
    h = tuple(m * a + b for a, b in zip(h1, second, strict=True))
    _check_generator(V, L, h)
    assert sorted(u._forced_zero(V, [q for q in cands if q not in V["vev"]])) == sorted(nu + bar)
    assert _su4_survives(V, cands, nu + bar, col) == 12
    return m


def test_one_family_hypercharge_has_a_nu_bar_but_an_extra_su2_blocks_the_nu():
    """s5a (class VI, SU(6) x SU(5) x SU(2); colour in the SU(5), SU(2)_L in the SU(6)): the
    one-family hypercharge (k_Y = 8/3) has, unlike the two-family ones, a nu^c-bar weight: SM
    singlet, Y = 0, B - L opposite to the two nu^c-like weights. It does not help. The two
    nu^c-like weights are the T3' = +1/2 ends of doublets of the SU(2) factor (Y contains -+T3'),
    whose other ends have Y != 0; nothing else with Y = 0 carries T3' < 0, so D_{T3'} = 0 kills
    them, and then D_{B-L} kills the lone nu^c-bar. A single certificate M T3' + (B - L) works."""
    qs, L, V, col, lr, fc = _setup(br.A_CLASS_VI, u.SU5_VACUA["s5a"], "c1-L2")
    y = _Y_S5A
    assert all(u._ip(y, v) == 0 for v in V["vev"])
    sg = 1 if u._ip(y, V["chains"][0][0]) > 0 else -1
    _one_family_case(V, L, qs, col, lr, y, fc, (0, sg), None)


def test_one_family_hypercharges_of_vacuum_60():
    """"60" (class VI, SU(6) x SU(2)^3, no U(1)): with colour in the SU(6) and SU(2)_L an SU(2)
    factor, the hypercharges Y = -+[diag(1/6, 1/6, 1/6, ...) with -1/2 on a lepton index] + T3
    terms of the other two SU(2)s give ONE family (new: 7.7 only looked for two). Same pattern as
    s5a: a nu^c-bar exists, the two nu^c-like weights are doublet ends of one SU(2)', D_{T3'} kills
    them and the T3 of the remaining SU(2) kills the nu^c-bar. Checked for SU(2)_L = factor 0, the
    lepton index 3, all signs of the two T3 terms."""
    qs, L, V, col, lr, fc = _setup(br.A_CLASS_VI, br._VI_SUPPORTS["60"], "c3-L0")
    assert [len(c) + 1 for c in V["chains"]] == [2, 2, 2, 6]
    done = 0
    for sg, c1, c2 in itertools.product((1, -1), (1, -1), (1, -1)):
        base = tuple(sg * (Fr(1, 6) if i < 3 else (-H if i == 3 else Fr(0))) for i in range(6))
        y = u._y_from(V, {fc: base, 1: c1, 2: c2})
        if _families(V, col, lr, y) != [1]:
            continue
        done += 1
        cands = _candidates(qs, col, lr, y)
        bl, _ = _b_minus_l(V, fc, y)
        s = next(v for v, m in Counter(u._ip(bl, q) for q in cands).items() if m == 2)
        # which SU(2) kills the nu^c pair: the one whose T3 is of one sign on the B - L = s weights
        f = next(f for f in (1, 2) if len({u._ip(_t3(V, f), q) > 0 for q in cands
                                           if u._ip(bl, q) == s}) == 1
                 and all(u._ip(_t3(V, f), q) == 0 for q in cands if u._ip(bl, q) != s))
        g = 3 - f
        sf = 1 if any(u._ip(_t3(V, f), q) > 0 for q in cands if u._ip(bl, q) == s) else -1
        bar = [q for q in cands if u._ip(bl, q) == -s]
        sgn = 1 if u._ip(_t3(V, g), bar[0]) > 0 else -1
        _one_family_case(V, L, qs, col, lr, y, fc, (f, sf), tuple(sgn * x for x in _t3(V, g)))
    assert done == 4  # four of the eight sign choices give one family

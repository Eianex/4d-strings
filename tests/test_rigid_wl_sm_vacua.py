"""The Standard-Model vacua of the three-family Wilson-line models: F-terms to all orders, exotic
masses, Higgs doublets, Yukawas, proton decay and the running of sin^2 theta_W.

Note: notes/rigid-wl-sm-vacua.md. opus-5.5-high (subagent), 2026-12-15. Exact arithmetic.

Model 13 (A8 A5 A5, anomalous U(1), k_Y = 17/3) is the model of tests/test_rigid_wl_three.py.
Its vacua have exactly 18 vevs whose charges are linearly independent (rank 18 = the whole
complement of the Standard-Model Cartan). Then:

* there is no gauge-invariant monomial made of vevs alone (the kernel is 0), at any order;
* for every other field psi, -psi = sum n_i s_i has at most one solution, so the list of
  gauge-invariant terms psi * prod phi_i^{n_i} is finite and exact *to all orders*;
* a term x * xbar * prod phi^n has at most one vev monomial: there is nothing to cancel, and an
  exact conjugate pair x, -x can only couple through the bare bilinear (n = 0), which vanishes
  for massless string states (heuristic, non-renormalization).

The selection rules (twist, H-momentum at cubic order, astra's block rule `factor_allowed`) are
necessary conditions; "allowed" below means "not forbidden by them".
"""

import functools
import math
from fractions import Fraction as Fr

import strings4d.rigid_wilson_lines as W
import strings4d.rigid_wl_three as T

_U13 = (1,) + (0,) * 22 + (1,)
_W13 = (0, 1) + (0,) * 20 + (1, 0)
_A13 = (0, 0, 0, 3, 0, 3, 0, 3, 0, 3, 2, 4, 0, 2, 1, 1, 0, 0, 1, 0, 3, 0)
_Y13 = tuple(Fr(x) for x in ("2/3", "0", "0", "0", "0", "0", "0", "0", "0", "0", "1", "0", "-1",
                             "1/2", "0", "-3/2", "-1", "-6", "0", "-1/3", "1/2", "-2/3"))
# The vacuum of notes/rigid-wl-three.md section 5 (positions in the sorted SM-singlet weights).
_OLD13 = (157, 354, 23, 278, 28, 379, 12, 228, 192, 65, 220, 339, 6, 97, 267, 256, 159, 247)
# The new vacuum (agents/opus-5.5-high/rigid/wl/sm/anneal.py, check.py) and its exact |vev|^2.
_NEW13 = (10, 15, 31, 36, 97, 127, 131, 158, 188, 218, 220, 230, 245, 254, 266, 292, 330, 380)
_W_NEW13 = (2, 24, 2, 8, 20, 16, 8, 24, 8, 2, 22, 20, 2, 8, 24, 20, 24, 2)


def _fr(x):
    import sympy as sp

    r = sp.Rational(x)
    return Fr(int(r.p), int(r.q))


@functools.cache
def _model13():
    m = W.model("A8^3", _U13, _W13)
    _, g1 = W.invariant_data(m)
    gi = g1.inv()
    fields = W.fields(m, _A13)
    qs = [tuple(_fr(x) for x in q) for q, _, _ in fields]
    assert len(set(qs)) == len(qs) == 552
    twist = {tuple(_fr(x) for x in q): t for q, t, _ in fields}
    M = T.Model([[_fr(gi[i, j]) for j in range(22)] for i in range(22)],
                [[_fr(x) for x in r] for r in W.root_charges("A8^3", m).tolist()], qs)
    _, embs = M.embeddings()
    e = embs[1, 2]
    singlets = sorted({q for q in M.fields if all(M.ip(q, v) == 0 for v in e)})
    return m, M, e, twist, singlets


@functools.cache
def _vertices():
    import sympy as sp

    from strings4d.niemeier_a5d4_cubic import PhaseVertices

    m, M, _, _, _ = _model13()
    b1, _ = W.invariant_data(m)
    left = b1[:, :24]
    ph = PhaseVertices(m, sp.Matrix([_A13]) * left / 6)
    vert = {}
    for k in range(1, 6):
        for v in ph.matter_vertices(k):
            vert[tuple(_fr(x) for x in sp.Matrix([v.left]) * m.form[:24, :24] * left.T)] = v
    assert set(vert) == set(M.fields)
    return vert


def _allowed(term):
    """Twist rule and astra's block rule (the H-momentum rule only enters at cubic order)."""
    from strings4d.class_v_sources import factor_allowed

    _, _, _, twist, _ = _model13()
    return sum(twist[q] for q in term) % 6 == 0 and factor_allowed([_vertices()[q] for q in term])


class _Vacuum:
    """Exact all-order term solver for a linearly independent support S."""

    def __init__(self, idx):
        _, M, e, _, singlets = _model13()
        self.M, self.e = M, e
        self.S = [singlets[i] for i in idx]
        self.gram = [[M.ip(a, b) for b in self.S] for a in self.S]
        self.ginv = T._inverse(self.gram)
        self.groot = T._inverse([[M.ip(a, b) for b in e] for a in e])

    def completion(self, fields):
        """The unique n >= 0 with sum(fields) + sum n s an integral combination of the colour and
        weak roots (hypercharge must add up to zero), or None."""
        M, S = self.M, self.S
        t = tuple(map(sum, zip(*fields, strict=True)))
        if M.ip(t, _Y13) != 0:
            return None
        k = [M.ip(t, s) for s in S]
        n = [-sum(a * b for a, b in zip(row, k, strict=True)) for row in self.ginv]
        if not all(x >= 0 and x.denominator == 1 for x in n):
            return None
        r = tuple(a + sum(c * s[i] for c, s in zip(n, S, strict=True)) for i, a in enumerate(t))
        c = [sum(a * M.ip(r, v) for a, v in zip(row, self.e, strict=True)) for row in self.groot]
        if not all(x.denominator == 1 for x in c):
            return None
        back = tuple(sum(ck * v[i] for ck, v in zip(c, self.e, strict=True)) for i in range(22))
        assert r == back
        return [int(x) for x in n]

    def full(self, fields, n):
        return list(fields) + [s for s, k in zip(self.S, n, strict=True) for _ in range(k)]


def _sources(vac):
    """All gauge-invariant psi * prod phi^n (psi not a vev), to all orders: (psi, n)."""
    _, M, _, _, _ = _model13()
    Sset = set(vac.S)
    out = []
    for q in M.fields:
        if q not in Sset and (n := vac.completion([q])) is not None:
            out.append((q, n))
    return out


def _check_vacuum(vac, weights):
    """Exact FI cancellation, rank 18 (kernel 0), conflict-free, unbroken group exactly the SM."""
    _, M, e, twist, _ = _model13()
    S = vac.S
    L = tuple(sum(q[i] for q in M.fields) for i in range(22))
    assert all(M.ip(c, _Y13) == 0 for c in S)
    assert T.rank([M.gvec(c) for c in S], 22) == 18 == len(S)         # kernel 0
    for j in range(22):
        assert sum(w * M.gvec(c)[j] for w, c in zip(weights, S, strict=True)) == -M.gvec(L)[j]
    roots = set(M.roots)
    for i, a in enumerate(S):
        for b in S[i + 1:]:
            diff = tuple(x - z for x, z in zip(a, b, strict=True))
            assert not (twist[a] == twist[b] and diff in roots)
    assert T.stabiliser(M, e, S) == (6, 2, 1, (2, 6))


def test_kernel_zero_vacua_have_a_finite_exact_list_of_sources_and_the_best_has_two_quartic_ones():
    """The old vacuum: 90 gauge-invariant sources to all orders (degrees 4 to 88). The new vacuum
    (same FI term, same unbroken SU(3) x SU(2) x U(1)_Y, 18 independent vevs): exactly two, both
    psi * phi^3, and both pass the twist and block rules. Nothing else at any order."""
    _, M, _, _, singlets = _model13()
    old = _Vacuum(_OLD13)
    src = _sources(old)
    assert len(src) == 90
    assert min(sum(n) for _, n in src) + 1 == 4 and max(sum(n) for _, n in src) + 1 == 88
    assert sorted(sum(n) + 1 for _, n in src)[:8] == [4] * 7 + [5]
    new = _Vacuum(_NEW13)
    _check_vacuum(new, _W_NEW13)
    src = _sources(new)
    assert sorted(sum(n) + 1 for _, n in src) == [4, 4]
    for q, n in src:
        assert q in singlets and M.ip(q, _Y13) == 0                    # only SM-singlet sources
        assert _allowed(new.full([q], n))
    # both sources share two vevs: phi_4 phi_10 (positions in the support)
    assert all(n[4] == n[10] == 1 for _, n in src)


def _multiplets(rep, y, vac):
    """Highest-weight components (SU(3) x SU(2) labels = rep) of the non-vev fields with Y = y."""
    _, M, e, _, _ = _model13()
    Sset = set(vac.S)
    return [q for q in M.fields if q not in Sset
            and tuple(int(M.ip(q, v)) for v in e) == rep and M.ip(q, _Y13) == y]


def _matching(edges, left):
    """Maximum bipartite matching size (generic rank of a mass matrix with these entries)."""
    match = {}

    def aug(u, seen):
        for v in edges.get(u, ()):
            if v not in seen:
                seen.add(v)
                if v not in match or aug(match[v], seen):
                    match[v] = u
                    return True
        return False

    return sum(aug(u, set()) for u in left)


def test_doublets_mu_terms_and_top_yukawa_in_the_new_vacuum():
    """All orders, exact, with the rules. 15 doublets with Y = -1/2 (3 lepton doublets net) and
    12 with Y = +1/2. Six mu-type terms H_d H_u phi^2 are allowed (all at degree 4): generic rank 5,
    so 7 vector-like doublet pairs stay massless to all orders. Seven H_u have no mass term at all,
    and six of them couple in an allowed top Yukawa Q u^c H_u phi (degree 4)."""
    vac = _Vacuum(_NEW13)
    hd = _multiplets((0, 0, 1), Fr(-1, 2), vac)
    hu = _multiplets((0, 0, 1), Fr(1, 2), vac)
    assert (len(hd), len(hu)) == (15, 12)
    edges, degs = {}, []
    for i, x in enumerate(hd):
        for j, z in enumerate(hu):
            n = vac.completion([x, z])
            if n is not None and sum(n) and _allowed(vac.full([x, z], n)):
                edges.setdefault(i, []).append(j)
                degs.append(sum(n) + 2)
    assert degs == [4] * 6
    assert _matching(edges, range(len(hd))) == 5
    free_hu = sorted(set(range(len(hu))) - {j for js in edges.values() for j in js})
    assert len(free_hu) == 7
    Q = _multiplets((0, 1, 1), Fr(1, 6), vac)        # colour labels mirrored in this embedding
    u = _multiplets((1, 0, 0), Fr(-2, 3), vac)
    assert (len(Q), len(u)) == (3, 9)
    top = set()
    for q in Q:
        for uc in u:
            for j, h in enumerate(hu):
                n = vac.completion([q, uc, h])
                if n is not None and _allowed(vac.full([q, uc, h], n)):
                    assert sum(n) == 1
                    top.add(j)
    assert len(top & set(free_hu)) == 6


def test_exact_conjugate_pairs_cannot_get_a_mass_from_the_vevs():
    """With kernel 0, x * (-x) * prod phi^n needs sum n s = 0, so n = 0: only the bare bilinear,
    which is zero for massless string states. Model 13 has six such SM-charged pairs (charged
    singlets, |Y| = 1); they can only get a mass by mixing with other partners."""
    _, M, _, _, _ = _model13()
    vac = _Vacuum(_NEW13)
    fs = set(M.fields)
    _, _, e, _, _ = _model13()
    pairs = [q for q in M.fields if tuple(-x for x in q) in fs and q > tuple(-x for x in q)
             and (any(M.ip(q, v) for v in e) or M.ip(q, _Y13))]
    assert len(pairs) == 6                       # six (1, 1)_{+-1} weight pairs
    for q in pairs:
        assert vac.completion([q, tuple(-x for x in q)]) == [0] * 18


def _sin2(k_y, b2, b_y, ms=5e17, mz=91.1876, alpha_em=1 / 127.95):
    """One loop: 1/alpha_i(M_Z) = k_i/alpha_string + b_i/(2 pi) ln(M_s/M_Z), with k_2 = 1."""
    lg = math.log(ms / mz) / (2 * math.pi)
    return 1 / (1 + k_y) - alpha_em * lg * (b_y - k_y * b2) / (1 + k_y)


def test_one_loop_sin2_theta_w():
    """Heuristic numbers of the note: the MSSM spectrum below M_s = 5e17 GeV gives 0.217 for
    k_Y = 5/3 (the known string-scale mismatch) and 0.114 for k_Y = 17/3. One extra light
    Higgs-like pair (b_2 + 1, b_Y + 1) brings k_Y = 5/3 to 0.228; k_Y = 17/3 needs
    b_Y - k_Y b_2 = -12, about four extra light doublet pairs beyond the MSSM."""
    assert abs(_sin2(Fr(5, 3), 1, 11) - 0.2167) < 1e-3
    assert abs(_sin2(Fr(17, 3), 1, 11) - 0.1139) < 1e-3
    assert abs(_sin2(Fr(5, 3), 2, 12) - 0.2280) < 1e-3
    assert abs(_sin2(Fr(17, 3), 5, 15) - 0.2399) < 1e-3
    assert abs(_sin2(Fr(17, 3), 4, 14) - 0.2087) < 1e-3

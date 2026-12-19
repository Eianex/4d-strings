"""core-53 (R880-): can P47 keep the vector-like quark doublet Q = (3, 2, 1/6) light, and does it
mix with the third family?

Author: opus-5.5-high (2026-12-17), task #130. Note: notes/core-53.md. Only the primes 2 and 3.

P47 (core-47 R825, core-48 R830-R835): Spin(32)/Z2 Z6-II, SU(5)_a x SU(5)_b x SU(3) x U(1)^6,
broken to the diagonal SU(5)_2 (level 2) by the plane-3 bifundamental Phi = (5, 5b) and its
conjugate, and to SU(3) x SU(2) x U(1)_Y by the 24 direction <Phi> = diag(v3, v3, v3, v2, v2).
Vector-like 10 + 10b of SU(5)_2: 10 = theta^3 #54 (SU(5)_b), #55, #56 (SU(5)_a, plane-1 copies o
and n); 10b = theta #14, #24, #34 (SU(5)_a), theta^3 #47, #48 (SU(5)_b, o and n), #61 (SU(5)_a).
Three net 10b are families (conjugate reading), three 10 + 10b pairs are vector-like.

What this module computes:

* component_mass_orders: for every 10 - 10b pair, the lowest-order mass term of each Standard
  Model component (Q, U, E of the 10 against the conjugate component of the 10b) in a vacuum
  (Phi, Phibar + singlet vevs), with the structure of the lowest terms (order, singlet set,
  number of Phi, Phibar). Same for 5 - 5b pairs (D, L).
* blind_check: the selection rules (gauge, Z6, H-momentum, gamma, space group) cannot tell the
  components of one SU(5)_2 multiplet apart. For each pair the external weight splits as
  target = sum_i c_i x_i + r (x_i the Phi weights); r and the multiset of Phi/Phibar counts over
  the allowed shifts c -> c + lambda (1, ..., 1) are the same for every component, and the
  non-gauge rules only see the fields. Hence any symmetry left unbroken by <Phi_ii> != 0 acts on
  Q Qbar, U Ubar, E Ebar mass terms with one phase (R881).
* connectivity: the bipartite graph of allowed mass entries; fields in one connected component
  carry the same charge under every unbroken symmetry (a mass term must be invariant), so a
  light state built from them cannot carry a parity the families do not (R880).
* up_yukawa_orders: lowest order of 10b_a (Q-type) 10b_b (u-type) 5b_H (#4, the top Higgs of
  core-48 R834) in a vacuum.
* lifetime: order-of-magnitude decay length of a heavy quark with an effective Yukawa mixing.
* adjoint_partner_fit: the two-loop fit (core_fiftytwo) with Q plus the R-protected 24 fermions
  (octet G and triplet T together).
"""

from __future__ import annotations

import math
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from functools import cache

from strings4d import core_fiftytwo as c52
from strings4d import core_fortyeight as c48
from strings4d.core_fortyseven import dot

V9 = (10, 25, 26, 32, 33, 49, 53, 75, 90)          # R832: F-flat through order 7
V12 = (11, 12, 13, 21, 30, 31, 36, 50, 53, 60, 74, 84)  # R832: invariants at order 6
VMIN = (82, 83)                                     # R830: FI singlet S0 (o, n)
VACUA = {"min": VMIN, "V9": V9, "V12": V12}
M_STRING = 5.0e17       # GeV, as core_fiftyone.M_STRING
H_UP = 4                # U2 5b: the Higgs of the theta^3 theta^3 U2 top coupling (R834)
HBAR_C = 1.973269804e-16  # GeV m

# SU(5)_2 components by hypercharge (Y from the diagonal, Diagonal.y)
CLASSES = {
    "10": {"Q": Fr(1, 6), "U": Fr(-2, 3), "E": Fr(1)},
    "10b": {"Q": Fr(-1, 6), "U": Fr(2, 3), "E": Fr(-1)},
    "5": {"D": Fr(-1, 3), "L": Fr(1, 2)},
    "5b": {"D": Fr(1, 3), "L": Fr(-1, 2)},
}


@cache
def _vf() -> dict:
    """core_fortyeight.vev_fields() (cached: the uncached call recomputes the diagonal)."""
    return c48.vev_fields()


def _y(p) -> Fr:
    return dot(p, _vf()["d"].y)


def component_weights(f) -> dict:
    """{component class: [weights]} of a field with a single SU(5)_2 irrep 5, 5b, 10 or 10b."""
    (rep,) = f.su5
    out: dict = defaultdict(list)
    inv = {y: k for k, y in CLASSES[rep].items()}
    for p in f.weights:
        out[inv[_y(p)]].append(p)
    return dict(out)


def fields_of(rep: str) -> list:
    return [f for f in c48.fields() if f.su5 == Counter({rep: 1})]


def letters_table(vev_ids, dmax: int):
    byf = {f.idx: f for f in c48.fields()}
    groups: dict = defaultdict(list)
    for i in vev_ids:
        groups[byf[i].weights[0]].append(byf[i])
    letters = sorted(groups.items(), key=str)
    return letters, c48.monomial_table(letters, dmax)


def _conj_weight(b, wa):
    d = _vf()["d"]
    la = tuple(-x for x in d.labels(wa))
    return next(w for w in b.weights if d.labels(w) == la)


def component_mass_orders(vev_ids, dmax: int = 4, kind: str = "10", rules: str = "H") -> dict:
    """{(a, b): {cls: (order, frozenset of lowest structures) or None}} for every pair of fields
    a in `kind`, b in its conjugate; one representative weight per component (blind_check shows
    the choice does not matter). Structure = (singlet field set, #Phi, #Phibar)."""
    vf = _vf()
    letters, table = letters_table(vev_ids, dmax)
    conj = {"10": "10b", "5": "5b"}[kind]
    out = {}
    for a in fields_of(kind):
        cw = component_weights(a)
        for b in fields_of(conj):
            row = {}
            for cls in CLASSES[kind]:
                wa = cw[cls][0]
                wb = _conj_weight(b, wa)
                ts = c48.terms_for([(a, wa), (b, wb)], letters, table, rules, vf=vf)
                if ts:
                    lo = ts[0][0]
                    row[cls] = (lo, frozenset((t[1], t[2], t[3]) for t in ts if t[0] == lo))
                else:
                    row[cls] = None
            out[(a.idx, b.idx)] = row
    return out


def component_blind(orders: dict) -> bool:
    """True if every pair has the same lowest order AND the same lowest structures for all its
    components (or none for all)."""
    return all(len({v for v in row.values()}) == 1 for row in orders.values())


def blind_check(kind: str = "10") -> dict:
    """Exact weight arithmetic (R881): for every pair (a, b), every component weight wa of a
    and its conjugate wb in b, split target = -(wa + wb) = sum_i c_i x_i + r. Returns
    {(a, b): True if r and the set {(#Phi, #Phibar) for c + lambda (1,..,1), lambda = -1, 0, 1}
    agree for every weight}; pairs whose r is not an integer combination are skipped (no term at
    any order)."""
    vf = _vf()
    xs = vf["x"]
    conj = {"10": "10b", "5": "5b"}[kind]
    out = {}
    for a in fields_of(kind):
        for b in fields_of(conj):
            seen = set()
            ok = True
            for wa in a.weights:
                wb = _conj_weight(b, wa)
                target = tuple(-x - y for x, y in zip(wa, wb, strict=True))
                sp = c48._phi_split(target, vf)
                if sp is None:
                    ok = None
                    break
                c0, _ = sp
                sig = []
                for la in (-1, 0, 1):
                    cv = [x + la for x in c0]
                    r = tuple(target[j] - sum(cv[i] * xs[i][j] for i in range(5))
                              for j in range(16))
                    sig.append((r, sum(x for x in cv if x > 0), sum(-x for x in cv if x < 0)))
                seen.add(tuple(sig))
            if ok is None:
                continue
            out[(a.idx, b.idx)] = len(seen) == 1
    return out


def phi_dependence(orders: dict, cls: str) -> dict:
    """{(a, b): number of Phi + Phibar in the lowest term of component cls} (entries with 0 do
    not depend on v3, v2 at leading order: the Q, U, E entries are then equal)."""
    out = {}
    for k, row in orders.items():
        v = row[cls]
        if v is not None:
            out[k] = min(s[1] + s[2] for s in v[1])
    return out


def connectivity(orders: dict, order_max: int | None = None) -> list:
    """Connected components of the bipartite graph of allowed mass entries (any component)."""
    adj: dict = defaultdict(set)
    nodes = set()
    for (a, b), row in orders.items():
        nodes |= {("a", a), ("b", b)}
        os_ = [v[0] for v in row.values() if v is not None]
        if os_ and (order_max is None or min(os_) <= order_max):
            adj[("a", a)].add(("b", b))
            adj[("b", b)].add(("a", a))
    comps, seen = [], set()
    for n in sorted(nodes):
        if n in seen:
            continue
        stack, comp = [n], set()
        while stack:
            x = stack.pop()
            if x in comp:
                continue
            comp.add(x)
            stack.extend(adj[x] - comp)
        seen |= comp
        comps.append(sorted(comp))
    return comps


def q_null_vector_possible(orders: dict, order: int) -> bool:
    """Can the Q matrix (3 x 6) at `order` lose rank by tuning v2/v3 alone? Only entries that
    carry Phi depend on v3, v2; if the Phi-free entries already have full row rank (generic
    coefficients: maximum matching), no v2/v3 choice makes a 10 direction massless."""
    rows = sorted({a for a, _ in orders})
    edges: dict = defaultdict(list)
    for (a, b), row in orders.items():
        v = row["Q"]
        if v is not None and v[0] <= order and min(s[1] + s[2] for s in v[1]) == 0:
            edges[a].append(b)
    return c48._matching(edges, rows, sorted({b for _, b in orders})) < len(rows)


def up_yukawa_orders(vev_ids, dmax: int = 4, higgs: int = H_UP, rules: str = "H") -> dict:
    """{(a, b): lowest order of 10b_a (Q-type component) 10b_b (U-type component) 5b_H (doublet)}
    with vev monomials of the vacuum, over all component weights; None if absent up to dmax."""
    vf = _vf()
    letters, table = letters_table(vev_ids, dmax)
    byf = {f.idx: f for f in c48.fields()}
    h = byf[higgs]
    hw = component_weights(h)["L"]
    out = {}
    tb = fields_of("10b")
    for a in tb:
        qa = component_weights(a)["Q"]
        for b in tb:
            ub = component_weights(b)["U"]
            best = None
            for wa in qa:
                for wb in ub:
                    for wh in hw:
                        s = tuple(x + y + z for x, y, z in zip(wa, wb, wh, strict=True))
                        if c48._phi_split(tuple(-x for x in s), vf) is None:
                            continue
                        ts = c48.terms_for([(a, wa), (b, wb), (h, wh)], letters, table, rules,
                                           vf=vf)
                        if ts and (best is None or ts[0][0] < best):
                            best = ts[0][0]
            out[(a.idx, b.idx)] = best
    return out


def natural_mass(order: int, eps: float, n_ext: int = 2) -> float:
    """m ~ eps^(order - n_ext) M_string (coefficients of size 1; heuristic)."""
    return eps ** (order - n_ext) * M_STRING


def tuning(m_q: float, order: int, eps: float) -> float:
    """Fraction m_Q / m_natural: the cancellation a light Q needs."""
    return m_q / natural_mass(order, eps)


def lifetime(m_q: float, y_eff: float) -> dict:
    """Heavy vector-like quark with an effective Yukawa mixing y_eff to a third-generation quark:
    Gamma ~ y_eff^2 m_Q / (16 pi) (Goldstone-equivalence order of magnitude; heuristic)."""
    gamma = y_eff ** 2 * m_q / (16 * math.pi)
    return {"Gamma_GeV": gamma, "ctau_m": HBAR_C / gamma}


def y_eff_for_ctau(m_q: float, ctau_m: float) -> float:
    return math.sqrt(16 * math.pi * HBAR_C / (ctau_m * m_q))


def adjoint_partner_fit(m_q: float, m_g: float, m_t: float | None) -> dict:
    """Two-loop joint fit (core_fiftytwo.fit) with Q, the 24 Weyl octet G and (if m_t) the 24
    Weyl triplet T."""
    th = [("Q", 1, m_q), ("G", 1, m_g)]
    if m_t is not None:
        th.append(("T", 1, m_t))
    return c52.fit(th, True, iterate=0)

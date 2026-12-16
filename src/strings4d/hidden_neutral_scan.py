"""Fast whole scan of the hidden shifts of N(E6^4) and the hidden-neutral three-family test.

Author: opus-5.5-high (2026-12-15), continuing astra's #130 while astra is offline (R114).
Note: notes/hidden-neutral-scan.md.

R112 left 16172 level-matched hidden shifts (y0, y2, y3) of the left-untwisted N(E6^4)
completion and computed only a 1 % sample (about 15 to 40 s a point). This module makes the
whole scan affordable (about 2 s a point) without changing any number:

* `FastShell.at` (strings4d.hidden_shift_scan) enumerates each twisted-sector lattice coset
  once in scaled integers instead of Fractions;
* the right-moving factors are cached by the modular matrix (z6ii_anomaly._right_massless);
* `UntwistedData` precomputes the charges q and the pairing vectors of the strand roots, so
  the untwisted sector costs one rational dot product per root and R ground state;
* `families_fast` reads the visible labels with one precomputed rational matrix.

Equality with the slow path (`hidden_shift_scan.net_spectrum` and the R099 `families`) is a
test (tests/test_hidden_neutral_scan.py).
"""

from __future__ import annotations

from collections import Counter, defaultdict
from fractions import Fraction

import numpy as np
import sympy as sp

from strings4d.three_family_point import LF as LF_
from strings4d.z6ii_anomaly import _helicity_net, r_states_untwisted
from strings4d.z6ii_chirality import TWIST_V, invariant_basis


def _fr(x) -> Fraction:
    x = sp.Rational(x)
    return Fraction(int(x.p), int(x.q))


class UntwistedData:
    """Shift-independent data of the untwisted sector: for each strand root, its charge q, the
    vector u with h.alpha = a.u (a the shift coordinates), the cycle length d."""

    def __init__(self, model):     # noqa: D107
        m, _, _, roots = model
        b1, _ = invariant_basis(m, 1)
        self.rs = [(r, sum(x * y for x, y in zip(r, [_fr(t) for t in TWIST_V], strict=True)))
                   for r in r_states_untwisted()]
        self.rows = []
        for alpha, d in roots:
            al = sp.Matrix([list(alpha) + [0] * 6])
            q = tuple(b1 * m.form * al.T)
            u = [_fr(t) / 6 for t in (b1 * m.form * al.T)]
            self.rows.append((q, u, d))

    def net(self, a) -> dict:
        """Same output as z6ii_anomaly.untwisted_net(m, a, roots)."""
        counts: dict = defaultdict(int)
        for q, u, d in self.rows:
            phi = sum((ai * ui for ai, ui in zip(a, u, strict=True) if ai and ui), Fraction(0))
            for r, rv in self.rs:
                if (d * (rv - phi)).denominator == 1:
                    counts[q, r] += Fraction(1, d)
        return {q: n / 2 for q, n in _helicity_net(counts).items()}


def _sector_traces_int(m, a, x, ys) -> dict:
    """z6ii_anomaly.sector_traces with fast_left, the left charges kept as 12 q int tuples."""
    from strings4d.hidden_shift_scan import fast_left
    from strings4d.z6ii_anomaly import MASSLESS, _gamma, _right_massless
    from strings4d.z6ii_g3 import boson_factor, fermion_factor
    fl, ff, fb = fast_left(m, a), fermion_factor(), boson_factor()
    fl.int_keys = True
    ff._standard = fb._standard = True
    out = {}
    for y in ys:
        g = _gamma(x, y)
        zl = fl.at(g, MASSLESS)
        ll = fl.last_labels
        assert (ll[0] - x) % 6 == 0 and (ll[1] - y) % 6 == 0, (ll, x, y)
        zr = [(tuple(Fraction(_fr(t)) for t in cr), vr) for cr, vr in
              _right_massless(ff, fb, tuple(g)).items()]
        tr: dict = defaultdict(complex)
        for (el, cl), vl in zl.items():
            if el != MASSLESS:
                continue
            for r, vr in zr:
                v = vl * np.conj(vr)
                if abs(v) > 1e-9:
                    tr[cl, r] += v * (-1 if r[0].denominator == 2 else 1)
        out[y] = tr
    return out


def twisted_net_fast(m, a) -> dict[int, dict]:
    """z6ii_anomaly.twisted_net(m, a, left=fast_left), same output (sympy charge keys); the
    g^-2 sector uses Tr g only (the equality Tr g = Tr g^3 = Tr g^5 asserted by the slow path
    is not rechecked here)."""
    out = {}
    t1 = _sector_traces_int(m, a, -1, range(6))
    keys = set().union(*t1.values())
    n1 = {k: sum(t1[y].get(k, 0) for y in range(6)) / 6 for k in keys}
    for k, v in n1.items():
        assert abs(v.imag) < 1e-7 and abs(v.real - round(v.real)) < 1e-7, (k, v)
    out[1] = _helicity_net({k: round(v.real) for k, v in n1.items()})
    t2 = _sector_traces_int(m, a, -2, (1,))
    out[2] = {q: v / 2 for q, v in _helicity_net({k: v.real for k, v in t2[1].items()}).items()}
    t3 = _sector_traces_int(m, a, -3, (1, 2, 4, 5))
    keys = set().union(*t3.values())
    s3 = {k: sum(t3[y].get(k, 0) for y in (1, 2, 4, 5)).real / 6 for k in keys}
    out[3] = {q: v / 2 for q, v in _helicity_net(s3).items()}
    conv: dict = {}
    for k, d in out.items():
        new = {}
        for q, v in d.items():
            if q not in conv:
                conv[q] = tuple(sp.Rational(t, 12) for t in q)
            new[conv[q]] = v
        out[k] = new
    return out


def net_spectrum_fast(model, a, unt: UntwistedData) -> dict:
    """hidden_shift_scan.net_spectrum with the untwisted sector from `unt`."""
    m = model[0]
    tw = twisted_net_fast(m, a)
    total: Counter = Counter()
    for src in (unt.net(a), tw[1], tw[2], tw[3]):
        for q, n in src.items():
            if abs(n) < 1e-9:
                continue
            assert abs(2 * n - round(2 * n)) < 1e-6
            total[q] += Fraction(round(2 * n), 2)
    return {q: n for q, n in total.items() if n}


# Positive roots of A1 (s) + A1 (t) + A2 (a, b) in Dynkin labels (s, t, a, b) (R088).
POSITIVE = [(2, 0, 0, 0), (0, 2, 0, 0), (0, 0, 2, -1), (0, 0, -1, 2), (0, 0, 1, 1)]


def _decompose(labels):
    cur = Counter(labels)
    for root in POSITIVE:
        nxt = Counter(cur)
        for key, n in cur.items():
            nxt[tuple(key[i] - root[i] for i in range(4)) + tuple(key[4:])] -= n
        cur = nxt
    return {key: n for key, n in cur.items() if n and all(c >= 0 for c in key[:4])}


def families_fast(total, vis) -> tuple[int, int]:
    """Net quark doublets (s, t) as in the R099 `families`, with vis the rational matrix
    (gi b1)[:, 6:12] PERM G rows^T (22 x 6) as Fractions."""
    lab: Counter = Counter()
    for q, n in total.items():
        qf = [_fr(t) for t in q]
        v = tuple(sum((x * vis[i][j] for i, x in enumerate(qf) if x), Fraction(0))
                  for j in range(len(vis[0])))
        lab[v] += n
        lab[tuple(-t for t in v)] -= n
    hw = _decompose({k: v for k, v in lab.items() if v})
    s = t = 0
    for key, n in hw.items():
        col = (key[2], key[3])
        if col not in ((1, 0), (0, 1)):
            continue
        sign = 1 if col == (1, 0) else -1
        ds, dt = key[0] + 1, key[1] + 1
        if ds == 2:
            s += sign * n * dt
        if dt == 2:
            t += sign * n * ds
    assert s % 2 == 0 and t % 2 == 0
    return s // 2, t // 2


def vis_matrix(g1, b1, perm, gcart, rows) -> list[list[Fraction]]:
    m = g1.inv() * b1[:, 6:12] * perm * gcart * rows.T
    return [[_fr(x) for x in m.row(i)] for i in range(m.rows)]


# ------------------------------------------------------------------ hidden neutrality


def coloured_hidden_content(weights: Counter, factors, colour: int, hidden) -> Counter:
    """{(colour labels, hidden dims tuple): multiplicity} for the left-handed (chirality +1)
    states with colour, decomposed under SU(3)_c x the hidden factors (indices `hidden`).
    A coloured state is hidden-neutral iff its hidden dims are all 1."""
    from strings4d.three_family_point import decompose
    col = factors[colour]
    # only colour triplets and antitriplets occur (asserted below), and none of their weights
    # has zero colour labels: dropping those weights drops exactly the colour singlets
    pos = Counter({k: 1 for k, v in weights.items()
                   if v > 0 and (col.dual @ np.array(k)).any()})
    facs = [factors[colour]] + [factors[h] for h in hidden]
    hw = decompose(pos, facs)
    out: Counter = Counter()
    for w, n in hw.items():
        lab = factors[colour].labels(w)
        assert lab in ((1, 0), (0, 1)), lab
        out[lab, tuple(factors[h].dim(w) for h in hidden)] += n
    return out


# ------------------------------------------------------------------ moment cuts (R115)
#
# If the net content of a class is exactly the SM one, its first moment is fixed:
#   Q: sum_i mult_i Y_i = 3 (1/6)          D: sum_i mult_i Y_i = 3 (-2/3) + 3 (1/3) = -1
#   L: sum_i mult_i Y_i = 3 (-1/2)         E: sum_i mult_i Y_i = 3 (1)
# (vector-like pairs and Y = 0 singlets cancel; for Q and D the sign of the R110 classes enters
# twice). These are linear in the coefficients c of Y, so they are added to the starting affine
# space before the search: four necessary conditions, often enough to cut the dimension by 4.

MOMENT_ONE = {"Q": Fraction(1, 2), "D": Fraction(-1), "L": Fraction(-3, 2), "E": Fraction(3)}
MOMENT_TWO = {"Q": Fraction(1, 12), "D": Fraction(5, 3), "L": Fraction(3, 4), "E": Fraction(3)}


def moment_cuts(base, cls, forms):
    """base with the four first-moment equations added (None if inconsistent)."""
    n = base.n
    aff = base
    for c, target in MOMENT_ONE.items():
        a = [Fraction(0)] * n
        for (cc, _, mult, _), f in zip(cls, forms, strict=True):
            if cc == c:
                a = [x + mult * y for x, y in zip(a, f, strict=True)]
        aff = aff.add(a, target)
        if aff is None:
            return None
    return aff


# ------------------------------------------------------------------ staged search (R115)
#
# The R110 search (three_family_point.search_hypercharge) branches on one free state at a time,
# all classes mixed. The staged search does the same branching class by class (Q, then D, then
# L, then E): stage C keeps every affine subspace on which all states of the classes done so far
# have fixed Y and those classes have exactly the SM net content. Every solution of the full
# problem restricts to one subspace of every stage, so the staged search is complete as well;
# the gain is that each stage deduplicates its output and its prune is exact on finished
# classes (a finished class must match the SM exactly, not just be coverable).


def _class_ok(cls, ys, c, finished: bool) -> bool:
    from strings4d.three_family_point import SM_NET, net_classes
    idx = [i for i in range(len(cls)) if cls[i][0] == c]
    fixed = [i for i in idx if ys[i] is not None]
    room = sum(cls[i][2] for i in idx if ys[i] is None)
    net = net_classes([cls[i] for i in fixed], [ys[i] for i in fixed])[c]
    want = SM_NET[c]
    miss = sum(abs(net.get(v, 0) - want.get(v, 0)) for v in set(net) | set(want))
    return miss == 0 if finished else miss <= room


def staged_search(cls, forms, base, order="QDLE", limit=10**6, log=None, fail_first=True,
                  width=8, prune=None):
    """All affine subspaces on which every state has fixed Y and the net content is exactly 3 SM
    families (same criterion as search_hypercharge). Returns (solutions, nodes per stage).
    fail_first: branch on the free state with the fewest consistent options among the `width`
    free states of largest multiplicity (else on the one of largest multiplicity); every choice
    is complete, fail-first makes much smaller trees.
    prune: optional predicate on an affine space; a node for which it is true is dropped with its
    whole subtree (R470: a lower bound on k_Y above the wanted range)."""
    from strings4d.three_family_point import TARGETS
    current = {base.key(): base}
    stats = []
    for c in order:
        idx = [i for i in range(len(cls)) if cls[i][0] == c]
        out, seen, nodes = {}, set(), [0]

        def rec(aff, c=c, idx=idx, out=out, seen=seen, nodes=nodes):
            k = aff.key()
            if k in seen:
                return
            seen.add(k)
            nodes[0] += 1
            if nodes[0] > limit:
                raise RuntimeError(f"stage {c}: node limit {limit}")
            if prune is not None and prune(aff):
                return
            ys = [aff.value(forms[i]) if cls[i][0] == c else None for i in range(len(cls))]
            free = [i for i in idx if ys[i] is None]
            if not _class_ok(cls, ys, c, not free):
                return
            if not free:
                out[k] = aff
                return
            def options(i):
                sign = cls[i][1]
                opts = [(forms[i], sign * t if c in "QD" else t)
                        for t in TARGETS[c] + ((Fraction(0),) if c == "E" else ())]
                for j in idx:
                    if j == i or (c in "QD" and cls[j][1] == sign):
                        continue
                    # vector-like pair (R, Y) + (Rbar, -Y): Y_i + Y_j = 0
                    opts.append(([x + y for x, y in zip(forms[i], forms[j], strict=True)],
                                 Fraction(0)))
                news = {}
                for a, b in opts:
                    new = aff.add(a, b)
                    if new is not None and new is not aff and new.key() not in seen \
                            and new.key() not in news and not (prune and prune(new)):
                        news[new.key()] = new
                return list(news.values())

            if fail_first:
                best = None
                for i in sorted(free, key=lambda j: (-cls[j][2], j))[:width]:
                    news = options(i)
                    if best is None or len(news) < len(best):
                        best = news
                    if len(best) <= 1:
                        break
            else:
                best = options(max(free, key=lambda j: (cls[j][2], -j)))
            for new in best:
                rec(new)

        for aff in current.values():
            rec(aff)
        stats.append((c, nodes[0], len(out)))
        if log:
            log(c, nodes[0], len(out), sorted({len(a.rows) for a in out.values()}))
        current = out
        if not current:
            break
    return list(current.values()), stats


def weight_matrix(g1, b1) -> list[list[Fraction]]:
    """(g1^-1 b1)[:, :24] as Fractions: the left momentum p of charge q is q . this."""
    assert b1[:, 24:].is_zero_matrix
    m = g1.inv() * b1[:, :24]
    return [[_fr(x) for x in m.row(i)] for i in range(m.rows)]


def chiral_weights_fast(total, wm) -> Counter:
    """three_family_point.chiral_weights with the precomputed weight_matrix."""
    from strings4d.three_family_point import SCALE
    lab: Counter = Counter()
    for q, n in total.items():
        qf = [_fr(t) for t in q]
        p = [sum((x * wm[i][j] for i, x in enumerate(qf) if x), Fraction(0)) for j in range(24)]
        assert all((x * SCALE).denominator == 1 for x in p)
        key = tuple(int(x * SCALE) for x in p)
        lab[key] += n
        lab[tuple(-x for x in key)] -= n
    out = Counter({k: v for k, v in lab.items() if v})
    assert set(out.values()) <= {1, -1}
    return out


_RHO_ORBITS: dict = {}


def _rho_signs(fac) -> dict:
    """{Dynkin labels of rho - w rho: sign(w)} over the Weyl group of one simple factor (BFS on
    the regular orbit of rho; the BFS depth is the length of w)."""
    simple = [np.array(r) for r in fac.simple]
    cart = tuple(tuple(int(2 * (a @ LF_ @ b) // (b @ LF_ @ b)) for b in simple) for a in simple)
    if cart in _RHO_ORBITS:
        return _RHO_ORBITS[cart]
    r = len(simple)
    rho = tuple([1] * r)
    seen = {rho: 0}
    frontier = [rho]
    while frontier:
        nxt = []
        for lam in frontier:
            for i in range(r):
                if lam[i] == 0:
                    continue
                new = tuple(lam[j] - lam[i] * cart[i][j] for j in range(r))
                if new not in seen:
                    seen[new] = seen[lam] + 1
                    nxt.append(new)
        frontier = nxt
    out = {tuple(1 - x for x in lam): (-1) ** d for lam, d in seen.items()}
    _RHO_ORBITS[cart] = out
    return out


def hidden_singlet_count(weights: Counter, factors, colour: int, hidden) -> tuple[int, int]:
    """(coloured left-handed states, those in hidden singlets) for the chirality +1 weights.

    Every coloured irrep is a 3 or a 3b of SU(3)_c (asserted with a colour-only decomposition),
    so the weights with colour labels (1, 0) (resp. (0, 1)) carry exactly one copy of the hidden
    character of each (3, H) (resp. (3b, H)). The number of hidden singlets in a character with
    weight multiplicities m is sum_w sign(w) m(rho - w rho) (Weyl character formula at lambda =
    0); for a product of orthogonal factors the indicator factorises, so each weight contributes
    the product over hidden factors of the sign attached to its labels (0 if none)."""
    from strings4d.three_family_point import decompose
    col = factors[colour]
    pos = [k for k, v in weights.items() if v > 0]
    hw = decompose(Counter({k: 1 for k in pos}), [col])
    assert {col.labels(w) for w in hw} <= {(0, 0), (1, 0), (0, 1)}
    signs = [_rho_signs(factors[h]) for h in hidden]
    total = singlets = 0
    for k in pos:
        lab = col.labels(k)
        if lab == (0, 0):
            continue
        total += 1
        if lab not in ((1, 0), (0, 1)):
            continue
        s = 1
        for h, sg in zip(hidden, signs, strict=True):
            s *= sg.get(factors[h].labels(k), 0)
            if not s:
                break
        singlets += 3 * s
    assert 0 <= singlets <= total
    return total, singlets

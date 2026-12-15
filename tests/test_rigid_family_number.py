"""Where the family number of the rigid A8^3 Z6-II models comes from (notes/rigid-family-number.md).

opus-5.5-high, 2026-12-15. Exact arithmetic throughout.

1. The net chiral content N = P - conj(P) of a class, a virtual representation of the string-scale
   group G = SU(7) x SU(6)_1 x SU(6)_2 x SU(2)_1 x SU(2)_2 x SU(2)_3 (summed over the U(1)
   charges), fixes the family number of every vacuum: vevs only project the charges linearly, so
   for any subgroup SU(3) x SU(2) of G the net content under it is the restriction of N. The family
   number is the multiplicity n of (3, 2) in that restriction, independent of the vevs and of the
   hypercharge. Embeddings are enumerated as all tuples of SU(3) x SU(2) representations of
   dimensions 7, 6, 6, 2, 2, 2 (one per factor; every homomorphism up to conjugation).
2. Class V: N lives in SU(7) x SU(2)^3 (both SU(6) are vector-like). Over all 256 embeddings the
   coloured content is exactly n families only for n = +-2: no class-V vacuum has 1 or 3 families.
3. Class VII: regular embeddings give n = 1 or 4; with a diagonal weak SU(2) every n from 1 to 12
   occurs, n = 3 included (e.g. 3 = 1 + 2 from two sectors).
4. The twelve shifts of each class are one model: they differ by d with d/6 in I* (I the invariant
   lattice), and a shift is only defined modulo the projection of the Narain lattice, which is I*.
"""

import itertools
from collections import Counter
from fractions import Fraction as F
from functools import cache, lru_cache

import sympy as sp

from test_rigid_non_chiral import _rigid_model

_A_V = (2, 4, 2, 5, 4) + (0,) * 6 + (1, 2, 3, 4, 5, 0, 0, 1, 4, 0, 0)
_A_VII = (2, 4, 2, 2, 4, 0, 0, 0, 0, 0, 3, 5, 4, 3, 2, 1, 0, 0, 0, 4, 2, 0)
_DIMS = (7, 6, 6, 2, 2, 2)  # SU(7), SU(6)_a, SU(6)_b, SU(2)_a, SU(2)_b, SU(2)_c


# ------------------------------------------------------------------ the model and its group
@lru_cache(maxsize=1)
def _model():
    from strings4d.niemeier_a8_model import ORTHO, roots_orthogonal
    from strings4d.z6ii_chirality import invariant_basis

    m, sh = _rigid_model()
    b1, g1 = invariant_basis(sh, 1)
    gi = g1.inv()
    gi = [[F(int(gi[i, j].p), int(gi[i, j].q)) for j in range(22)] for i in range(22)]
    B = b1[:, :24] * ORTHO  # positive roots as charges, as test_rigid_non_chiral._root_charges
    E = sp.eye(27)
    pairs = roots_orthogonal(m.ku, m.kw)
    pos = [tuple(int(x) for x in B * (E.row(i) - E.row(j)).T) for i, j in pairs]
    return sh, gi, pos


def _ip(x, y, gi):
    return sum(x[i] * gi[i][j] * y[j] for i in range(22) for j in range(22) if x[i] and y[j])


@lru_cache(maxsize=1)
def _chains():
    """Simple roots of each simple factor, ordered along its Dynkin chain, factors sorted as
    SU(7), SU(6), SU(6), SU(2)^3 (the two SU(6) and three SU(2) in a fixed order)."""
    _, gi, pos = _model()
    simple = [r for r in pos if not any(tuple(x - y for x, y in zip(r, s, strict=True)) in set(pos)
                                        for s in pos)]
    adj = {s: [t for t in simple if t != s and _ip(s, t, gi)] for s in simple}
    seen, chains = set(), []
    for s in sorted(simple):
        if s in seen:
            continue
        comp, todo = {s}, [s]
        while todo:
            x = todo.pop()
            for t in adj[x]:
                if t not in comp:
                    comp.add(t)
                    todo.append(t)
        seen |= comp
        end = min(t for t in comp if len(adj[t]) <= 1)
        chain = [end]
        while len(chain) < len(comp):
            chain.append(next(t for t in adj[chain[-1]] if t not in chain))
        chains.append(tuple(chain))
    chains.sort(key=lambda c: (-len(c), c))
    assert [len(c) + 1 for c in chains] == list(_DIMS)
    return tuple(chains)


@lru_cache(maxsize=16)
def _sector(a, k):
    """shift_counts of the g^-k sector of the central shift a, with the model built once."""
    from strings4d.niemeier_e6_shift import shift_counts

    return shift_counts(_model()[0], a, k)


@lru_cache(maxsize=4)
def _fields(a):
    """{(q, t): n} massless left-handed twisted fields of the central shift a (as _rigid_fields)."""
    from strings4d.z6ii_flat import left_handed_with_r

    lh = left_handed_with_r({k: _sector(a, k) for k in (1, 2, 3)})
    out = Counter()
    for (q, t, _), n in lh.items():
        out[(tuple(F(int(x.p), int(x.q)) for x in q), int(t))] += n
    return out


def _labels(q):
    _, gi, _ = _model()
    return tuple(tuple(int(_ip(q, a, gi)) for a in ch) for ch in _chains())


def _read_irreps(weights):
    """{Dynkin labels: n} of a signed weight multiset {q: n} that is a sum of irreps of the
    semisimple part of G with every factor minuscule (Lambda^k of SU(N)): the irreps are read
    off from the dominant weights, and the dimension count is checked."""
    dom, total = Counter(), 0
    for q, n in weights.items():
        if not n:
            continue
        lab = _labels(q)
        total += n
        if all(x >= 0 for part in lab for x in part):
            assert all(sum(part) <= 1 for part in lab), lab  # minuscule
            dom[lab] += n
    assert sum(n * _dim(lab) for lab, n in dom.items()) == total
    return {lab: n for lab, n in dom.items() if n}


def _net_irreps(fields, sector=None):
    """{Dynkin labels per factor: n}: the net chiral content N = P - conj(P) of the twist-`sector`
    fields (all if None) as a virtual representation of the semisimple part of G, summed over
    the U(1) charges. Conjugate pairs appear with opposite signs."""
    net = Counter()
    for (q, t), n in fields.items():
        if sector is None or t == sector:
            net[q] += n
            net[tuple(-x for x in q)] -= n
    return _read_irreps(net)


def _content_irreps(fields):
    """{Dynkin labels: n}: all massless left-handed twisted fields (not only the net ones)."""
    p = Counter()
    for (q, _), n in fields.items():
        p[q] += n
    return _read_irreps(p)


def _fund(part):
    """k for the label of Lambda^k (0 for the trivial representation)."""
    return part.index(1) + 1 if sum(part) else 0


def _dim(lab):
    from math import comb

    return int(sp.prod([comb(len(p) + 1, _fund(p)) for p in lab]))


# ------------------------------------------------------------------ SU(3) x SU(2) characters
def _su3_weights(p, q):
    """Weights (a1, a2) of the SU(3) irrep with Dynkin labels (p, q), from Gelfand-Tsetlin
    patterns of the partition (p + q, q, 0)."""
    l1, l2, l3 = p + q, q, 0
    out = []
    for m1 in range(l2, l1 + 1):
        for m2 in range(l3, l2 + 1):
            for x in range(m2, m1 + 1):
                c = (x, m1 + m2 - x, l1 + l2 + l3 - m1 - m2)
                out.append((c[0] - c[1], c[1] - c[2]))
    return out


_SU3 = ((0, 0), (1, 0), (0, 1), (2, 0), (0, 2))  # SU(3) irreps of dimension <= 7
_IRR = [(c, k) for c in _SU3 for k in range(1, 8) if len(_su3_weights(*c)) * k <= 7]


def _irrep_weights(c, k):
    return [(x, y, t) for x, y in _su3_weights(*c) for t in range(k - 1, -k, -2)]


def _reps(d, start=0):
    """Every representation of SU(3) x SU(2) of dimension d, as a tuple of irreps (c, k)."""
    if d == 0:
        yield ()
        return
    for i in range(start, len(_IRR)):
        c, k = _IRR[i]
        dd = len(_su3_weights(*c)) * k
        if dd <= d:
            for rest in _reps(d - dd, i):
                yield (_IRR[i], *rest)


def _peel(char):
    """Signed multiplicities of SU(3) x SU(2) irreps (a1, a2, 2T3) in a virtual character."""
    dom = Counter({w: n for w, n in char.items() if n and min(w) >= 0})
    out = Counter()
    while dom:
        top = max(dom, key=lambda w: w[0] + w[1] + w[2])
        c = dom[top]
        out[top] += c
        for w in _irrep_weights(top[:2], top[2] + 1):
            if min(w) >= 0:
                dom[w] -= c
        dom = Counter({w: n for w, n in dom.items() if n})
    return out


@cache
def _restricted_irrep(lab, emb):
    """Peeled restriction of the G-irrep `lab` to SU(3) x SU(2), embedded by the representations
    emb[f] of the fundamental of each factor f (only the factors lab uses matter)."""
    char = Counter({(0, 0, 0): 1})
    for f, part in enumerate(lab):
        k = _fund(part)
        if not k:
            continue
        ws = [w for c, kk in emb[f] for w in _irrep_weights(c, kk)]
        wedge = Counter(tuple(sum(ws[i][j] for i in sub) for j in range(3))
                        for sub in itertools.combinations(range(len(ws)), k))
        new = Counter()
        for a, m in char.items():
            for b, n in wedge.items():
                new[tuple(x + y for x, y in zip(a, b, strict=True))] += m * n
        char = new
    return tuple(sorted(_peel(char).items()))


# One family, as a virtual SU(3) x SU(2) representation minus its conjugate (leptons are real
# under SU(3) x SU(2) and drop out): (3,2) - (3b,2) + 2 (3b,1) - 2 (3,1).
_FAMILY = {(1, 0, 1): 1, (0, 1, 1): -1, (0, 1, 0): 2, (1, 0, 0): -2}


def _family_number(net, emb):
    """(n, family_type): n = multiplicity of (3, 2) in the restriction of the net content; family
    type iff the whole coloured restriction is n times one family (nothing else coloured)."""
    tot = Counter()
    for lab, m in net.items():
        used = tuple(emb[f] if _fund(p) else () for f, p in enumerate(lab))
        for w, c in _restricted_irrep(lab, used):
            tot[w] += m * c
    n = tot.get((1, 0, 1), 0)
    assert tot.get((0, 1, 1), 0) == -n
    coloured = {w: c for w, c in tot.items() if c and (w[0] or w[1])}
    return n, bool(n) and coloured == {w: n * c for w, c in _FAMILY.items()}


def _blocked_factors(content, emb):
    """Factors that the embedding touches but that no SM-preserving vev can break: no massless
    field charged under the factor has an SU(3) x SU(2) singlet component. Such a factor stays
    unbroken in every vacuum that keeps SU(3) x SU(2), so the low-energy group is larger than the
    Standard Model, unless the factor is an SU(2) that is itself the whole weak SU(2)."""
    trivial = {((0, 0), 1)}
    blocked = []
    for f, rep in enumerate(emb):
        if set(rep) <= trivial:
            continue
        if f >= 3 and rep == (((0, 0), 2),) and all(
                k == 1 for g, r in enumerate(emb) if g != f for _, k in r):
            continue  # the weak SU(2) is this whole factor
        ok = False
        for lab in content:
            if _fund(lab[f]):
                used = tuple(emb[g] if _fund(p) else () for g, p in enumerate(lab))
                if dict(_restricted_irrep(lab, used)).get((0, 0, 0), 0) > 0:
                    ok = True
                    break
        if not ok:
            blocked.append(f)
    return blocked


def _embeddings(net):
    """Every embedding of SU(3) x SU(2) in the factors that the net content uses."""
    used = {f for lab in net for f, p in enumerate(lab) if _fund(p)}
    opts = [list(_reps(d)) if f in used else [((((0, 0), 1),) * d)] for f, d in enumerate(_DIMS)]
    return itertools.product(*opts)


def _name(lab):
    """'(21b,1,1,2,1,1)' style name (b = conjugate: Lambda^k with k > N/2)."""
    from math import comb

    out = []
    for p, d in zip(lab, _DIMS, strict=True):
        k = _fund(p)
        out.append("1" if not k else f"{comb(d, k)}{'b' if k > d // 2 else ''}")
    return "(" + ",".join(out) + ")"


# ------------------------------------------------------------------ tests
def _trivial(d):
    return (((0, 0), 1),) * d


def _emb(**kw):
    """Embedding with the given factor representations (keys f0..f5), trivial elsewhere."""
    return tuple(kw.get(f"f{f}", _trivial(d)) for f, d in enumerate(_DIMS))


def test_class_v_net_chiral_content_lives_in_su7_and_the_su2s():
    """Class V: N = 21b + (21b, 2_3) + 35 + 7 + (7, 2_1, 2_2) + (7, 2_3) under
    SU(7) x SU(2)_1 x SU(2)_2 x SU(2)_3 (SU(2)_3 is the SU(2)_a of R025), nothing chiral under
    either SU(6). Sector g^1 (t = 1) carries (21b, 2_3) + (7, 2_3) and g^2 (t = 2) the rest; the
    SU(6) sextets of g^1 and g^3 cancel between the sectors. SU(7) anomaly, with A(7) = 1,
    A(35) = 2, A(21b) = -3: -3 - 6 + 2 + 1 + 4 + 2 = 0."""
    f = _fields(_A_V)
    assert sum(f.values()) == 420
    net = _net_irreps(f)
    pos = {_name(lab): n for lab, n in net.items() if n > 0}
    if "(21,1,1,1,1,1)" in pos:  # fix the overall orientation
        pos = {_name(lab): -n for lab, n in net.items() if n < 0}
    assert pos == {"(21b,1,1,1,1,1)": 1, "(21b,1,1,1,1,2)": 1, "(35,1,1,1,1,1)": 1,
                   "(7,1,1,1,1,1)": 1, "(7,1,1,2,2,1)": 1, "(7,1,1,1,1,2)": 1}
    anomaly = {1: 1, 2: 3, 3: 2, 4: -2, 5: -3, 6: -1}  # A(Lambda^k) of SU(7)
    assert sum(n * anomaly[_fund(lab[0])] * (_dim(lab) // _dim((lab[0],)))
               for lab, n in net.items() if _fund(lab[0])) == 0
    names = {t: {_name(lab) for lab, n in _net_irreps(f, t).items() if n > 0} for t in (1, 2, 3, 4)}
    assert {x for x in names[1] if not x.startswith("(1,")} in (
        {"(21b,1,1,1,1,2)", "(7,1,1,1,1,2)"}, {"(21,1,1,1,1,2)", "(7b,1,1,1,1,2)"})
    assert names[4] == set()
    assert all(x.startswith("(1,") for x in names[3])  # g^3: only SU(6) sextets


def test_class_v_family_number_is_two_for_every_embedding():
    """All 256 embeddings of SU(3) x SU(2) in SU(7) x SU(2)^3 (every choice of representations of
    dimensions 7, 2, 2, 2; the SU(6) factors carry no net chirality): the coloured net content is
    exactly n families only for n = +-2 (five embeddings each sign). A (3, 2) multiplicity of 3
    does occur (6 embeddings), always with other coloured chiral states. So whatever the vevs and
    the hypercharge, a class-V vacuum carries 0 or 2 families, never 1 or 3."""
    net = _net_irreps(_fields(_A_V))
    stats, fam = Counter(), Counter()
    for emb in _embeddings(net):
        n, ok = _family_number(net, emb)
        stats[abs(n)] += 1
        if ok:
            fam[n] += 1
    assert sum(stats.values()) == 256
    assert fam == {2: 5, -2: 5}
    assert stats == {0: 184, 1: 4, 2: 38, 3: 6, 4: 10, 5: 2, 6: 4, 7: 4, 8: 4}


def test_class_v_family_number_by_sector():
    """Where the 2 comes from, embedding by embedding (n_t = (3, 2) multiplicity of sector g^t):
    - Georgi-Glashow (7 = 3b + 2 + 1 + 1): n = m3 - m5 with m_k the net number of Lambda^k of
      SU(7), counted with SU(2) dimensions: 1 - (1 + 2) = -2. The two 10s of SU(5) both come from
      the SU(2)_3 doublet (21b, 2_3) of g^1 (n_1 = 2, n_2 = 0); the 35 and the 21b of g^2 cancel;
    - colour in SU(7) (7 = 3 + 4 x 1), weak = SU(2)_2: n = 2 = dim 2_1, all from (7, 2_1, 2_2)
      in g^2: the other SU(2) acts as a family symmetry.
    The count is sector by sector, not forced by anomalies: 3 x 21b + 9 x 7 is anomaly-free and
    gives 3 Georgi-Glashow families."""
    f = _fields(_A_V)
    gg = _emb(f0=(((0, 1), 1), ((0, 0), 2), ((0, 0), 1), ((0, 0), 1)))
    by_sector = [_family_number(_net_irreps(f, t), gg)[0] for t in (1, 2, 3, 4)]
    n, ok = _family_number(_net_irreps(f), gg)
    assert ok and abs(n) == 2 and sum(by_sector) == n
    assert [abs(x) for x in by_sector] == [2, 0, 0, 0]
    wc = _emb(f0=(((1, 0), 1),) + _trivial(4), f4=(((0, 0), 2),))
    by_sector = [_family_number(_net_irreps(f, t), wc)[0] for t in (1, 2, 3, 4)]
    n, ok = _family_number(_net_irreps(f), wc)
    assert ok and abs(n) == 2 and [abs(x) for x in by_sector] == [0, 2, 0, 0]
    triv = ((0,) * 5, (0,) * 5, (0,), (0,), (0,))
    lam = [tuple(int(i == k) for i in range(6)) for k in range(6)]  # Lambda^(k+1) of SU(7)
    toy = {(lam[4], *triv): 3, (lam[1], *triv): -3, (lam[0], *triv): 9, (lam[5], *triv): -9}
    assert 3 * -3 + 9 * 1 == 0  # 3 x 21b + 9 x 7 (minus conjugates) is anomaly-free
    n, ok = _family_number(toy, gg)
    assert ok and abs(n) == 3


def test_class_vii_family_numbers():
    """Class VII, all 147456 embeddings of SU(3) x SU(2) in G. Regular embeddings (colour one
    triplet of one factor, weak one root SU(2) or a whole SU(2) factor) give n = 1 (12, colour and
    weak in the two SU(6), from the bifundamental of g^1: the survey's one family) or n = 4 (6,
    colour in SU(7), weak an SU(2) factor). Family-type content occurs for every |n| from 1 to 12
    once diagonal or non-regular embeddings are allowed; |n| = 3 occurs 628 times."""
    f = _fields(_A_VII)
    assert sum(f.values()) == 444
    net = _net_irreps(f)
    regular, fam, total = Counter(), Counter(), 0
    simple = {((1, 0), 1), ((0, 1), 1), ((0, 0), 2)}
    for emb in _embeddings(net):
        total += 1
        n, ok = _family_number(net, emb)
        if not ok:
            continue
        fam[abs(n)] += 1
        pieces = [p for r in emb for p in r if p != ((0, 0), 1)]
        if sorted(p[1] for p in pieces) == [1, 2] and set(pieces) <= simple:
            regular[abs(n)] += 1
    assert total == 147456
    assert regular == {1: 12, 4: 6}
    assert set(fam) == set(range(1, 13)) and fam[3] == 628


def test_class_vii_three_families_with_a_diagonal_weak_su2():
    """The simplest three-family embeddings of class VII (index level, no vacuum constructed):
    - colour = triplet of SU(7), weak = diagonal of a root SU(2) of SU(6)_2 and the factor
      SU(2)_1: n = 3 = 1 (g^1) + 2 (t = 4 sector: (7b, 2_1, 2_3), where SU(2)_3 acts as a family
      doublet). Every factor it touches has a field with a Standard-Model-singlet component, so
      vevs could in principle break it to the diagonal.
    - colour = triplet of SU(6)_1, weak = SU(2) x 1_3 in SU(6)_2 (6_2 = (2, 3_F)): the three
      families are a triplet of the commutant SU(3)_F, all from the bifundamental of SU(6)_1 x
      SU(6)_2 in g^1. Alone it is blocked: no massless field charged under SU(6)_2 has a
      Standard-Model singlet, so SU(6)_2 would stay unbroken; with the weak SU(2) also diagonal
      in SU(2)_1 the (20_2, 2_1) field supplies singlets (an SU(3)_F octet)."""
    f = _fields(_A_VII)
    net, content = _net_irreps(f), _content_irreps(f)
    d2 = (((0, 0), 2),)
    e1 = _emb(f0=(((1, 0), 1),) + _trivial(4), f2=d2 + _trivial(4), f3=d2)
    n, ok = _family_number(net, e1)
    assert ok and abs(n) == 3
    assert [abs(_family_number(_net_irreps(f, t), e1)[0]) for t in (1, 2, 3, 4)] == [1, 0, 0, 2]
    assert _blocked_factors(content, e1) == []
    e2 = _emb(f1=(((1, 0), 1),) + _trivial(3), f2=d2 * 3)
    n, ok = _family_number(net, e2)
    assert ok and abs(n) == 3
    assert [abs(_family_number(_net_irreps(f, t), e2)[0]) for t in (1, 2, 3, 4)] == [3, 0, 0, 0]
    assert _blocked_factors(content, e2) == [2]
    e3 = _emb(f1=(((1, 0), 1),) + _trivial(3), f2=d2 * 3, f3=d2)
    assert _family_number(net, e3) == (n, True) and _blocked_factors(content, e3) == []


def test_central_shifts_are_defined_modulo_the_dual_invariant_lattice():
    """The 12 shifts of each class are one model. A shift s = a/6 (I-coordinates) and s + h with
    h in I* define the same orbifold: on the Narain lattice exp(2 pi i lambda.p) = 1, and
    conjugating by the translation exp(2 pi i mu.p) moves the shift by (1 - g)mu, which removes
    the non-invariant part of lambda; the projection of the unimodular lattice onto the invariant
    plane is I*. So s ~ s + h for h in I*, i.e. a ~ a + d with d.g1 = 0 mod 6. These d form a
    group of order 12 = |I*/I| = det g1 (generated by e of order 6 and f of order 2), all central
    and preserving level matching; class V is a + {k e + j f}. Check: a + e and a + f have
    exactly the same massless fields as a in sector g^2 (all sectors: scratch log)."""
    from strings4d.z6ii_chirality import invariant_basis

    sh, _, _ = _model()
    g1 = invariant_basis(sh, 1)[1]
    assert g1.det() == 12
    e = sp.zeros(22, 1)
    e[17], e[20] = 1, 2
    fv = sp.zeros(22, 1)
    fv[18] = 3
    group = set()
    for k in range(6):
        for j in range(2):
            d = k * e + j * fv
            assert all(x % 6 == 0 for x in g1 * d)  # d/6 in I*
            assert all(sum(r[i] * d[i] for i in range(22)) % 6 == 0 for r in _model()[2])  # central
            group.add(tuple(int(x) % 6 for x in d))
    assert len(group) == 12
    a = sp.Matrix(_A_V)
    members = {tuple(int(x) % 6 for x in a + sp.Matrix(d)) for d in group}
    assert all((sp.Matrix([m]) * g1 * sp.Matrix(m))[0] % 12 == 0 for m in members)  # level matched
    assert (2, 4, 2, 5, 4, 0, 0, 0, 0, 0, 0, 1, 2, 3, 4, 5, 0, 5, 4, 4, 4, 0) in members
    base = _sector(_A_V, 2)
    for d in (e, fv):
        assert _sector(tuple(int(x) % 6 for x in a + d), 2) == base

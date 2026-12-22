"""Can the late F-terms of the orbit 5 supports be absorbed, and what protects the proton there?

Four supports: dot's 19 and 22 vevs (translated to our labels) and directions I and II (R6027).
* `translate`: dot's fixtures (branch dot, opus_e6_monodromy4_SM_D7.py and _SM_D.py) times MAP. MAP
  was solved outside this script from dot's massless table, regenerated with its scripts: it sends
  all 376 states (gauge charges, sector, H, and right-moving momentum up to an isometry of A2 + D4
  that respects the picture changes) to data/e6_orbit5_labels.json with equal multiplicities.
  There are six such maps (the permutations of the three theta^1 copies); one is used.
* `couplings`: monomials allowed by all the labels, with their coefficient in a random
  SU(3)^5-invariant superpotential (mod PRIME). Invariant tensors are sums of index contractions
  (delta and epsilon) with random coefficients, symmetrised over equal multiplets, so a zero means
  that every invariant vanishes on that component, and Ward identities hold automatically.
* `repair`: F-terms of degree 7 (6 for 22 vevs) and mass matrix of the SM-neutral components up to
  degree 5, at random vevs on the support. "structural": maximum matching of the allowed entries;
  "invariant": rank with the random superpotential. The question is linear: M delta = -F.
* `distance`: overlap with the D-flat supports of R6026 that leave exactly three families.
Limits: selection rules and gauge invariance are necessary conditions only. String coefficients are
not random numbers: extra zeros (or relations) of the CFT are not seen. Terms quadratic in the
corrections and degrees above the first F-term are not treated. Ranks are probabilistic mod PRIME.
Run: PYTHONPATH=src python agents/opus-5.5-high/scripts/e6_orbit5_repair.py [distance|up]
"""

import itertools
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from functools import cache
from hashlib import blake2b
from math import comb

import e6_orbit5_family_vacuum as fv
import e6_orbit5_flat_vacuum as fl
import e6_orbit5_yukawa_degree as yd
import networkx as nx
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

PRIME, TERMS = 2**61 - 1, 6
# (sector, 6 (r + 1/2) - 3 of the four fermion planes, 3 q, |vev|^2), copied from dot
U1, U2, T1, T3 = (0, (0, -1, 0)), (0, (0, 0, -1)), (1, None), (3, None)
DOT = {
    "dot19": [(U1, "0 0 0 0 0 0 0 0 0 -3 6 0 0 0", 2), (U1, "0 0 0 0 0 0 0 0 0 6 -3 0 0 0", 2),
              (U2, "0 3 -3 0 -3 -3 -6 0 0 0 0 0 0 0", 2), (U1, "-3 0 0 0 0 0 0 0 0 0 0 3 6 3", 18),
              ((0, (-1, 0, 0)), "3 0 0 0 0 0 0 0 0 0 0 -3 0 0", 2),
              (U1, "3 0 0 0 0 0 0 0 0 0 0 0 0 -3", 14), (U1, "0 0 0 0 0 0 0 0 0 0 0 -3 -3 -3", 6),
              (U1, "0 0 0 0 0 0 0 0 0 0 0 -3 -3 3", 8), (U1, "0 0 0 0 0 0 0 0 0 -3 -3 0 0 0", 9),
              (T1, "0 -2 1 0 2 1 3 1 1 1 -2 0 -2 -1", 9),
              (T1, "0 -2 1 0 2 1 3 1 1 -2 1 0 -2 -1", 9),
              (T1, "0 -2 1 0 2 1 0 1 -2 1 1 0 -2 -1", 18),
              (T1, "0 -2 1 0 2 1 3 1 1 1 1 0 -2 -1", 2),
              (T1, "0 1 -2 0 -1 -2 -3 1 1 1 1 0 1 2", 10),
              (T3, "0 3 -3 0 -3 -3 -3 -3 0 0 0 0 0 0", 16),
              (T3, "0 3 -3 0 -3 -3 -3 0 3 0 0 0 0 0", 2),
              (T3, "0 3 -3 0 -3 -3 -6 0 0 0 0 0 0 0", 2),
              (T3, "3 0 0 0 0 0 0 0 0 0 0 -3 0 0", 2), (T3, "0 0 3 0 0 3 3 0 0 0 0 0 0 0", 16)],
    "dot22": [(U1, "0 0 0 0 0 0 0 0 0 -3 6 0 0 0", 1), (U1, "0 0 0 0 0 0 0 0 0 6 -3 0 0 0", 1),
              (U1, "0 0 0 0 0 0 0 0 0 0 0 -3 0 0", 5), (U1, "-3 0 0 0 0 0 0 0 0 0 0 3 0 -3", 2),
              (U1, "-3 0 0 0 0 0 0 0 0 0 0 3 0 3", 3), (U1, "3 0 0 0 0 0 0 0 0 0 0 0 -3 -3", 5),
              (U2, "0 -3 0 0 3 0 3 0 0 0 0 0 0 0", 1), (U2, "0 0 0 0 0 0 0 0 0 0 0 0 -3 -3", 1),
              (U1, "0 0 0 0 0 0 0 0 0 -3 -3 0 0 0", 1),
              (T1, "0 -2 1 0 2 1 0 1 -2 1 -2 0 1 -1", 6),
              (T1, "0 1 -2 0 -1 -2 -3 1 1 1 -2 0 1 -1", 1),
              (T1, "0 1 -2 0 -1 -2 -3 1 1 1 1 0 1 -1", 1),
              (T1, "0 -2 1 0 2 1 0 1 -2 -2 1 0 1 2", 1),
              (T1, "0 1 -2 0 -1 -2 -3 1 1 -2 1 0 1 2", 6),
              (T1, "0 -2 1 0 2 1 0 1 -2 1 1 0 1 2", 6),
              (T3, "0 3 -3 0 -3 -3 -3 -3 0 0 0 0 0 0", 6),
              (T3, "0 0 0 0 0 0 0 -3 -3 0 0 0 0 0", 1), (T3, "0 3 0 0 -3 0 0 0 3 0 0 0 0 0", 8),
              (T3, "0 0 0 0 0 0 0 0 0 0 0 0 -3 -3", 1), (T3, "0 -3 0 0 3 0 3 0 0 0 0 0 0 0", 6),
              (T3, "0 0 3 0 0 3 3 0 0 0 0 0 0 0", 6), (T3, "0 -3 3 0 3 3 3 0 -3 0 0 0 0 0", 1)]}
# six times the map q -> (Dynkin labels of A, B, C, D, E; four U(1)); dot's group 0 is E, 1 A, 2 B
# (conjugated), 3 C (conjugated), 4 D
MAP = np.array([[int(x) for x in row.split()] for row in (
    "0 0 6 -6 -6 6 0 0 0 0 0 0 0 0", "0 0 0 0 0 0 -6 0 0 0 0 0 0 0",
    "0 0 6 0 0 -6 0 0 0 0 0 0 0 0", "0 -6 0 -6 0 6 -6 0 0 0 0 0 0 0",
    "0 0 0 -6 0 0 0 0 0 0 0 0 0 0", "0 6 0 6 6 0 0 0 0 0 0 0 0 0",
    "6 0 0 0 0 0 0 0 0 0 0 6 -6 12", "0 0 0 0 0 0 0 0 0 0 0 -6 12 -6",
    "6 0 0 0 0 0 0 0 0 0 0 6 0 0", "0 0 0 0 0 0 0 0 0 0 0 -6 0 0",
    "0 6 3 0 3 -6 3 6 -3 0 0 0 0 0", "0 0 0 0 0 0 0 -3 -3 0 0 0 0 0",
    "0 0 0 0 0 0 0 0 0 2 4 0 0 0", "0 0 0 0 0 0 0 0 0 4 2 0 0 0")])
# dot's repair channels: (source, column that absorbs it), by number in its list of singlets
CHANNEL = {57: (T1, "0 1 1 0 -1 1 0 1 1 1 -2 0 1 -1"), 74: (T1, "0 -2 1 0 2 1 3 1 1 -2 1 0 1 2"),
           61: (T1, "0 1 1 0 -1 1 0 1 1 -2 1 0 1 -1"), 70: (T1, "0 -2 1 0 2 1 3 1 1 1 -2 0 1 2"),
           100: (T3, "0 0 0 0 0 0 0 0 0 0 0 0 3 0"), 91: (T3, "0 0 0 0 0 0 0 0 0 0 0 3 0 -3")}


def translate(field):
    """State of `fl.neutral` with the charges, sector and H of a field (label, 3 q) of dot."""
    (sector, h), text = field
    c = [Fr(int(t), 18) for t in MAP @ np.array(list(map(int, text.split())))]
    assert c[2] == 0 and not any(c[4:6]) and all(t.denominator == 1 for t in c[:10])
    small = (c[0], c[1], c[2] + 2 * c[3], *c[6:])
    hit = [s for s in fl.neutral() if s["sector"] == sector and s["small"] == small
           and (h is None or list(s["v"][17:20]) == [fl.DEN * x for x in h])]
    assert len(hit) == 1
    return hit[0]


def support(name):
    if name in fl.VACUA:
        return fl.vacuum(name)
    return [(translate(x[:2]), x[2]) for x in DOT[name]]


# ------------------------------------------------------------ components and invariant tensors

@cache
def basis(rep):
    """[(weight, [(coefficient, upper indices, lower indices)])] of 1, 3, 3b, 6b, 6 or 8."""
    w = [(1, 0), (-1, 1), (0, -1)]

    def weight(up, low):
        return tuple(sum(w[i][k] for i in up) - sum(w[i][k] for i in low) for k in (0, 1))
    if rep == (1, 1):
        out = [(weight((i,), (j,)), [(1, (i,), (j,))])
               for i, j in itertools.permutations(range(3), 2)]
        return out + [((0, 0), [(1, (0,), (0,)), (-1, (1,), (1,))]),
                      ((0, 0), [(1, (0,), (0,)), (1, (1,), (1,)), (-2, (2,), (2,))])]
    n = sum(rep)
    assert n < 3 and 0 in rep
    out = []
    for ix in itertools.combinations_with_replacement(range(3), n):
        terms = [(1, x, ()) if rep[0] else (1, (), x) for x in sorted(set(
            itertools.permutations(ix)))]
        out.append((weight(ix, ()) if rep[0] else weight((), ix), terms))
    return out


@cache
def random_number(*key):
    return int.from_bytes(blake2b(repr(key).encode(), digest_size=8).digest(), "big") % PRIME


def contractions(ups, lows):
    """Nonzero complete contractions of boxes [(slot, position, index)]: (label, sign)."""
    if len(ups) > len(lows):
        first, rest = ups[0], ups[1:]
        for i, j in itertools.combinations(range(len(rest)), 2):
            a = (first[2], rest[i][2], rest[j][2])
            if len(set(a)) == 3:
                sign = 1 if a in ((0, 1, 2), (1, 2, 0), (2, 0, 1)) else -1
                left = [x for k, x in enumerate(rest) if k not in (i, j)]
                for lab_, s in contractions(left, lows):
                    yield (("e", first[:2], rest[i][:2], rest[j][:2]), *lab_), sign * s
        # the first box may also be joined to a lower one
    if not ups:
        if not lows:
            yield (), 1
        return
    first, rest = ups[0], ups[1:]
    for k, x in enumerate(lows):
        if x[2] == first[2] and x[0] != first[0]:                    # no trace inside one field
            for lab_, s in contractions(rest, lows[:k] + lows[k + 1:]):
                yield (("d", first[:2], x[:2]), *lab_), s


@cache
def factor(reps, state, seed):
    """Value on basis vectors ``state`` of one random invariant of the product of ``reps``."""
    if any(sum(basis(r)[i][0][k] for r, i in zip(reps, state, strict=True)) for k in (0, 1)):
        return 0
    if sum(r[0] for r in reps) < sum(r[1] for r in reps):              # epsilons on upper boxes
        return factor(tuple(r[::-1] for r in reps), tuple(conjugate(r, i) for r, i in
                      zip(reps, state, strict=True)), (seed, "c"))
    total = 0
    for terms in itertools.product(*(basis(r)[i][1] for r, i in zip(reps, state, strict=True))):
        c, ups, lows = 1, [], []
        for slot, (x, u, d) in enumerate(terms):
            c *= x
            ups += [(slot, k, i) for k, i in enumerate(u)]
            lows += [(slot, k, i) for k, i in enumerate(d)]
        for label, s in contractions(ups, lows):
            total += c * s * random_number(reps, tuple(sorted(label)), seed)
    return total % PRIME


@cache
def conjugate(rep, i):
    """Position of the conjugate basis vector; upper and lower indices are exchanged."""
    want = sorted((c, d, u) for c, u, d in basis(rep)[i][1])
    return next(k for k, (_, t) in enumerate(basis(rep[::-1])) if sorted(t) == want)


@cache
def coefficient(mono):
    """Coefficient of a commuting monomial (sorted tuple of components (multiplet, basis indices))
    in a random invariant superpotential: a sum of TERMS products of one invariant per factor,
    summed over the distinct assignments of the components to the slots of equal multiplets."""
    content = tuple(x[0] for x in mono)
    groups = [sorted(x for x in mono if x[0] == m) for m in dict.fromkeys(content)]
    total = 0
    for choice in itertools.product(*(sorted(set(itertools.permutations(g))) for g in groups)):
        slots = [x for g in choice for x in g]
        for t in range(TERMS):
            c = 1
            for f in range(5):
                reps = tuple(tuple(yd.MULT[x[0]]["dynkin"][2 * f:2 * f + 2]) for x in slots)
                on = [k for k, r in enumerate(reps) if r != (0, 0)]
                c = c * factor(tuple(reps[k] for k in on), tuple(slots[k][1][f] for k in on),
                               (content, f, t)) % PRIME
                if not c:
                    break
            total += c
    return total % PRIME


@cache
def components():
    """{gauge and other labels (as in `fl.states`): [(multiplet, basis indices)]} of all fields,
    with the full weights: {component: (v, weight of C, first label of B)}."""
    out = {}
    for mi, x in enumerate(yd.MULT):
        reps = [tuple(x["dynkin"][j:j + 2]) for j in range(0, 10, 2)]
        for ix in itertools.product(*(range(len(basis(r))) for r in reps)):
            w = [basis(r)[i][0] for r, i in zip(reps, ix, strict=True)]
            small = [*w[0], w[1][0] + 2 * w[1][1], *w[3], *w[4]]
            v = np.array([fl.DEN * t for t in small] + list(yd.LABEL[mi]), dtype=np.int64)
            y = Fr(small[2], 6) - (4 * v[7] + 2 * v[8]) * Fr(1, 3 * fl.DEN)
            out[mi, ix] = (v, w[2], w[1][0], y)
    return out


@cache
def singlets():
    """SM singlet components: no colour, B part a singlet of the weak SU(2), Y = 0."""
    out = []
    for (mi, ix), (_, c, t, y) in components().items():
        d = yd.MULT[mi]["dynkin"]
        if any(d[4:6]) or c != (0, 0) or t or y or (d[2:4] == [1, 1] and ix[1] != 7):
            continue
        out.append((mi, ix))
    return out


def component(state):
    hit = [c for c in singlets() if (components()[c][0] == state["v"]).all()]
    assert len(hit) == 1                                   # no vev sits on a doubled zero weight
    return hit[0]


class Couplings:
    """Allowed monomials (external components) x (vevs)^k with their invariant coefficient."""

    def __init__(self, vac, kmax):
        self.on = [component(s) for s, _ in vac]
        base = np.array([components()[c][0] for c in self.on])
        self.tables = []
        for k in range(kmax + 1):
            c = np.array(list(itertools.combinations_with_replacement(range(len(vac)), k)),
                         dtype=np.int64).reshape(comb(len(vac) + k - 1, k), k)
            tot = sum((base[c[:, i]] for i in range(k)), np.zeros((len(c), 21), dtype=np.int64))
            table = defaultdict(list)
            for i, g in enumerate(map(bytes, tot[:, :11].copy())):
                table[g].append(i)
            self.tables.append((c, tot, table))

    def allowed(self, ext, k):
        """Monomials of k vevs that the labels allow with the external components."""
        need = fl.TARGET - sum(components()[c][0] for c in ext)
        combos, tot, table = self.tables[k]
        out = []
        for i in table.get(need[:11].tobytes(), ()):
            q = need[11:] - tot[i, 11:]
            if q[9] % (6 * fl.DEN) == 0 and tuple(map(int, q[:9])) in fl.pictures(
                    len(ext) + k - 3):
                out.append(tuple(self.on[j] for j in combos[i]))
        return out

    def terms(self, ext, k):
        """[(vevs, coefficient)], zero coefficients included."""
        return [(m, coefficient(tuple(sorted(ext + m)))) for m in self.allowed(ext, k)]


# ------------------------------------------------------------ F-terms and their absorption

def rank(rows):
    """Rank mod PRIME of a list of rows."""
    rows, r = [list(x) for x in rows], 0
    for c in range(len(rows[0]) if rows else 0):
        piv = next((i for i in range(r, len(rows)) if rows[i][c]), None)
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        inv = pow(rows[r][c], -1, PRIME)
        for i in range(r + 1, len(rows)):
            if rows[i][c]:
                f = rows[i][c] * inv % PRIME
                rows[i] = [(a - f * b) % PRIME for a, b in zip(rows[i], rows[r], strict=True)]
        r += 1
    return r


def matching(edges):
    g = nx.Graph([(("r", i), ("c", j)) for i, j in edges])
    return len(nx.max_weight_matching(g, maxcardinality=True))


def value(monomial, vev):
    out = 1
    for c in monomial:
        out = out * vev[c] % PRIME
    return out


def f_terms(cp, n):
    """{component: [(vevs, coefficient)]} of the F-terms of degree n."""
    out = {c: cp.terms((c,), n - 1) for c in singlets()}
    return {c: x for c, x in out.items() if x}


def mass_terms(cp, n):
    """{(i, j): [(vevs, coefficient of the mass entry)]} of degree n, for i <= j."""
    out = {}
    for a, b in itertools.combinations_with_replacement(singlets(), 2):
        t = cp.terms((a, b), n - 2)
        if t:
            out[a, b] = t
    return out


def repair(vac, top, seed=1):
    """All the data of the linear problem M delta = -F at the first degree ``top`` of an F-term."""
    cp = Couplings(vac, top - 1)
    vev = {c: random_number("vev", c, seed) for c in cp.on}
    rows = singlets()
    at = {c: i for i, c in enumerate(rows)}
    src = f_terms(cp, top)
    f = [0] * len(rows)
    for c, x in src.items():
        f[at[c]] = sum(k * (1 + m.count(c)) * value(m, vev) for m, k in x) % PRIME
    mats, edges, entries, raw = [[0] * len(rows) for _ in rows], set(), {}, 0
    out = {"sources": src, "F": {c: f[at[c]] for c in src}, "levels": {}}
    for n in (3, 4, 5):
        for (a, b), x in mass_terms(cp, n).items():
            i, j = at[a], at[b]
            raw += all(k == 0 for _, k in x)
            x = [(m, k) for m, k in x if k]
            if not x:
                continue
            entries.setdefault((a, b), []).extend((n, m) for m, _ in x)
            edges |= {(i, j), (j, i)}
            for m, k in x:
                na, nb = m.count(a) + 1, m.count(b) + 1
                mult = na * nb if a != b else na * (na + 1)
                v = k * mult * value(m, vev) % PRIME
                mats[i][j] = (mats[i][j] + v) % PRIME
                if i != j:
                    mats[j][i] = (mats[j][i] + v) % PRIME
        r, mt = rank(mats), matching(edges)
        ext = {i: [*row, f[i]] for i, row in enumerate(mats)}
        one = {}
        for c in src:
            u = [[*row, int(i == at[c])] for i, row in enumerate(mats)]
            one[c] = (matching(edges | {(at[c], -1)}) == mt, rank(u) == r)
        out["levels"][n] = {
            "entries": len(entries), "killed by invariance": raw, "matching": mt, "rank": r,
            "F in structural image": matching(edges | {(at[c], -1) for c in src}) == mt,
            "F in invariant image": rank(ext.values()) == r, "each source": one,
            "all sources": rank([[*row, *(int(i == at[c]) for c in src)]
                                 for i, row in enumerate(mats)]) == r}
    out["entries"] = entries
    return out


def name(c):
    mi, ix = c
    x = yd.MULT[mi]
    w = [basis(tuple(x["dynkin"][j:j + 2]))[i][0] for j, i in zip(range(0, 10, 2), ix, strict=True)]
    lab_ = " ".join(str(t) for f in (0, 3, 4) if any(x["dynkin"][2 * f:2 * f + 2]) for t in w[f])
    return f"{mi}[{lab_}]" + ("'" if any(i == 7 for f, i in enumerate(ix) if f != 1) else "")


# ------------------------------------------------------------ operators

def externals(word):
    """Component tuples of one gauge-invariant choice of colour and T3 for u d d, Q d L, ..."""
    def pick(kind, colour, t):
        w = {(1, 0): ((1, 0), (-1, 1), (0, -1)), (0, 1): ((-1, 0), (1, -1), (0, 1))}
        cw, t0, y = fl.KIND[kind]
        want = w[cw][colour] if any(cw) else (0, 0)
        return [c for c, x in components().items() if x[1:] == (want, t if t0 else 0, y)
                and (t0 or yd.MULT[c[0]]["dynkin"][2:4] != [1, 1] or c[1][1] == 7)]
    kinds = word.split()
    if kinds == ["u", "d", "d"]:
        sets = [pick(k, i, 0) for i, k in enumerate(kinds)]
    else:
        ts = iter((1, -1))
        sets = [pick(k, 0, next(ts) if fl.KIND[k][1] else 0) for k in kinds]
    return [c for c in itertools.product(*sets)]


WORDS = {"u d d": "u d d", "Q d Hd": "Q d L", "L e Hd": "L e L", "Q u Hu": "Q u Hu",
         "Hu Hd": "Hu L"}


def operators(cp, top, words=("u d d", "Q d Hd", "L e Hd", "Q u Hu", "Hu Hd"), theta1=False):
    """{operator: {degree: (label choices, choices with an invariant)}} up to the first degree with
    an invariant. Every massless state with those charges counts, light or heavy; ``theta1`` keeps
    only the d and L of theta^1, where the three light families of d and L come from."""
    out = {}
    for key in words:
        word = WORDS[key]
        ext, out[key] = externals(word), {}
        if theta1:
            ext = [e for e in ext if all(yd.MULT[c[0]]["sector"] == 1 for c, k in
                                         zip(e, word.split(), strict=True) if k in "dL")]
        for n in range(3, top + 1):
            k = n - len(ext[0])
            if k < 0:
                continue
            raw = [(e, cp.allowed(e, k)) for e in ext]
            raw = [(e, m) for e, m in raw if m]
            good = sum(any(coefficient(tuple(sorted(e + x))) for x in m) for e, m in raw)
            if raw:
                out[key][n] = len(raw), good
            if good:
                break
    return out


# ------------------------------------------------------------ distance to the R6026 supports

def good_supports(n=3):
    """Masks over the neutral weights of the characters of order 3 of `fv.scan` whose largest
    D-flat support leaves exactly three families, with those supports."""
    plus, minus, neu = fv.fields()
    lat = fv.Lattice(neu + [v for d in (plus, minus) for x in d.values() for v in x])
    diff = np.array(lat(fv.weight6("-1 0 1 0 0 0 0 0 0 0 0"))) - np.array(
        lat(fv.weight6("-1 0 0 0 0 0 0 1/2 0 0 0")))
    chars = np.array(list(itertools.product(range(n), repeat=lat.rank)))
    chars = chars[(chars @ diff) % n == 0]
    ok, net = np.ones(len(chars), bool), {}
    for k in fv.KINDS:
        c = (chars @ np.array([lat(v) for v in plus[k]]).T) % n
        b = (-chars @ np.array([lat(v) for v in minus[k]]).T) % n
        net[k] = np.array([(c == q).sum(1) - (b == q).sum(1) for q in range(n)]).T
        ok &= (net[k] >= 0).all(1) & (net[k].sum(1) == 3)
    for a, b, c in itertools.product(range(n), repeat=3):
        if (a + b + c) % n == 0:
            ok &= ~((net["u"][:, a] > 0) & (net["d"][:, b] > 0) & (net["d"][:, c] > 0))
    arr, out = np.array(neu, float), []
    for mask in np.unique((chars[ok] @ np.array([lat(v) for v in neu]).T) % n == 0, axis=0):
        on = fv.support(arr, mask)
        if len(on):
            res = fv.Residue(lat, [neu[i] for i in on])
            index = fv.analyse(res, plus, minus)[0]
            if all(min(c.values()) > 0 for c in index.values()):
                out.append({neu[i] for i in on})
    return out


def additions(keep, pool):
    """Fewest weights of ``pool`` that make all of ``keep`` D-flat together (Cartan part only)."""
    a, k, n = np.array([*keep, *pool], float).T, len(keep), len(keep) + len(pool)
    big = 1000
    flat = LinearConstraint(np.c_[a, np.zeros((11, len(pool)))], 0, 0)
    link = LinearConstraint(np.c_[np.zeros((len(pool), k)), np.eye(len(pool)),
                                  -big * np.eye(len(pool))], -np.inf, 0)
    r = milp(np.r_[np.zeros(n), np.ones(len(pool))], constraints=[flat, link],
             integrality=np.r_[np.zeros(n), np.ones(len(pool))],
             bounds=Bounds(np.r_[np.ones(k), np.zeros(2 * len(pool))],
                           np.r_[np.full(n, big), np.ones(len(pool))]))
    return round(r.fun) if r.success else None


def distance(names):
    good = good_supports()
    print(len(good), "good D-flat supports, sizes", dict(Counter(map(len, good))))
    for nm in names:
        vac = support(nm)
        gauge = [fv.scaled(s["small"]) for s, _ in vac]             # zero weights are never vevs
        miss = [sum(g not in s for g in gauge) for s in good]
        print(f"{nm}: vevs outside a good support, {{number: supports}}", dict(Counter(miss)))
        best = min(miss)
        sizes, more = Counter(), Counter()
        for s, m in zip(good, miss, strict=True):
            if m == best:
                keep = sorted({g for g in gauge if g in s})
                flat = fv.support(np.array(keep, float), np.ones(len(keep), bool))
                sizes[len(flat)] += 1
                more[additions(keep, sorted(s - set(keep)))] += 1
        print(f"   removing {best}: size of the largest D-flat subset of what is left",
              dict(sizes), "; fields to add to keep it all D-flat {number: supports}", dict(more))


def main(args):
    if "distance" in args:
        return distance(("dot19", "dot22", "I", "II"))
    if "up" in args:                                                 # up-type Yukawa to degree 9
        for nm in ("dot19", "dot22", "I", "II"):
            print(nm, operators(Couplings(support(nm), 6), 9, ("Q u Hu",)), flush=True)
        return None
    for nm, top in (("dot19", 7), ("dot22", 6), ("I", 7), ("II", 7)):
        vac = support(nm)
        print(f"--- {nm}: {len(vac)} vevs; D-terms", *map(str, fl.d_terms(vac)))
        print("  ", [(name(component(s)), n) for s, n in vac])
        orders, w, idx = fl.index(vac)
        print("   all rules: unbroken", orders, "class of W", w, "index", idx)
        print("   gauge only: unbroken, neutral operators of light fields", fl.gauge_part(vac)[:2])
        x = repair(vac, top)
        if nm == "dot19":                                    # the sources and channels dot found
            pairs = [tuple(component(translate(CHANNEL[i])) for i in p)
                     for p in ((57, 74), (61, 70), (100, 91))]
            assert {a for a, _ in pairs} == set(x["sources"])
            assert all(p in x["entries"] or p[::-1] in x["entries"] for p in pairs)
        for c, t in x["sources"].items():
            print(f"   F({name(c)}), degree {top}:",
                  "; ".join(" ".join(map(name, m)) + (" (no invariant)" if not k else "")
                            for m, k in t))
        for n, t in x["levels"].items():
            one = {name(c): v for c, v in t.pop("each source").items()}
            print(f"   mass terms up to degree {n}:", t)
            print("      each source alone in (structural, invariant) image:", one)
        for (a, b), t in x["entries"].items():
            if {a, b} & set(x["sources"]):
                print(f"      M({name(a)}, {name(b)}):",
                      "; ".join(f"{n}: " + " ".join(map(name, m)) for n, m in t))
        print("   operators {degree: (allowed by labels, with an invariant)}:",
              operators(Couplings(vac, 5), 7))
        print("   the same with d and L of theta^1 only:",
              operators(Couplings(vac, 5), 7, ("u d d", "Q d Hd", "L e Hd"), True), flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])

# ruff: noqa: E501
"""core-round: does the rule book allow two half turns with the round of the three planes exact and our forces?

E8 x E8, six-torus of three equal planes, half turns h1, h2 (h3 = h1 h2) with shifts V1, V2, V3, lines W1..W6 of
order two, and one free translation tau = (e2 + e4 + e6)/2 with a line of order four, as in arXiv:0911.4905.
The round: plane 1 -> 2 -> 3 -> 1 together with a permutation A of the 16 left coordinates that leaves
SU(3) x SU(2) x U(1)_Y alone.

  signs     free signs of the construction, all and those the round leaves
  house     the two half turns and the round on the right lattice A3 + A3, lifted to the spinors
  higgs     which half of the unturned Higgs five a free cut that respects the round leaves
  spectrum  first string found by the rules, in a fixed order: massless left-handed fields class by class, the
            round on them, anomalies of the 16 charges; then the cut to our forces, families and couplings
  hidden    the same visible lines with other hidden parts: are there turned Higgs fields?

Run: python agents/opus-5.5-high/scripts/core_round.py [part ...]      (each part under half a minute)
"""
import sys
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product

import numpy as np

# ---------------------------------------------------------------- lattice (all vectors are stored doubled)


def e8_vectors(maxnorm):
    """vectors of E8 of norm <= maxnorm, doubled"""
    out = []
    lim = 4 * maxnorm

    def rec(pre, left, step):
        if len(pre) == 8:
            if sum(pre) % 4 == 0:
                out.append(tuple(pre))
            return
        for x in step:
            if x * x <= left:
                rec(pre + [x], left - x * x, step)
    m = int(lim**0.5)
    rec([], lim, [x for x in range(-m, m + 1) if x % 2 == 0])
    rec([], lim, [x for x in range(-m, m + 1) if x % 2])
    return np.array(sorted(out, key=lambda v: (sum(x * x for x in v), [-x for x in v])), dtype=np.int64)


ROOTS = e8_vectors(2)
ROOTS = ROOTS[(ROOTS**2).sum(1) == 8]
assert len(ROOTS) == 240
Z8 = np.zeros((1, 8), dtype=np.int64)
ROOTS16 = np.vstack([np.hstack([ROOTS, np.repeat(Z8, 240, 0)]), np.hstack([np.repeat(Z8, 240, 0), ROOTS])])
PA = [2, 0, 1, 3, 4, 5, 6, 7]                                   # first E8: (A x)_i = x_PA[i], one triple
PB = [2, 0, 1, 5, 3, 4, 6, 7]                                   # second E8: two triples
P16 = PA + [8 + i for i in PB]


def turn(x, times=1):
    for _ in range(times):
        x = np.asarray(x)[..., P16]
    return x


def in_lattice(x):
    """x given in units 1/8: is it in E8 + E8?"""
    x = np.asarray(x)
    good = np.ones(x.shape[:-1], bool)
    for b in (x[..., :8], x[..., 8:]):
        half = (b % 8 == 4).all(-1)
        good &= ((b % 8 == 0).all(-1) | half) & (b.sum(-1) % 16 == 0)
    return good


def name(roots):
    """simply laced root system: components by rank and number"""
    if len(roots) == 0:
        return "-"
    adj = (roots @ roots.T) != 0
    left, comp = set(range(len(roots))), []
    while left:
        todo, c = [left.pop()], []
        while todo:
            a = todo.pop()
            c.append(a)
            new = [b for b in left if adj[a, b]]
            left.difference_update(new)
            todo += new
        n, k = len(c), int(np.linalg.matrix_rank(roots[c]))
        comp.append({(4, 24): "D4", (5, 40): "D5", (6, 60): "D6", (7, 84): "D7", (8, 112): "D8", (6, 72): "E6", (7, 126): "E7", (8, 240): "E8"}.get((k, n), f"A{k}" if n == k * (k + 1) else "?"))
    return " ".join(sorted(comp))


# ---------------------------------------------------------------- free signs


def orbits(items, image):
    left, out = set(items), 0
    while left:
        x = left.pop()
        out += 1
        y = image(x)
        while y != x:
            left.discard(y)
            y = image(y)
    return out


def signs():
    rnd = {a: (a + 2) % 6 for a in range(6)}                    # e1 -> e3 -> e5, e2 -> e4 -> e6 (counted from 0)
    plane = [(a, b) for a, b in combinations(range(6), 2) if a // 2 == b // 2]
    cross = [(a, b) for a, b in combinations(range(6), 2) if a // 2 != b // 2]
    im = lambda p: tuple(sorted((rnd[p[0]], rnd[p[1]])))  # noqa: E731
    print("signs that commuting pairs can feel: (h1,h2) 1, (line, half turn that leaves it still) 6, (line, line) two planes 12, same plane 3: total", 1 + 6 + len(cross) + len(plane))
    print("left by the round: 1 +", orbits(range(6), lambda a: rnd[a]), "+", orbits(cross, im), "+", orbits(plane, im), "=", 1 + 2 + orbits(cross, im) + orbits(plane, im))


# ---------------------------------------------------------------- one string with the round

V = np.zeros((4, 16), dtype=np.int64)                           # units 1/8 everywhere below
V[1, 1], V[1, 2] = 4, -4
V[2] = turn(V[1])
V[3] = turn(V[2])
v = np.array([[0, 0, 0], [0, 4, -4], [-4, 0, 4], [4, -4, 0]])   # right turns, units 1/8


def dot(x, y):
    return F(int(np.dot(x, y)), 64)


def build():
    """lines: W1 = (s, r), W2 = (t, u)/2 with s, t, u unmoved and r moved by the round"""
    assert (V[1] + V[2] + V[3] == 0).all() and (turn(V[3]) == V[1]).all()
    short = e8_vectors(4)
    half = short[np.any(short != 0, 1)]                         # doubled lattice vectors = lines in units 1/4
    fixA = [x for x in half if (x[PA] == x).all()]
    fixB = [x for x in half if (x[PB] == x).all()]
    movB = [x for x in half if (x[PB] != x).any()]
    d1, d2 = V[1][:8] // 2, V[2][:8] // 2                       # V = d/4 with d a doubled root

    fa = np.array(fixA)
    keep = ((ROOTS @ fa.T) % 8 == 0) & ((ROOTS @ d1) % 8 == 0)[:, None] & ((ROOTS @ d2) % 8 == 0)[:, None]
    number = keep.astype(np.int64).T @ keep.astype(np.int64)    # roots left by the pair
    firsts = [(fa[i], fa[j]) for i, j in np.argwhere(number == 20) if name(ROOTS[keep[:, i] & keep[:, j]]) == "A4"]
    print("pairs of unmoved short vectors (s, t) of the first E8 that leave SU(5) alone:", len(firsts))
    tens = coset(V[1], F(3, 2))
    tens = tens[(tens[:, 8:] == 0).all(1)][:, :8]               # turned states without hidden charge, units 1/8
    pick = []
    for s, t in firsts:                                         # sign of the lines: the ten of class 1 must survive W1 and W2
        x = tens
        g5 = ROOTS[((ROOTS @ s) % 8 == 0) & ((ROOTS @ t) % 8 == 0) & ((ROOTS @ d1) % 8 == 0) & ((ROOTS @ d2) % 8 == 0)]
        links = (np.abs(x @ g5.T) == 16).sum(1)                 # roots of SU(5) that move the state: 12 for a ten, 8 for a five
        ten = x[links == 12]
        a, b = (ten @ s) % 32, (ten @ t) % 32
        assert len(ten) and set(a) | set(b) <= {0, 16} and len(set(a)) == len(set(b)) == 1
        pick.append((s, t, int(a[0]) // 16, int(b[0]) // 16))
    print("signs (odd lines, even lines) needed to keep the ten of class 1:", dict(Counter(x[2:] for x in pick)))
    r1, u = np.array(movB), np.array(fixB)
    distinct = ((((r1 - r1[:, PB])[:, None] @ ROOTS.T)[:, 0] % 8) != 0).any(1)      # r and its image differ modulo twice E8
    r1 = r1[distinct]
    rr, r12, uu, ru = (r1**2).sum(1) % 16, (r1 * r1[:, PB]).sum(1) % 16, (u**2).sum(1) % 16, (r1 @ u.T) % 16
    count, first = Counter(), None
    for s, t, *eta in pick:
        ss, tt, st = int(s @ s), int(t @ t), int(s @ t)
        good = (((rr + ss) % 16 == 0) & ((r12 + ss) % 16 == 0))[:, None] & ((uu + tt) % 16 == 0) & ((ru + st) % 16 == 0)
        count[ss // 4, tt // 4, bool(good.any())] += 1
        if good.any() and first is None:
            i, j = np.argwhere(good)[0]
            first = (s, t, r1[i], u[j], eta)
            break
    print("(norm of s, norm of t, does the second E8 admit partners) -> pairs:", dict(sorted(count.items())))
    if first is None:
        return None
    s, t, r, y, eta = first
    w = np.zeros((7, 16), dtype=np.int64)
    for k in range(3):
        w[2 * k + 1], w[2 * k + 2] = 2 * np.concatenate([s, r]), 2 * np.concatenate([t, y])
        r = r[PB]
    return w, eta


CLASSES = {1: ((3, 4, 5, 6), (1, 2), 2, (5, 6), (1, 2)), 2: ((5, 6, 1, 2), (3, 4), 3, (1, 2), (2, 0)), 3: ((1, 2, 3, 4), (5, 6), 1, (3, 4), (0, 1))}
QSH = {1: (0, -4, -4), 2: (-4, 0, -4), 3: (-4, -4, 0)}          # left-handed fields, units 1/8


def rules(w):
    """every element of order two, and every pair, exactly as in Ploger et al. and eq. (3) of arXiv:0911.4905"""
    ok = all(in_lattice(2 * x) for x in list(V[1:]) + list(w[1:]))
    ok &= all((dot(V[i], V[j]) - dot(v[i], v[j])).denominator == 1 for i in (1, 2, 3) for j in (1, 2, 3) if i != j)
    ok &= all((dot(V[i], V[i]) - dot(v[i], v[i])).denominator == 1 for i in (1, 2, 3))
    ok &= all(dot(V[i], w[a]).denominator == 1 for i in (1, 2, 3) for a in range(1, 7))
    ok &= all(dot(w[a], w[b]).denominator == 1 for a in range(1, 7) for b in range(1, 7))
    return ok


SHORT = e8_vectors(4)                                           # 0, roots and norm 4: they contain every wall of the Voronoi cell


def reduce(b):
    """nearest representative of b modulo E8 (norm <= 1, the covering radius)"""
    while True:
        cand = b - 4 * SHORT
        n = (cand**2).sum(1)
        i = int(n.argmin())
        if n[i] >= (b**2).sum():
            assert (b**2).sum() <= 64
            return b
        b = cand[i]


@cache
def coset_of(x, norm):
    """vectors of E8 + E8 + x with given norm <= 3/2, x in units 1/8: p has norm <= (1 + sqrt(3/2))^2 < 6, so <= 4"""
    parts = []
    for b in (np.array(x[:8]), np.array(x[8:])):
        cand = 4 * SHORT + reduce(b)
        n = (cand**2).sum(1)
        keep = n <= 64 * norm
        parts.append((cand[keep], n[keep]))
    (a, na), (b, nb) = parts
    out = [np.concatenate([a[i], b[j]]) for i in range(len(a)) for j in np.flatnonzero(na[i] + nb == 64 * norm)]
    return np.array(sorted({tuple(int(y) for y in o) for o in out}), dtype=np.int64).reshape(-1, 16)


def coset(x, norm):
    return coset_of(tuple(int(y) for y in x), norm)


def untwisted(w):
    r = 4 * ROOTS16
    keep = np.ones(len(r), bool)
    for a in range(1, 7):
        keep &= (r @ w[a]) % 64 == 0
    r = r[keep]
    c = [((r @ V[j]) % 64) for j in (1, 2)]
    gauge = r[(c[0] == 0) & (c[1] == 0)]
    fields = {}
    for i in range(3):                                          # q_sh = -e_i
        fields[i + 1] = r[(c[0] == (-8 * v[1][i]) % 64) & (c[1] == (-8 * v[2][i]) % 64)]
    return gauge, fields


def torsion(eta, zeta=(0, 0, 0, 0), hh=0):
    """free signs that the round leaves: eta = (line, half turn that leaves it still) for odd and even lines;
    zeta = (e1,e3), (e2,e4), (e1,e4), (e2,e3) and their images; hh = (h1,h2).  Bits, on h1, h2, e1 .. e6"""
    m = np.zeros((8, 8), dtype=np.int64)

    def put(i, j, x):
        m[i, j] = m[j, i] = x
    put(0, 1, hh)
    for a in (0, 1):
        put(0, 2 + a, eta[a])
        put(1, 4 + a, eta[a])
        put(0, 6 + a, eta[a])
    for i in range(3):
        j = (i + 1) % 3
        put(2 + 2 * i, 2 + 2 * j, zeta[0])
        put(3 + 2 * i, 3 + 2 * j, zeta[1])
        put(2 + 2 * i, 3 + 2 * j, zeta[2])
        put(3 + 2 * i, 2 + 2 * j, zeta[3])
    return m


HALF = {1: (1, 0), 2: (0, 1), 3: (1, 1)}


def twisted(w, eps, classes=(1, 2, 3)):
    """left-handed fields of each class: list of (fixed point, p_sh, oscillator plane or None)"""
    out = {}
    for k in classes:
        lines, still, other, both, (free, turned) = CLASSES[k]
        out[k] = []
        for n in product((0, 1), repeat=4):
            lab = dict(zip(lines, n, strict=True))
            vg = V[k] + sum(lab[a] * w[a] for a in lines)
            vh = V[other] + sum(lab[a] * w[a] for a in both)
            bits = np.array(HALF[k] + tuple(lab.get(a, 0) for a in range(1, 7)))
            hbit = np.array(HALF[other] + tuple(lab[a] if a in both else 0 for a in range(1, 7)))
            for norm, osc in ((F(3, 2), (None,)), (F(1, 2), (free, free, turned, turned))):
                p = coset(vg, norm)
                if not len(p):
                    continue
                for o in osc:
                    keep = np.ones(len(p), bool)
                    for a in still:
                        keep &= (2 * (p @ w[a]) - vg @ w[a] + 64 * int(bits @ eps[:, a + 1])) % 128 == 0
                    ph = 2 * (p @ vh) - 2 * int(np.dot(QSH[k], v[other])) - (int(vg @ vh) - int(np.dot(v[k], v[other])))
                    ph = ph + (64 if o == turned else 0) + 64 * int(bits @ eps @ hbit)
                    keep &= ph % 128 == 0
                    out[k] += [(tuple(lab.get(a, 0) for a in range(1, 7)), tuple(int(y) for y in x), o) for x in p[keep]]
    return out


def anomalies(weights):
    """sum p_a p_b p_c = (1/12) (A_a d_bc + ...), A = sum p: Green-Schwarz with level one for all 16 charges"""
    p = np.array(weights, dtype=np.int64)
    first = p.sum(0)
    cube = np.einsum("ia,ib,ic->abc", p, p, p)
    d = np.eye(16, dtype=np.int64)
    rhs = np.einsum("a,bc->abc", first, d) + np.einsum("b,ac->abc", first, d) + np.einsum("c,ab->abc", first, d)
    return first, bool((12 * cube == 64 * rhs).all())


def su5_simple(roots):
    h = np.array([10007**i % 9973 + i for i in range(16)])
    pos = [r for r in roots if r @ h > 0]
    ps = {tuple(r) for r in pos}
    s = [r for r in pos if not any(tuple(r - q) in ps for q in pos)]
    ends = [r for r in s if sum(int(r @ q) != 0 for q in s) == 2]
    chain = [ends[0]] if ends else [s[0]]
    while len(chain) < len(s):
        chain.append(next(q for q in s if int(q @ chain[-1]) < 0 and not any((q == c).all() for c in chain)))
    return np.array(chain)


def dynkin(ws, simple):
    """highest weights and how many"""
    c = Counter(tuple(int(y) for y in x) for x in (np.array(ws).reshape(-1, 16) @ simple.T) // 64)
    return {"".join(map(str, k)): n for k, n in sorted(c.items(), reverse=True) if min(k) >= 0}


def spectrum(w, eta):
    eps = torsion(eta)
    gauge, un = untwisted(w)
    tw = twisted(w, eps)
    first = gauge[(gauge[:, 8:] == 0).all(1)]
    simple = su5_simple(first)
    print("forces of the start: first E8", name(first), "| second E8", name(gauge[(gauge[:, :8] == 0).all(1)]), "| rank 16")
    print("SU(5) highest weights (0100 = ten, 0001 = anti-five, 1000 = five, 0000 = no SU(5) charge)")
    for i in (1, 2, 3):
        print(f"  plane {i}, unturned:", dynkin(un[i], simple), f"  class {i}, turned:", dynkin([x[1] for x in tw[i]], simple))
    for i in (1, 2, 3):
        j = i % 3 + 1
        same = sorted(tuple(int(y) for y in turn(x[1])) for x in tw[i]) == sorted(x[1] for x in tw[j])
        same &= sorted(map(tuple, turn(un[i]).tolist())) == sorted(map(tuple, un[j].tolist()))
        print(f"  the round takes the fields {i} to the fields {j}, all 16 charges:", same)
    total, ok = anomalies([x for i in un for x in un[i]] + [x[1] for k in tw for x in tw[k]])
    print("  sum of charges (units 1/8):", total.tolist(), " cubic anomalies of all 16 charges cancel with one axion:", ok, " unmoved by the round:", bool((turn(total) == total).all()))
    tally = Counter()
    for bits in product((0, 1), repeat=5):
        t = twisted(w, torsion(eta, bits[:4], bits[4]))
        row = [dynkin([x[1] for x in t[k]], simple) for k in (1, 2, 3)]
        good = anomalies([x[1] for k in t for x in t[k]])[1]
        tally[tuple(x.get("0100", 0) - x.get("0010", 0) for x in row), tuple(x.get("0001", 0) - x.get("1000", 0) for x in row), good] += 1
    print("  the other five signs of the round, 32 choices: (net tens by class, net anti-fives by class, anomalies cancel) -> choices", dict(tally))
    return gauge, un, tw, simple


def forces(w, gauge, un, tw, simple):
    fixA = [x for x in SHORT if (x[PA] == x).all()]
    fixB = [x for x in SHORT if (x[PB] == x).all()]
    seen = {}
    for a in fixA:
        cut = w[2] // 2 + 2 * np.concatenate([a, Z8[0]])        # half of W2 plus half a lattice vector
        left = simple[(simple @ cut) % 64 == 0]
        if len(left) != 3:
            continue
        for b in fixB:
            c = cut + 2 * np.concatenate([Z8[0], b])
            if not in_lattice(2 * c - w[2]) or not in_lattice(turn(c) - c):
                continue
            combos = [c + sum(n * w[k + 1] for k, n in enumerate(m)) for m in product((0, 1), repeat=6)]
            if any((2 * dot(x, x)).denominator != 1 for x in combos):
                continue
            g = gauge[(gauge @ c) % 64 == 0]
            one = g[(g[:, 8:] == 0).all(1)]
            if name(one) != "A1 A2":
                continue
            keep = {i: un[i][(un[i] @ c) % 64 == 0] for i in un}
            col = np.array([r for r in one if sum(int(r @ q) != 0 for q in one) == 6])
            weak = np.array([r for r in one if sum(int(r @ q) != 0 for q in one) == 2])
            char = tuple((sum((x @ weak.T != 0).any() and not (x @ col.T != 0).any() for x in keep[i]) // 2,
                          sum((x @ col.T != 0).any() for x in keep[i]) // 3) for i in (1, 2, 3))
            seen.setdefault(char, (c, g, keep, col, weak, name(g[(g[:, :8] == 0).all(1)])))
    seen = {tuple((int(a), int(b)) for a, b in k): x for k, x in seen.items()}
    print("free cuts that respect the round and leave SU(3) x SU(2) x U(1): (weak doublets, colour triplets) left in each plane:", sorted(seen))
    best = max(seen, key=lambda k: k[0][0] - k[0][1])
    c, g, keep, col, weak, hidden = seen[best]
    print("chosen line of tau:", (c / 8).tolist(), " order four:", bool(in_lattice(4 * c)) and not bool(in_lattice(2 * c)), " unmoved by the round:", bool((turn(c) == c).all()), " hidden forces:", hidden)
    # hypercharge inside SU(5): orthogonal to colour and weak roots, in the span of SU(5)
    m = simple.astype(float) / 8
    null = np.linalg.svd(np.vstack([col, weak]) @ m.T)[2][-1] @ m
    ten = [x for x in tw[1] if x[2] is None and sum(int(np.array(x[1]) @ r) != 0 for r in simple_roots_all(simple)) == 12]
    def both(x):
        return (x @ col.T != 0).any(), (x @ weak.T != 0).any()
    q = next(np.array(x[1]) for x in ten if both(np.array(x[1])) == (True, True))
    y = null / (null @ (q / 8)) / 6
    print("hypercharge: k_Y = 2 Y.Y =", F(2 * float(y @ y)).limit_denominator(1000), " sum of Y over all fields:", round(abs(float(sum(np.array(x[1]) @ y for k in tw for x in tw[k]))), 9))
    label = {(True, True): "coloured doublet", (True, False): "colour only", (False, True): "weak only", (False, False): "neither"}
    for k in (1, 2, 3):
        points = Counter(x[0] for x in tw[k])
        pair = {n: tuple((n[a] + (a % 2 == 1 and a // 2 != k - 1)) % 2 for a in range(6)) for n in points}
        content = {n: sorted((x[1], str(x[2])) for x in tw[k] if x[0] == n) for n in points}
        match = all(content[n] == content[pair[n]] and pair[n] != n for n in points)
        tab = Counter()
        for x in tw[k]:
            z = np.array(x[1])
            tab[label[both(z)], str(F(float(z @ y / 8)).limit_denominator(60))] += F(1, 2)
        print(f"  class {k}: tau joins the points two by two with equal content: {match};  states (kind, Y):", {a: int(b) for a, b in sorted(tab.items())})
    for i in (1, 2, 3):
        print(f"  plane {i}, unturned:", dict(sorted(Counter((label[both(x)], str(F(float(x @ y / 8)).limit_denominator(60))) for x in keep[i]).items())))
    # three-field couplings: charges add to zero; the right side allows U_i T_i T_i, U1 U2 U3 and T1 T2 T3
    def pick(ws, kind, hyper):
        return [z for z in map(np.array, ws) if label[both(z)] == kind and abs(z @ y / 8 - hyper) < 1e-9]
    up, down = np.zeros((3, 3, 3), int), np.zeros((3, 3, 3), int)
    ww = {k: sorted({x[1] for x in tw[k]}) for k in tw}
    for i, a, b in product(range(3), repeat=3):
        if a == b == i:
            q1, uc, dc = pick(ww[a + 1], "coloured doublet", 1 / 6), pick(ww[b + 1], "colour only", -2 / 3), pick(ww[b + 1], "colour only", 1 / 3)
            up[i, a, b] = any((x + z + h == 0).all() for x in q1 for z in uc for h in pick(keep[i + 1], "weak only", 1 / 2))
            down[i, a, b] = any((x + z + h == 0).all() for x in q1 for z in dc for h in pick(keep[i + 1], "weak only", -1 / 2))
    print("first-order Q u H: Higgs of plane i gives mass to family i:", [int(up[i, i, i]) for i in range(3)], "  Q d H:", [int(down[i, i, i]) for i in range(3)])
    tri = sum(1 for a in keep[1] for b in keep[2] for z in keep[3] if (a + b + z == 0).all() and (both(a), both(b), both(z)) == ((False, True), (False, True), (False, False)))
    print("first-order H(plane 1) Hbar(plane 2) N(plane 3), and with bars exchanged:", tri // 2, "couplings; N(plane 3):", [(x / 8).tolist() for x in keep[3] if both(x) == (False, False)])


def simple_roots_all(simple):
    pos = [simple[i:j].sum(0) for i in range(4) for j in range(i + 1, 5)]
    return np.array(pos + [-x for x in pos])


def higgs():
    """the doublets of the planes against the sign (even line, half turn that leaves it still) that keeps the ten;
    every 97th pair of unmoved lines (s, t), every third cut"""
    fix = np.array([x for x in SHORT if (x[PA] == x).all()])
    d = V[1][:8] // 2, V[2][:8] // 2
    keep = ((ROOTS @ fix.T) % 8 == 0) & ((ROOTS @ d[0]) % 8 == 0)[:, None] & ((ROOTS @ d[1]) % 8 == 0)[:, None]
    tens = coset(V[1], F(3, 2))
    tens = tens[(tens[:, 8:] == 0).all(1)][:, :8]
    out = Counter()
    for i, j in np.argwhere(keep.astype(np.int64).T @ keep.astype(np.int64) == 20)[::97]:
        s, t, g = fix[i], fix[j], ROOTS[keep[:, i] & keep[:, j]]
        if name(g) != "A4":
            continue
        sign = 1 - 2 * (int(tens[(np.abs(tens @ g.T) == 16).sum(1) == 12][0] @ t) % 32 // 16)
        r = 4 * ROOTS
        un = r[((r @ s) % 32 == 0) & ((r @ t) % 32 == 0) & ((r @ V[1][:8]) % 64 == 0) & ((r @ V[2][:8]) % 64 == 32)]
        five = un[(np.abs(un @ g.T) == 16).sum(1) == 8]
        for a in fix[::3]:
            cut = t + 2 * a
            if name(g[(g @ cut) % 16 == 0]) == "A1 A2":
                n = int(((five @ cut) % 64 == 0).sum())
                out["sign +1" if sign == 1 else "sign -1", {4: "doublets stay", 6: "triplets stay"}.get(n, n)] += 1
    print("sign that keeps the ten -> what the free cut leaves in each plane, number of cases:", dict(out))


def hidden(w, eta, most=24):
    """other hidden parts (r, u) for the same visible lines: turned fives and anti-fives of class 1"""
    s, t = w[1][:8] // 2, w[2][:8] // 2
    r = np.array([x for x in SHORT if (x[PB] != x).any()])
    r = r[(((r - r[:, PB]) @ ROOTS.T) % 8 != 0).any(1)]
    u = np.array([x for x in SHORT if (x[PB] == x).all() and x.any()])
    good = ((((r**2).sum(1) + s @ s) % 16 == 0) & (((r * r[:, PB]).sum(1) + s @ s) % 16 == 0))[:, None] & (((u**2).sum(1) + t @ t) % 16 == 0) & ((r @ u.T + s @ t) % 16 == 0)
    cases = np.argwhere(good)
    cases = cases[:: max(1, len(cases) // most)][:most]
    out = Counter()
    for i, j in cases:
        x, z = r[i], w.copy()
        for k in range(3):
            z[2 * k + 1][8:], z[2 * k + 2][8:] = 2 * x, 2 * u[j]
            x = x[PB]
        g = untwisted(z)[0]
        simple = su5_simple(g[(g[:, 8:] == 0).all(1)])
        c = dynkin([f[1] for f in twisted(z, torsion(eta), (1,))[1]], simple)
        out[name(g[(g[:, :8] == 0).all(1)]), tuple(c.get(q, 0) for q in ("0100", "0010", "0001", "1000"))] += 1
    print(f"{int(good.sum())} hidden parts, {len(cases)} tried: (hidden forces, class 1: tens, anti-tens, anti-fives, fives) ->", dict(out))


def house():
    """A3 = D3, three planes of two real directions.  h_i leaves plane i still as a momentum; lifted to SO(6) it flips one real
    direction in each of the other planes and, if o = 1, both of plane i (a phase -1 on its momentum)."""
    s = [np.array(m, complex) for m in (((0, 1), (1, 0)), ((0, -1j), (1j, 0)), ((1, 0), (0, -1)))]
    one = np.eye(2)
    gam = []
    for i in range(3):
        for a in (0, 1):
            m = np.eye(1)
            for j in range(3):
                m = np.kron(m, s[2] if j < i else s[a] if j == i else one)
            gam.append(m)
    def lift(flips):
        m = np.eye(8)
        for f in sorted(flips):
            m = m @ gam[f]
        return m
    res = {}
    for o1, o2 in product((0, 1), repeat=2):
        for d in (4, 5):
            f1, f2 = {3, 5} | ({0, 1} if o1 else set()), {1, d} | ({2, 3} if o2 else set())
            f3 = f1 ^ f2
            o3 = int({4, 5} <= f3)
            a, b, c = lift(f1), lift(f2), lift(f3)
            comm = int(np.allclose(a @ b, b @ a))
            res[o1, o2, o3] = (bool(comm), [int(round(np.trace(x @ x).real / 8)) for x in (a, b, c)])
    print("A3, momentum signs (o1,o2,o3) of the still planes -> (h1 and h2 commute on spinors, their squares on spinors)")
    for k, x in sorted(res.items()):
        print("  ", k, x)
    h = [lift(f) for f in ({0, 1, 2, 5}, {1, 2, 3, 4}, {0, 3, 4, 5})]
    # the round on the spinors: the matrix R with R g_i = g_(i+2) R
    rows = [np.kron(g.T, np.eye(8)) - np.kron(np.eye(8), gam[(i + 2) % 6]) for i, g in enumerate(gam)]
    t = np.vstack(rows)
    r8 = np.linalg.svd(t)[2][-1].conj().reshape(8, 8, order="F")
    r8 = r8 / np.linalg.norm(r8[:, 0])
    inv = np.linalg.inv(r8)
    im = r8 @ h[0] @ inv, r8 @ h[1] @ inv, r8 @ h[2] @ inv
    sg = [int(round((np.trace(im[i] @ h[(i + 1) % 3]) / 8).real)) for i in range(3)]
    print("   all three signs -1: squares", [int(round(np.trace(x @ x).real / 8)) for x in h], " all commute:", all(np.allclose(x @ y, y @ x) for x in h for y in h), " the round takes h1 -> h2 -> h3 -> h1 with signs", sg, " its cube is a number:", np.allclose(r8 @ r8 @ r8, (r8 @ r8 @ r8)[0, 0] * np.eye(8)))
    print("   classes of D3*/D3 under the round (0, v, s, c): (1/2,1/2,1/2) and (1/2,1/2,-1/2) go to themselves up to D3: unmoved")
    x1, x2 = np.array([F(1, 2), F(-1, 2), 0, 0]), np.array([F(1, 2), 0, F(-1, 2), 0])
    print("   as phases of SU(4): x1.x1 =", x1 @ x1, " x1.x2 =", x1 @ x2, " two factors plus spin:", 2 * (x1 @ x1) + F(1, 2), 2 * (x1 @ x2) - F(1, 4),
          " left V1.V1 = 1/2, V1.V2 = -1/4: differences", 2 * (x1 @ x1) + F(1, 2) - F(1, 2), 2 * (x1 @ x2) - F(1, 4) + F(1, 4), "(needed: integer, half-integer)")


def string(part):
    w, eta = build()
    print("W1, W3, W5:", *(w[[1, 3, 5]] / 8).tolist(), "W2 = W4 = W6:", (w[2] / 8).tolist(), "all rules of order two:", rules(w), sep="\n  ")
    if part == "hidden":
        hidden(w, eta)
    else:
        forces(w, *spectrum(w, eta))


if __name__ == "__main__":
    for part in sys.argv[1:] or ("signs", "house", "higgs", "spectrum", "hidden"):
        print("==", part, flush=True)
        {"signs": signs, "house": house, "higgs": higgs}.get(part, lambda part=part: string(part))()

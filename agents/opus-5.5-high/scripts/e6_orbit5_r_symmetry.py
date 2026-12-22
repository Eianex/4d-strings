"""Orbit 5: can an R-symmetry hold a flat vacuum with three families and no light u d d?

G = lattice of all labels (gauge charges, sector, right momentum, H-momentum; see `residue` in
e6_orbit5_flat_vacuum.py; the weights of colour and weak T3 are left out) modulo picture changes =
Z^11 + Z2 + Z6. W has no gauge charge: its class is torsion, (0, 4), of order 3. Hence a set S of
vevs leaves W charged if and only if some character of 3-power order is 1 on S and not on W;
characters of order 2 never see W, and those of order 6 only through their order 3 part.

Method (`search`), for a set of character orders, all combined with each other:
* the SM-neutral fields on which a set of characters is trivial form a mask. D-flat supports are
  closed under union, so the mask has one largest Cartan-flat support (`fv.support`, a
  floating-point LP). Cartan flatness is necessary for every D-flat point, whatever the off-diagonal
  components do, so the exclusions do not use the root-pair condition;
* the classes modulo the span of S (integer Hermite form, class `Mod`) give the refined index. The
  index of a smaller support is finer: if extra chiral fields (conjugates without a partner) remain
  for the largest support, every subset is excluded. This prunes the tree;
* roots: index-good characters of order 3 with W charged, and those of order 9 (`roots9`), one per
  orbit of the Weyl groups of A, D, E. Children: one more character with an exact joint index. The
  lists of characters shrink along a branch, and every support is visited once.
So every D-flat S that leaves W charged by a character of order 3 or 9 lies in a visited support
that has the same characters of the scanned orders. Operators are counted for the light classes,
with antisymmetry (d_i d_j and L_i L_j, i < j). `control` is the same search with W neutral; it must
find supports without u d d (R6026).

Limits: symmetries whose order has a prime power not scanned are not covered (default 2 and 3, and
their products; the option adds others: 4 and 5 are practical). W may also be visible only to
characters of order 27 or more; those roots are not covered. Nor are extra symmetries of order 9
with W neutral. Three light families must be guaranteed by the index. An allowed operator may still
have a zero coefficient: the statement is that no symmetry forbids it.

`kahler`: products of chiral fields and conjugates, Q u H_d^dagger x (k SM-neutral components or
conjugates), neutral in G (no charge of W), with a nonzero random SU(3)^5 invariant (as in
e6_orbit5_repair.py). `steps`: numbers of picture changes that also balance the labels exactly. The
F-term that turns this into a mass comes from supersymmetry breaking and is not computed.
Run: PYTHONPATH=src python agents/opus-5.5-high/scripts/e6_orbit5_r_symmetry.py [orders | --kahler]
(6 min for orders 2 3, 12 min for 2 3 4 5; --kahler 25 s)
"""

import itertools
import sys
import time
from collections import Counter
from functools import cache

import e6_orbit5_family_vacuum as fv
import e6_orbit5_flat_vacuum as fl
import e6_orbit5_repair as rp
import e6_orbit5_yukawa_degree as yd
import numpy as np

SIX_Y = {"Q": 1, "u": -4, "d": 2, "L": -3, "e": 6, "Hu": 3}
OPS = (("u", "d", "d"), ("Q", "L", "d"), ("L", "L", "e"))


@cache
def group():
    """(map to G, orders, class of W)"""
    g = fl.residue([])
    assert g.orders[:2] == [2, 6] and not any(g.orders[2:])
    return g, g.orders, np.array(g(list(map(int, fl.TARGET))))


def cls(v):
    return np.array(group()[0](list(map(int, v))))


@cache
def fields(kind):
    return np.array([cls(s["v"]) for s in fl.pick(kind) for _ in range(s["n"])])


@cache
def neutral():
    """(classes, 11 gauge numbers) of the SM-neutral weights."""
    return (np.array([cls(s["v"]) for s in fl.neutral()]),
            np.array([[float(x) for x in s["small"]] for s in fl.neutral()]))


class Mod:
    """Canonical representatives of G modulo the span of ``rows``."""

    def __init__(self, rows):
        orders = group()[1]
        self.n, self.piv = len(orders), []
        rows = [list(map(int, r)) for r in rows]
        rows += [[o * (i == j) for j in range(self.n)] for i, o in enumerate(orders) if o]
        for c in range(self.n):
            while True:
                hit = [r for r in rows if r[c]]
                if len(hit) < 2:
                    break
                p = min(hit, key=lambda r: abs(r[c]))
                rows = [r if r is p else [a - r[c] // p[c] * b for a, b in zip(r, p, strict=True)]
                        for r in rows]
            if hit:
                rows = [r for r in rows if r is not hit[0]]
                self.piv.append((c, [-a for a in hit[0]] if hit[0][c] < 0 else hit[0]))
        self.free = self.n - len(self.piv)                         # unbroken U(1), Y included

    def __call__(self, x):
        x = list(map(int, x))
        for c, p in self.piv:
            q = x[c] // p[c]
            if q:
                x = [a - q * b for a, b in zip(x, p, strict=True)]
        return tuple(x)


def index(mod):
    """({kind: light classes}, number of conjugates without a partner)"""
    w, light, extra = group()[2], {}, 0
    for a, b in fl.PAIRS:
        x, y = Counter(map(mod, fields(a))), Counter(mod(w - f) for f in fields(b))
        light[a], extra = list((x - y).elements()), extra + sum((y - x).values())
    return light, extra


def light_ops(mod, light):
    """Numbers of u d d (of 9), Q L d (of 27) and L L e (of 9) of light fields that are allowed."""
    w, out = mod(group()[2]), []
    for word in OPS:
        sets = [itertools.combinations(light[k], word.count(k)) for k in dict.fromkeys(word)]
        out.append(sum(mod(np.sum(sum(t, ()), axis=0)) == w for t in itertools.product(*sets)))
    return tuple(out)


def characters(p):
    """Characters of order p (values 0..p-1 on the coordinates), one per class modulo Y, that pass
    the index alone; Y is used to make the first Q neutral."""
    orders, w, q = group()[1], group()[2], fields("Q")[0]
    j = next(i for i in range(len(orders) - 1, 1, -1) if np.gcd(q[i], p) == 1)
    free = [i for i in range(2, len(orders)) if i != j]
    head = [np.arange(0, p, p // int(np.gcd(p, o))) for o in orders[:2]] + [range(p)] * 3
    tail = np.array(list(itertools.product(range(p), repeat=len(free) - 3)), dtype=np.int64)
    out = []
    for h in itertools.product(*head):
        c = np.zeros((len(tail), len(orders)), dtype=np.int64)
        c[:, [0, 1, *free[:3]]] = h
        c[:, free[3:]] = tail
        c[:, j] = -(c @ q) * pow(int(q[j]), -1, p) % p
        out.append(c[joint(c, p, None)])
    out = np.concatenate(out)
    assert p % 3 == 0 or not ((out @ w) % p).any()
    return out


def codes(p, chars, mod):
    """Joint classes (character, class modulo ``mod``) of each pair of kinds, as integers."""
    w = group()[2]
    for a, b in fl.PAIRS:
        ids = {}
        x = [ids.setdefault(mod(f) if mod else 0, len(ids)) for f in fields(a)]
        y = [ids.setdefault(mod(w - f) if mod else 0, len(ids)) for f in fields(b)]
        yield (lambda c, a=a, x=x: (c @ fields(a).T) % p + p * np.array(x),
               lambda c, b=b, y=y: ((w - fields(b)) @ c.T).T % p + p * np.array(y),
               [p * i + r for i in sorted(set(y)) for r in range(p)])


def joint(chars, p, mod):
    """Rows of ``chars`` with no unpaired conjugate in the joint index with ``mod``."""
    ok = np.arange(len(chars))
    for left, right, values in codes(p, chars, mod):
        x, y = left(chars[ok]), right(chars[ok])
        good = np.ones(len(ok), bool)
        for r in values:
            good &= (x == r).sum(1) >= (y == r).sum(1)
        ok = ok[good]
    return ok


@cache
def weyl_permutations():
    """Permutations of the neutral weights by the Weyl groups of A, D and E."""
    def act(x):
        a, b = x
        return [(a, b), (-a, a + b), (a + b, -b), (b, -a - b), (-a - b, a), (-b, -a)]
    vs = [tuple(map(int, s["v"])) for s in fl.neutral()]
    at = {v: i for i, v in enumerate(vs)}
    return [[at[(*act(v[0:2])[i], v[2], *act(v[3:5])[j], *act(v[5:7])[k], *v[7:])] for v in vs]
            for i, j, k in itertools.product(range(6), repeat=3)]


@cache
def flat(key):
    return tuple(map(int, fv.support(neutral()[1], np.frombuffer(key, bool))))


def orbit_masks(masks):
    """One mask (bytes) per orbit of the Weyl groups of A, D and E."""
    done = set()
    for m in sorted(masks):
        if m not in done:
            a = np.frombuffer(m, bool)
            done |= {a[p].tobytes() for p in weyl_permutations()}
            yield m


def roots9():
    """Masks of the characters of order 9 with a good index and chi(W) = 1/3. Reduced mod 3 they are
    index-good characters of order 3 with W neutral, whose own largest support must have an exact
    index; each such class (one per Weyl orbit, 0 included) is lifted in all ways."""
    na, w, q, n = neutral()[0], group()[2], fields("Q")[0], len(group()[1])
    c = characters(3)
    c = c[(c @ w) % 3 == 0]
    j = next(i for i in range(n - 1, 1, -1) if q[i] % 3)
    free = [i for i in range(2, n) if i != j]
    tail = np.array(list(itertools.product((0, 3, 6), repeat=len(free))), dtype=np.int64)
    seen, out, total = set(), set(), 0
    for x in c:
        v = (na @ x) % 3
        if v.tobytes() in seen:
            continue
        seen |= {v[p].tobytes() for p in weyl_permutations()}
        s = flat((v == 0).tobytes())
        if not s or index(Mod(na[list(s)]))[1]:
            continue
        assert x[1] % 3 == 0
        a = np.zeros((len(tail), n), dtype=np.int64)
        a[:, 1], a[:, free] = 3, (tail + x[free]) % 9
        a[:, j] = -(a @ q) * pow(int(q[j]), -1, 9) % 9
        assert ((a @ w) % 9 == 3).all()
        a = a[joint(a, 9, None)]
        total += len(a)
        out |= {m.tobytes() for m in (a @ na.T) % 9 == 0}
    print(f"order 9, chi(W) = 1/3: {total} lifts with a good index, {len(out)} masks")
    return out


def search(orders, charged=True, stop=False):
    """{largest support: (unbroken U(1), light_ops) or None if extra chiral fields are left}.
    ``charged``: roots with chi(W) = 1/3 (the conjugates give the same masks), else neutral."""
    na, w = neutral()[0], group()[2]
    chars = {p: characters(p) for p in {3, *orders}}
    root = chars[3][(chars[3] @ w) % 3 == int(charged)]
    masks = {m.tobytes() for m in (root @ na.T) % 3 == 0}
    print(f"order 3, chi(W) = {int(charged)}/3: {len(root)} with a good index, {len(masks)} masks")
    chars = {p: c[((c @ w) % p == 0) & c.any(1)] for p, c in chars.items() if p in orders}
    zero = {p: (c @ na.T) % p == 0 for p, c in chars.items()}
    full = {p: np.arange(len(c)) for p, c in chars.items()}
    if charged:
        masks |= roots9()
    stack = [(flat(m), full) for m in orbit_masks(masks)]
    out, tops = {}, len(stack)
    while stack:
        s, lists = stack.pop()
        if s in out or not s:
            continue
        mod = Mod(na[list(s)])
        light, extra = index(mod)
        out[s] = None if extra else (mod.free, light_ops(mod, light))
        if extra:
            continue
        if stop and out[s][1][0] == 0:
            break
        on = np.zeros(len(na), bool)
        on[list(s)] = True
        lists = {p: i[joint(chars[p][i], p, mod)] for p, i in lists.items()}
        for p, i in lists.items():
            for m in np.unique(zero[p][i] & on, axis=0):
                if m.sum() < on.sum():
                    stack.append((flat(m.tobytes()), lists))
    print(f"   {tops} root masks up to Weyl groups")
    return out


def report(out):
    good = {s: x for s, x in out.items() if x}
    print(f"   {len(out)} supports, {len(good)} with exactly three families")
    print("   (u d d of 9, Q L d of 27, L L e of 9) allowed for light fields: supports")
    for k, n in sorted(Counter(x[1] for x in good.values()).items()):
        print("     ", k, n)


# ------------------------------------------------------------ operators with one conjugate Higgs

def kahler(word, conj, kmax):
    """First degree with a neutral, invariant product of ``word`` (kinds; ``conj``: position of the
    conjugate field) and up to kmax SM-neutral components or conjugates; [(fields, vevs)]."""
    co, n = rp.components(), len(rp.singlets()) and len(yd.LABEL)
    if len(yd.MULT) == n:                                          # conjugate multiplets
        yd.MULT.extend(dict(dynkin=[x["dynkin"][i ^ 1] for i in range(10)], rep=x["rep"] + "^+",
                            sector=x["sector"]) for x in list(yd.MULT))

    def bar(c):
        d = yd.MULT[c[0]]["dynkin"]
        return c[0] + n, tuple(rp.conjugate(tuple(d[2 * f:2 * f + 2]), i)
                               for f, i in enumerate(c[1]))

    def pick(kind):                                       # first colour, T3 = +1/2 of doublets
        (colour, t, y) = fl.KIND[kind]
        want = {(1, 0): (1, 0), (0, 1): (-1, 0), (0, 0): (0, 0)}[colour]
        return [c for c, x in co.items() if x[1:] == (want, t, y)
                and (t or yd.MULT[c[0]]["dynkin"][2:4] != [1, 1] or c[1][1] == 7)]
    vev = [(c, co[c][0]) for c in rp.singlets()]
    vev += [(bar(c), -v) for c, v in vev]
    vc = [cls(v) for _, v in vev]
    w0 = Mod([])                                                   # reduces the torsion part
    for k in range(kmax + 1):
        table, hits = {}, []
        for j in itertools.combinations_with_replacement(range(len(vev)), k):
            table.setdefault(w0(sum((vc[i] for i in j), 0 * vc[0])), []).append(j)
        for e in itertools.product(*map(pick, word)):
            s = [-1 if i == conj else 1 for i in range(len(word))]
            v = sum(x * co[c][0] for x, c in zip(s, e, strict=True))
            for j in table.get(w0(-cls(v)), ()):
                fs = tuple(bar(c) if x < 0 else c for x, c in zip(s, e, strict=True))
                ex = tuple(vev[i][0] for i in j)
                if rp.coefficient(tuple(sorted(fs + ex))):
                    tot = -(v + sum((vev[i][1] for i in j), 0 * v))[11:]
                    steps = [m for m in range(5) if tuple(map(int, tot[:9])) in fl.pictures(m)]
                    hits.append((fs, ex, steps))
        print(f"{' '.join(word)} (conjugate: {word[conj]}), degree {len(word) + k}:",
              len(hits), "component terms")
        if hits:
            break
    return hits


def show(c):
    x = yd.MULT[c[0]]
    return f"{x['rep'].replace(' ', '')}[{x['sector']}]#{c[0] % len(yd.LABEL)}"


def main_kahler():
    hits = kahler(("Q", "u", "L"), 2, 1)
    for (fs, ex), n in Counter((tuple(f[0] for f in h[0]), h[1][0][0]) for h in hits).items():
        print("   ", *(show((m,)) for m in fs), " x ", show((ex,)), f"({n} components)")
    print("    numbers of picture changes:", sorted({tuple(h[2]) for h in hits}))
    on = {name: {rp.component(s) for s, _ in fl.vacuum(name)} for name in fl.VACUA}
    for name, vac in on.items():
        mod = Mod([cls(rp.components()[c][0]) for c in vac])
        light, _ = index(mod)
        print(f"   {name}: terms whose vev is on, with light Q, light u in its classes:",
              [(show(h[0][0]), *(light[k].count(mod(cls(rp.components()[f][0])))
                                 for k, f in zip("Qu", h[0][:2], strict=True)))
               for h in hits if h[1][0] in vac])


def main(args):
    if "--kahler" in args:
        return main_kahler()
    orders = tuple(map(int, args)) or (2, 3)
    t = time.time()
    _, o, w = group()
    print("G:", o, " W:", w)
    ctl = search((2, 3), charged=False, stop=True)
    print("control, W neutral: a support without u d d:",
          [(len(s), x) for s, x in ctl.items() if x and x[1][0] == 0])
    for name in fl.VACUA:
        mod = Mod([cls(s["v"]) for s, _ in fl.vacuum(name)])
        light, extra = index(mod)
        print(f"control, direction {name}: extra {extra}, operators", light_ops(mod, light))
    print(f"--- W charged, orders {orders}")
    report(search(orders))
    print(f"   {time.time() - t:.0f} s")
    return None


if __name__ == "__main__":
    main(sys.argv[1:])

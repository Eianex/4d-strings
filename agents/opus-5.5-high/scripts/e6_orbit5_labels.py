"""Non-gauge labels of every chiral field of orbit 5: sector, H-momentum, right-moving momentum.

Method. e6_orbit_toral.py replaces the left twist by a rest R times a shift. Here the same is done
on the right. The pure right sublattice of Gamma is computed, not assumed. On each block the twist
is written as the product of the reflections of a simple system, i.e. a Coxeter element, which is
conjugate to the shift rho/h (h = 3 for A2, 6 for D4). The signs of the lifted reflections are
followed as on the left, and their difference is checked to be a character. What is left of the
twist only moves left-movers, so the exact engine (front_a3) gives every massless state with its 14
gauge charges and its six right-moving momenta p. The gauge table must equal the stored one.

Conserved labels. p and the H-momentum r (bosonic) are conserved up to picture changes, which add a
root of height +-1 mod 3 of A2 with r_2 +-1, height +-1 mod 6 of D4 with r_1 +-1, or height 3 mod 6
of D4 with r_3 +-1. R3 = height_A2 - r_2 mod 3, R6 = height_D4 - r_1 - 3 r_3 mod 6; W has R3 = 1 and
R6 = 4. `beyond_gauge` gives the group of these labels modulo the ones that are functions of the
gauge charges: total labels of all gauge-neutral integer combinations of the fields, modulo picture
changes. `gauge_order` does it for one label: 1 means that a gauge rotation reproduces the label.
`matter_terms` compares the labels of u d d, Q L d and L L e products of equal gauge charge.
Classes are defined up to a common shift (conjugation by the right torus).
Run: PYTHONPATH=src python agents/opus-5.5-high/scripts/e6_orbit5_labels.py [--write] [orbit]
(orbit 5 by default, 100 s; orbit 0 is the control against section 8 of the note)
"""

import itertools
import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from math import lcm, prod

import e6_orbit_embeddings as em
import e6_orbit_spectra as es
import e6_orbit_toral as et
import sympy as sp
from sympy.matrices.normalforms import smith_normal_form

from strings4d import front_a3 as fa
from strings4d import front_b25 as f25
from strings4d.leech import short_vectors_exact

OUT = es.DATA.with_name("e6_orbit5_labels.json")
CARTAN = {"A2": sp.Matrix([[2, -1], [-1, 2]]),
          "D4": sp.Matrix([[2, -1, 0, 0], [-1, 2, -1, -1], [0, -1, 2, 0], [0, -1, 0, 2]])}
BLOCKS = (("A2", slice(0, 2), 3), ("D4", slice(2, 6), 6))
FACTORS = "ABCDE"
CLASS = {"A2": {None: "0", 0: "1", 1: "2"}, "D4": {None: "0", 0: "v", 2: "s", 3: "c"}}
HALF = Fr(1, 2)


def frac(x):
    x = sp.Rational(x)
    return Fr(int(x.p), int(x.q))


def pure_right(m):
    """Basis (N coordinates) of the vectors of Gamma without left-moving part."""
    left = m.coords[:, :24]
    den = sp.ilcm(*(sp.Rational(x).q for x in left))
    _, u, r = fa._int_row_reduce((den * left).tolist())
    b = sp.Matrix(u[r:]) * m.coords
    assert b[:, :24].is_zero_matrix
    return b[:, 24:]


def coxeter(m, kind, at):
    """(simple roots, the same roots in the order whose reflections multiply to the twist)."""
    g, th, c = m.gn[at, at], m.theta[at, at], CARTAN[kind]
    one = sp.eye(g.rows)
    roots = [r for r in (sp.Matrix([v]) for v in short_vectors_exact(g.tolist(), 2))
             if (r * g * r.T)[0] == 2]
    assert len(roots) == {"A2": 6, "D4": 24}[kind]

    def go(sim):
        if len(sim) == g.rows:
            for order in itertools.permutations(sim):
                u = one
                for r in order:
                    u = u * (one - g * r.T * r)
                if u == th:
                    return sim, list(order)
            return None
        for r in roots:
            if all((r * g * s.T)[0] == c[len(sim), k] for k, s in enumerate(sim)):
                got = go([*sim, r])
                if got:
                    return got
        return None
    return go([])


def rho_vector(kind, simple):
    co = CARTAN[kind].inv() * sp.ones(len(simple), 1)
    return sum((k * r for k, r in zip(co, simple, strict=True)), sp.zeros(1, len(simple)))


def toralise_right(m, rest, shift):
    """(twist acting on the left only, shift with right part) equivalent to (rest, shift)."""
    n, gram, one = 28, m.gram, sp.eye(28)
    conv = m.form * m.coords.T * gram.inv()
    axes, rho = [], sp.zeros(1, 30)
    for kind, at, h in BLOCKS:
        simple, order = coxeter(m, kind, at)
        where = slice(24 + at.start, 24 + at.stop)
        rho[:, where] = rho_vector(kind, simple) / h
        for r in order:
            x = sp.zeros(1, 30)
            x[:, where] = r
            axes.append(x * conv)
    refl = [one + gram * r.T * r for r in axes]              # right roots have norm -2
    u = one
    for t in refl:
        u = u * t
    new = u.inv() * rest
    assert new * u == u * new
    assert all((r * new) == r for r in axes)
    low = sp.Matrix(n, n, lambda i, j: gram[i, j] if i > j else gram[i, i] / 2 if i == j else 0)

    def cocycle(x):
        return ((x * low * x.T - low).applyfunc(lambda t: int(t) % 2), et.lifts(gram, x, one)[0])

    def quad(data, r):
        d, line = data
        return (sum(x * y for x, y in zip(line, r, strict=True))
                + sum(d[i, j] * r[i] * r[j] for i in range(n) for j in range(i + 1, n) if d[i, j]))

    full, part = cocycle(rest), cocycle(new)

    def sign(r):
        s, v = quad(full, r) - quad(part, r * u), r
        for a, t in zip(axes, refl, strict=True):
            s -= (v * gram * a.T)[0] * (a * low * v.T)[0]
            v = v * t
        return s % 2

    line = sp.Matrix([[sign(one.row(i)) for i in range(n)]])
    assert all(sign(one.row(i) + one.row(j)) == (line[i] + line[j]) % 2
               for i in range(n) for j in range(i + 1, n))          # the difference is a character
    char = line * gram.inv() / 2 * m.coords
    char[:, 24:] = sp.zeros(1, 6)          # its right part is a conjugation by the right torus
    average = sum((new**i for i in range(6)), sp.zeros(n)) / 6
    h = shift + char * conv * average + rho * conv
    assert h * new == h
    return new, h


def states(i):
    """(gauge table, massless left-handed states with all labels) of orbit i, first shift."""
    m = es.model(json.loads(es.DATA.read_text())[i])
    pr = pure_right(m)
    assert pr.rows == 6 and abs(pr.det()) == 1               # Gamma n right = N = A2 + D4 exactly
    x = sp.Symbol("x")
    print(f"orbit {i}: pure right lattice = A2 + D4 (index 1, det {m.gn.det()}); twist",
          [sp.factor(m.theta[at, at].charpoly(x).as_expr()) for _, at, _ in BLOCKS],
          "= product of the reflections of a simple system on each block")
    rest, shift, ang = et.toralise(m)
    old = f25.orbifold(m, next(iter(f25.chiral_shifts(m).values())), "Z6-II")
    new, h = toralise_right(m, rest, shift)
    orb = fa.Orbifold(6, old.gram_l, old.gram_r, new, [0] * 28, ang, [], old.v)
    orb.h = [frac(t) for t in sp.Matrix([old.h]) + h]
    assert orb.I.signature == (14, 6)
    # the 14 left charges, in the basis of e6_orbit_toral.py
    ref = fa.Orbifold(6, old.gram_l, old.gram_r, rest, [0] * 28, ang, old.phiR, old.v)
    base = ref.I.basis * m.coords
    assert base[:, 24:].is_zero_matrix
    up = sp.Matrix(orb.I.G.tolist()).inv() * orb.I.basis * m.coords
    down, gi = up * m.form * base.T, sp.Matrix(ref.I.G.tolist()).inv()
    spec, rows = {}, []
    for k in range(6):
        spec[k] = Counter()
        for (q, r, e), n in orb.sector(k).items():
            q = sp.Matrix([[sp.Rational(t.numerator, t.denominator) for t in q]])
            left = tuple(map(frac, q * down))
            spec[k][left, r, e] += n
            rows.append((k, left, r, (q * up)[:, 24:], n))
    table = et.table(spec, gi)
    assert table == json.loads(et.OUT.read_text())[f"orbit {i}, first shift"]
    print("  every state with its right-moving momentum; gauge table equal to the stored one")
    simple = sp.Matrix([s for f, _ in et.simple_roots(spec, gi) for s in f])
    dual = sp.Matrix([row * 2 / (row * gi * row.T)[0]
                      for row in (simple.row(j) for j in range(simple.rows))]) * gi
    u1 = sp.Matrix.hstack(*(simple * gi).nullspace()).T * gi
    frames = [(at, coxeter(m, kind, at)[0], m.gn[at, at], rho_vector(kind, coxeter(m, kind, at)[0]))
              for kind, at, _ in BLOCKS]
    out = []
    for k, left, r, p, n in rows:
        if r[0] != -HALF or r[1:] == (-HALF,) * 3:                       # drop gauginos
            continue
        x = sp.Matrix([[sp.Rational(t.numerator, t.denominator) for t in left]]).T
        s = {"k": k, "r": tuple(t - HALF for t in r[1:]), "dyn": tuple(map(int, dual * x)),
             "u": tuple(map(frac, u1 * x)), "n": n}
        s["p"] = tuple(frac((p[:, at] * g * a.T)[0]) for at, sim, g, _ in frames for a in sim)
        s["height"] = tuple(frac((p[:, at] * g * rho.T)[0]) for at, _, g, rho in frames)
        out.append(s)
    return table, out


# ------------------------------------------------------------------ labels

def labels(s):
    """Labels of one state as numbers mod 1 (class characters, R charges over their order)."""
    p, r = s["p"], s["r"]
    r3, r6 = s["height"][0] - r[1], s["height"][1] - r[0] - 3 * r[2]
    assert r3.denominator == r6.denominator == 1
    return {"A2 class": (2 * p[0] + p[1]) / 3, "D4 class, v": p[2] + p[3] + (p[4] + p[5]) / 2,
            "D4 class, s": p[2] / 2 + p[3] + p[4] + p[5] / 2, "R3": r3 / 3, "R6": r6 / 6,
            "sector": Fr(s["k"], 6)}


def classes(s):
    """(A2, D4) fixed-point names of a theta^1 field: p = rho/h - omega."""
    out = []
    for (kind, at, h) in BLOCKS:
        om = [Fr(1, h) - x for x in s["p"][at]]
        assert sorted(om) == [0] * len(om) or sorted(om) == [0] * (len(om) - 1) + [1]
        out.append(CLASS[kind][om.index(1) if 1 in om else None])
    return tuple(out)


def neutral_combinations(st):
    """Basis of the integer combinations of the weights in ``st`` with zero gauge charge."""
    rows = [[*map(Fr, s["dyn"]), *s["u"]] for s in st]
    den = lcm(*(x.denominator for w in rows for x in w))
    _, u, r = fa._int_row_reduce([[int(x * den) for x in w] for w in rows])
    return [[int(x) for x in row] for row in u[r:]]


def gauge_order(st, kernel, f):
    """Smallest n such that n times the label f is a function of the gauge charges on ``st``."""
    v = [f(s) for s in st]
    return lcm(1, *(sum((c * x for c, x in zip(k, v, strict=True)), Fr(0)).denominator
                    for k in kernel))


def picture_changes():
    """Rows (p of A2, p of D4, r, sector) of the picture changes, and sector 6 = 0."""
    out = [[0] * 9 + [6]]
    for kind, _, h in BLOCKS:
        c = CARTAN[kind]
        n = c.rows
        for x in itertools.product(range(-2, 3), repeat=n):
            v = sp.Matrix([x])
            if (v * c * v.T)[0] != 2:
                continue
            dyn = [int(t) for t in v * c]
            for step in (1, -1):
                for plane, height in (((1, step),) if kind == "A2" else ((0, step), (2, 3))):
                    if (sum(x) - height) % h == 0:
                        r = [0, 0, 0]
                        r[plane] = step
                        out.append([*(dyn if n == 2 else [0, 0]), *(dyn if n == 4 else [0] * 4),
                                    *r, 0])
    return out


def beyond_gauge(st, kernel):
    """Invariant factors of (labels of the neutral combinations) / (picture changes)."""
    vec = [[*s["p"], *s["r"], Fr(s["k"])] for s in st]
    rows = [[sum((c * v[j] for c, v in zip(k, vec, strict=True)), Fr(0)) for j in range(10)]
            for k in kernel]
    ins = [list(map(Fr, x)) for x in picture_changes()]
    den = lcm(*(x.denominator for w in rows for x in w))
    h, _, rank = fa._int_row_reduce([[int(x * den) for x in w] for w in rows + ins])
    basis = sp.Matrix(h[:rank])
    hi, _, ri = fa._int_row_reduce([[int(x * den) for x in w] for w in ins])
    sub = sp.Matrix(hi[:ri])
    rel = sub * basis.T * (basis * basis.T).inv()
    assert rel * basis == sub and all(x.q == 1 for x in rel)
    d = smith_normal_form(rel, domain=sp.ZZ)
    fac = [abs(int(d[i, i])) for i in range(min(d.shape))]
    return [x for x in fac if x > 1], rank - ri


# ------------------------------------------------------------------ multiplets and tests

def peel(char):
    """{highest weight: multiplicity} of a character of su(3)^n in Dynkin labels."""
    char, out = Counter(char), Counter()
    while char := Counter({w: n for w, n in char.items() if n}):
        top = max(char, key=lambda w: (sum(w), w))
        n = char[top]
        assert n > 0 and min(top) >= 0
        out[top] += n
        parts = [em.su3_weights(*top[j:j + 2]) for j in range(0, len(top), 2)]
        for ws in itertools.product(*(x.items() for x in parts)):
            char[tuple(t for w, _ in ws for t in w)] -= n * prod(c for _, c in ws)
    return out


def name(top):
    part = {(1, 0): "3", (0, 1): "3b", (1, 1): "8", (2, 0): "6", (0, 2): "6b"}
    return " ".join(part[top[j:j + 2]] + FACTORS[j // 2] for j in range(0, len(top), 2)
                    if any(top[j:j + 2])) or "1"


def dimension(top):
    return prod((a + 1) * (b + 1) * (a + b + 2) // 2
                for a, b in (top[j:j + 2] for j in range(0, len(top), 2)))


def multiplets(st):
    group = defaultdict(Counter)
    for s in st:
        key = (s["k"], s["r"], s["u"], s["p"], s["height"])
        group[key][s["dyn"]] += s["n"]
    out = []
    for (k, r, u, p, height), char in group.items():
        lab = {"p": p, "r": r, "k": k, "height": height}
        x = labels(lab)
        for top, n in peel(char).items():
            out.append({"sector": k, "rep": name(top), "dynkin": list(top), "mult": n,
                        "u1": [str(t) for t in u], "H": [str(t) for t in r],
                        "p_A2": [str(t) for t in p[:2]], "p_D4": [str(t) for t in p[2:]],
                        "class": list(classes(lab)) if k == 1 else None,
                        "R3": int(3 * x["R3"]) % 3, "R6": int(6 * x["R6"]) % 6})
    assert sum(x["mult"] * dimension(x["dynkin"]) for x in out) == sum(s["n"] for s in st)
    return sorted(out, key=lambda x: (x["sector"], x["H"], x["rep"], x["u1"]))


def cubic_check(st):
    """Weight triples with zero gauge charge, sector 0 mod 6 and sum r = (-1, -1, -1), counted by
    'the right-moving momenta add up to zero'."""
    at, out = defaultdict(list), Counter()
    for s in st:
        at[s["dyn"], s["u"], s["k"], s["r"]].append(s)
    keys = list(at)
    for a, b in itertools.combinations_with_replacement(keys, 2):
        dyn = tuple(-x - y for x, y in zip(a[0], b[0], strict=True))
        u = tuple(-x - y for x, y in zip(a[1], b[1], strict=True))
        r = tuple(-1 - x - y for x, y in zip(a[3], b[3], strict=True))
        for z in at.get((dyn, u, -(a[2] + b[2]) % 6, r), ()):
            for x, y in itertools.product(at[a], at[b]):
                tot = [sum(t) for t in zip(x["p"], y["p"], z["p"], strict=True)]
                out[(x["k"], y["k"], z["k"]), not any(tot)] += 1
    return out


def triple_check(mult):
    """Orbit 0: gauge-neutral triples of theta^1 with one antitriplet of each factor. Section 8
    found 18, always with three different A2 and three different D4 classes."""
    by = defaultdict(list)
    for x in mult:
        if x["sector"] == 1:
            by[x["rep"]].append(x)
    good = [t for t in itertools.product(*by.values())
            if not any(sum(map(Fr, c)) for c in zip(*(x["u1"] for x in t), strict=True))]
    return len(good), Counter(tuple(len({x["class"][j] for x in t}) for j in (0, 1)) for t in good)


def matter_terms(st):
    """Orbit 5, integral reading of e6_orbit5_hypercharge.py (colour C, weak SU(2) in B, Y below):
    the products u d d, Q L d, L L e with two theta^1 fields and zero colour, T3 and Y. Returns
    {(sectors of the fields, R3, R6) of each of the three kinds: number of gauge charges}, taken
    over the total gauge charges that all three kinds reach with the third field in theta^3 or in
    the untwisted sector."""
    def y(s):
        d, u = s["dyn"], s["u"]
        return Fr(d[2] + 2 * d[3], 6) - Fr(4, 3) * u[0] - Fr(2, 3) * u[1]

    def kind(s):
        d = s["dyn"]
        coloured, doublet = any(d[4:6]), d[2] != 0
        if s["k"] == 1:
            return {(True, False, Fr(1, 3)): "d", (False, True, -HALF): "L"}.get(
                (coloured, doublet, y(s)))
        return {(True, True, Fr(1, 6)): "Q", (True, False, Fr(-2, 3)): "u",
                (False, False, Fr(1)): "e"}.get((coloured, doublet, y(s)))

    fields = defaultdict(set)
    for s in st:
        x = labels(s)
        if (s["dyn"][4:6] in ((1, 0), (-1, 1), (0, -1))) and kind(s) == "u":
            continue                                          # a triplet, not an antitriplet
        fields[kind(s)].add(((*s["dyn"], *s["u"]), s["k"], int(3 * x["R3"]), int(6 * x["R6"])))
    terms = {"udd": ("u", "d", "d"), "QLd": ("Q", "L", "d"), "LLe": ("e", "L", "L")}
    got = defaultdict(lambda: defaultdict(set))
    for t, names in terms.items():
        for fs in itertools.product(*(fields[n] for n in names)):
            q = tuple(map(sum, zip(*(x[0] for x in fs), strict=True)))
            if any(q[4:6]) or q[2]:
                continue
            got[q][t].add((tuple(x[1] for x in fs), sum(x[2] for x in fs) % 3,
                           sum(x[3] for x in fs) % 6))
    out = Counter()
    for v in got.values():
        if len(v) == 3:
            out[tuple((t, tuple(sorted(v[t]))) for t in terms)] += 1
    return out


def main(args):
    i = int(next((x for x in args if x != "--write"), 5))
    table, st = states(i)
    mult = multiplets(st)
    for x in mult:
        print(f"  theta^{x['sector']} {x['mult']} x {x['rep']:9s} u1", *x["u1"],
              "| H", *x["H"], "| p", *x["p_A2"], ";", *x["p_D4"], "| class", x["class"],
              "| R3", x["R3"], "R6", x["R6"])
    print("  Weyl states by sector", dict(Counter(s["k"] for s in st for _ in range(s["n"]))))
    print("  gauge-neutral weight triples allowed by H-momentum (sectors, p conserved):",
          dict(cubic_check(st)))
    sets = {"all": lambda s: True, "theta1": lambda s: s["k"] == 1,
            "theta1+theta3": lambda s: s["k"] in (1, 3), "untwisted": lambda s: s["k"] == 0}
    if i == 5:
        for terms, n in matter_terms(st).items():
            print(f"  {n} total charges shared by u d d, Q L d, L L e; (sectors, R3, R6):",
                  dict(terms))
        sets["(3b_B,3_D) of theta1"] = lambda s: s["k"] == 1 and any(s["dyn"][2:4])
        sets["(3b_B,3_D)+(3b_C,3_D)"] = lambda s: s["k"] == 1 and any(s["dyn"][2:6])
    else:
        print("  neutral theta^1 triples, (number of A2 classes, D4 classes):", triple_check(mult))
    summary = {}
    for key, cond in sets.items():
        sub = [s for s in st if cond(s)]
        ker = neutral_combinations(sub)
        orders = {n: gauge_order(sub, ker, lambda s, n=n: labels(s)[n]) for n in labels(sub[0])}
        orders["D4 v - sector"] = gauge_order(
            sub, ker, lambda s: labels(s)["D4 class, v"] - 3 * labels(s)["sector"])
        orders["D4 s - sector"] = gauge_order(
            sub, ker, lambda s: labels(s)["D4 class, s"] - 3 * labels(s)["sector"])
        summary[key] = {"orders": orders, "group": beyond_gauge(sub, ker)}
        print(f"  {key}: order of each label modulo gauge charges {orders}; group of all labels",
              "modulo gauge and picture changes (torsion, free rank)", summary[key]["group"],
              flush=True)
    if "--write" in args:
        assert i == 5
        OUT.write_text(json.dumps({
            "orbit": 5, "shift": "first", "ranks": table["ranks"], "levels": table["levels"],
            "note": "left-handed chiral multiplets; H bosonic; p in Dynkin labels, D4 node 2 is "
                    "the centre; class c: p = rho/h - omega_c; W has R3 = 1, R6 = 4",
            "multiplets": mult, "beyond_gauge": summary}, indent=0))


if __name__ == "__main__":
    main(sys.argv[1:])

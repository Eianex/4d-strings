# ruff: noqa: E501
r"""Independent rebuild of the 42-field limit point of 1968DD53FF16 from its charges alone (task relations-10, part 1).  Imports nothing of relations-3 to relations-9.

Input: data/relations10_charges.json (charges of all massless components, the character, the 42 names).  Whole numbers except where said.
1. class of every field = character mod 3; spectrum class AND charge together: what stays light under W with all class-0 vevs allowed.
2. the 42 fields: a whole-number charge y positive on all of them (no neutral product) and exact fractions |v|^2 > 0 with D = 0 for the 14 charges, the anomalous one included.
3. every product of up to 8 vevs with the charge of a mass or of an F equation (hash join of halves, compared as whole vectors); masses by augmenting paths.
4. count of the F equations: hidden roots are the differences of charges inside multiplets.  A root of the class of W gives an identity  sum_X F_X (root v)_X = 0  between F equations: the relations-9 count of free directions leaves it out.
Run: python FILE
"""

import itertools
import json
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

DATA = Path(__file__).resolve().parents[1] / "data"
d = json.loads((DATA / "relations10_charges.json").read_text())
name = [f"{a}.{b}" for a, b in d["comp"]]
co, typ = np.array(d["co"], dtype=np.int64), [tuple(t) for t in d["type"]]
free, tor = co[:, :14], co[:, 14]
assert d["div"] == [0] * 14 + [3] and not any(d["w"][:14])
assert all(v % 3 == 0 for v in d["x"]), "the character takes values in Z3"
x3 = np.array(d["x"]) // 3
s = pow(d["w"][14], -1, 3)
cls = (free @ x3 + s * tor) % 3                                             # W has class 1
one = [i for i, t in enumerate(typ) if t == (0, 0, 0, 0)]
zero, tee = [i for i in one if cls[i] == 0], [i for i in one if cls[i] == 1]
dim3 = {(0, 0): 1, (1, 0): 3, (0, 1): 3, (1, 1): 8, (2, 0): 6, (0, 2): 6}
T = sum(dim3[t[:2]] * (t[2] + 1) * f for t, f in zip(typ, free, strict=True))
S = [name.index(n) for n in d["sets of 42"][0]]
assert set(S) <= set(zero)


def rank(rows, p=2**31 - 1):
    a, r = [[int(v) % p for v in q] for q in rows], 0
    for c in range(len(a[0]) if a else 0):
        i = next((i for i in range(r, len(a)) if a[i][c]), None)
        if i is None:
            continue
        a[r], a[i] = a[i], a[r]
        k = pow(a[r][c], -1, p)
        a[r] = [v * k % p for v in a[r]]
        for i in range(r + 1, len(a)):
            if a[i][c]:
                f = a[i][c]
                a[i] = [(v - f * w) % p for v, w in zip(a[i], a[r], strict=True)]
        r += 1
    return r


def solve(m, b):
    """Exact solution of a square system in fractions."""
    n = len(m)
    a = [[Fraction(int(v)) for v in r] + [Fraction(int(z))] for r, z in zip(m, b, strict=True)]
    for c in range(n):
        i = next(i for i in range(c, n) if a[i][c])
        a[c], a[i] = a[i], a[c]
        a[c] = [v / a[c][c] for v in a[c]]
        for j in range(n):
            if j != c and a[j][c]:
                a[j] = [v - a[j][c] * w for v, w in zip(a[j], a[c], strict=True)]
    return [r[-1] for r in a]


def match(edges, rows, cols):
    """Largest matching, augmenting paths."""
    to = {}

    def go(i, seen):
        for j in cols:
            if (i, j) in edges and j not in seen:
                seen.add(j)
                if j not in to or go(to[j], seen):
                    to[j] = i
                    return True
        return False

    return sum(go(i, set()) for i in rows)


# 2. pointed, D = 0
C = free[S]
z = linprog(np.zeros(14), A_ub=-C, b_ub=-np.ones(len(S)), bounds=[(None, None)] * 14, method="highs")
y = np.rint(z.x * 5040).astype(np.int64)
assert (C @ y > 0).all() and y @ T < 0, "every field on is positive under y, and so is minus the sum of all charges"
lp = linprog(np.r_[np.zeros(len(S)), -1], A_eq=np.c_[C.T, np.zeros(14)], b_eq=-T, A_ub=np.c_[-np.eye(len(S)), np.ones(len(S))], b_ub=np.zeros(len(S)), bounds=[(0, None)] * 43, method="highs")
low = Fraction(lp.x[-1] / 2).limit_denominator(1000)
v = [Fraction(float(a)).limit_denominator(10**6) for a in lp.x[:-1]]
basis = []
for k in range(len(S)):
    if rank([C[i] for i in [*basis, k]]) == len(basis) + 1:
        basis.append(k)
rest = [k for k in range(len(S)) if k not in basis]
b = [-int(T[a]) - sum(v[k] * int(C[k, a]) for k in rest) for a in range(14)]
m = [[Fraction(int(C[k, a])) for k in basis] for a in range(14)]
den = np.lcm.reduce([q.denominator for q in b])
fix = [w / int(den) for w in solve([[int(a) for a in r] for r in m], [int(q * int(den)) for q in b])]
for k, w in zip(basis, fix, strict=True):
    v[k] = w
assert all(w > low / 2 for w in v) and all(sum(v[k] * int(C[k, a]) for k in range(len(S))) == -int(T[a]) for a in range(14)), "D = 0 in fractions, every field on"
print("42 fields: no neutral product, D = 0 exact, least 48 pi^2 |v|^2 =", float(min(v)), "| charges broken", rank(C))

# 3. products
MOST = 8
key = np.random.default_rng(11).integers(-(2**39), 2**39, 14)
h = C @ key
lev = [np.zeros((1, 0), np.int16)] + [np.array(list(itertools.combinations_with_replacement(range(len(S)), k)), dtype=np.int16) for k in range(1, MOST // 2 + 1)]
hv = [h[a].sum(1) if a.shape[1] else np.zeros(1, np.int64) for a in lev]
order = [np.argsort(a, kind="stable") for a in hv]
srt = [a[o] for a, o in zip(hv, order, strict=True)]


def products(target, least=1):
    """Exponents of all products of LEAST to MOST vevs with this charge."""
    out, t = set(), int(target @ key)
    for n in range(least, MOST + 1):
        a, c = n - n // 2, n // 2
        lo, hi = np.searchsorted(srt[c], t - hv[a], "left"), np.searchsorted(srt[c], t - hv[a], "right")
        for i in np.flatnonzero(hi > lo):
            for j in order[c][lo[i] : hi[i]]:
                out.add(tuple(sorted((*lev[a][i].tolist(), *lev[c][j].tolist()))))
    for q in out:
        assert (C[list(q)].sum(0) == target).all()
    return sorted(out, key=lambda q: (len(q), q))


bar = lambda t: (t[1], t[0], t[2], -t[3])  # noqa: E731
word = {(0, 1, 1, 1): "Q", (1, 0, 0, -4): "u", (1, 0, 0, 2): "d", (0, 0, 1, -3): "L", (0, 0, 0, 6): "e"}
light, heavy = {}, {}
for t, n in word.items():
    A, B = ([i for i, w in enumerate(typ) if w == k] for k in (t, bar(t)))
    # allowed by class alone: the largest rank that class allows
    most = sum(min(sum(cls[i] == c for i in A), sum(cls[j] == (1 - c) % 3 for j in B)) for c in range(3))
    edges = {(i, j) for i in A for j in B if (cls[i] + cls[j]) % 3 == 1 and products(-free[i] - free[j])}
    r = match(edges, A, B)
    heavy[n], light[n] = (r, most), (len(A) - r, len(B) - r)
print("pairs with a mass from products of at most 8 vevs of the set, and most allowed by class:", heavy, "| fields, partners left:", light)
assert all(a == b for a, b in heavy.values())
F = {i: products(-free[i], 2) for i in tee}
felt = [i for i in tee if F[i]]
print("F equations with terms", len(felt), "| with a single product to 8 vevs", [name[i] for i in felt if len(F[i]) == 1])
assert not any(products(np.zeros(14, dtype=np.int64)))

# 4. identities
roots = defaultdict(set)
mult = defaultdict(list)
for i in one:
    mult[d["comp"][i][0]].append(i)
cand = {tuple(np.r_[free[i] - free[j], (tor[i] - tor[j]) % 3].tolist()) for a in mult.values() for i in a for j in a if i != j}
pairs = json.loads((DATA / "relations10_roots.json").read_text())["roots"]  # which differences are roots, from the lattice (generic_count_sets.generators)
for q in pairs:
    assert tuple(q) in cand and tuple([-a for a in q[:14]] + [-q[14] % 3]) in {tuple(z) for z in pairs}
rc = {tuple(q): int((np.array(q[:14]) @ x3 + s * q[14]) % 3) for q in pairs}
at = {(tuple(free[i].tolist()), int(tor[i]), d["comp"][i][0]): i for i in one}
move = lambda i, q: at.get((tuple((free[i] + np.array(q[:14])).tolist()), int((tor[i] + q[14]) % 3), d["comp"][i][0]))  # noqa: E731
ident = {}
for q, c in rc.items():
    if c == 1:
        hit = [(name[move(i, q)], name[i]) for i in S if move(i, q) in felt]
        if hit:
            ident[q] = hit
n0 = [q for q, c in rc.items() if c == 0]
print("hidden roots", len(rc), "by class", dict(Counter(rc.values())), "| identities between the F that the set feels", len(ident))
for v_ in ident.values():
    print("    0 =", " + ".join(f"F({a}) {b}" for a, b in v_))
index = len(zero) - 14 - len(n0) - (len(tee) - sum(c == 1 for c in rc.values()))
near = []
for k in zero:
    if k not in S and linprog(np.zeros(14), A_ub=-free[[*S, k]], b_ub=-np.ones(len(S) + 1), bounds=[(None, None)] * 14, method="highs").status == 0:
        near.append(k)
gauge = {q for q in n0 for i in S if move(i, q) in near and move(i, q) is not None}
inside = len(S) + len(gauge) - 14 - len(gauge) - (len(felt) - len(ident))
print("class-0 fields", len(zero), "class of W", len(tee), "| index of neutral moduli minus class-t fields left", index, "| off fields that keep it pointed", [name[k] for k in near], "of which gauge", len(gauge))
print("free directions: inside the set", inside, "+ off fields that nothing holds", len(near) - len(gauge), "=", inside + len(near) - len(gauge), "(relations-9 said 2)")
assert (len(felt), len(ident), index, inside, len(near) - len(gauge)) == (28, 4, 5, 4, 2)

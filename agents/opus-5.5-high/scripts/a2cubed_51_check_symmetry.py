# ruff: noqa: E501
"""Content 51: exact group left by the 39 vevs, D = 0, anomalies, and what the group forbids (a2cubed-51-check).

Run: PYTHONPATH=agents/opus-5.5-high/scripts python FILE [set number]
Labels of a field: (charge 22, sector 2, r 3, right momentum 6). Trivial labels: sector (6, 0) and (0, 3), and one
picture change (r_i up by 6, right momentum down by one root of dbar X_i). Every state of the string, massive ones too, has
such a label, and every correlation function conserves it: the characters of labels / <trivial, vevs> are the exact
symmetries of the vacuum. Exact integers and fractions throughout.
"""

import itertools
import sys
from collections import Counter
from fractions import Fraction as Fr

import a2cubed_51_check_rules as ru
import numpy as np
from a2cubed_28_challenge_symmetries import Group, smith

short = Group.short


def labels(c):
    return np.hstack([c.q, c.n, c.r, c.pr]).astype(object)


def trivial(c, wall=True):
    rel = []
    for j, k in ((22, 6), (23, 3)):
        z = [0] * 33
        z[j] = k
        rel.append(z)
    for i in range(3):
        for e, _ in c.steps[i]:
            z = [0] * 33
            z[24 + i] = 6
            z[27:33] = [-x for x in e]
            rel.append(z)
    return rel


W = [0] * 24 + [6, 6, 6] + [0] * 6


class Quotient:
    """All labels (fields, W, trivial) modulo <K>: cyclic factors and the value of any label."""

    def __init__(self, gens, sub):
        gens = [list(map(int, x)) for x in (*gens, *sub)]
        b = short(np.array(gens, dtype=object))                       # echelon basis of the lattice of labels
        self.b, self.piv = b, [next(j for j, x in enumerate(r) if x) for r in b]
        s = short(np.array([self.coord(x) for x in sub], dtype=object))
        d, _, v = smith(s)
        self.v = np.array(v, dtype=object)
        self.keep = [i for i, x in enumerate(d) if abs(x) != 1]
        self.div = [abs(int(d[i])) for i in self.keep]

    def coord(self, x):
        x, out = [int(t) for t in x], []
        for r, p in zip(self.b, self.piv, strict=True):
            k, m = divmod(x[p], r[p])
            assert m == 0, "not in the lattice"
            out.append(k)
            x = [s - k * t for s, t in zip(x, r, strict=True)]
        assert not any(x)
        return out

    def value(self, x):
        z = (np.array(self.coord(x), dtype=object) @ self.v)[self.keep]
        return [int(a) % k if k else int(a) for a, k in zip(z, self.div, strict=True)]


def dflat(c, comps, v2):
    """Exact D terms: (c > 0 or None, off-diagonal pairs, rank of the vevs, roots that annihilate all)."""
    q = c.q[comps].astype(object)
    s = [sum(Fr(v) * int(x) for v, x in zip(v2, col, strict=True)) for col in q.T]
    t = [int(x) for x in c.q.sum(0)]
    xi = {-a / b for a, b in zip(s, t, strict=True) if b}
    ok = len(xi) == 1 and all(b or not a for a, b in zip(s, t, strict=True))
    off = [(i, j) for i in comps for j in comps if any((c.q[i] - c.q[j] == r).all() for r in c.roots)]
    rk = np.linalg.matrix_rank(c.q[comps].astype(float))
    left = [r for r in c.roots if not (c.q[comps] @ c.g @ r).any()]
    return (xi.pop() if ok else None), off, int(rk), left


ALL = {"Q": (3, 2), "Qb": (3, 2), "u": (3, 1), "ub": (3, 1), "d": (3, 1), "db": (3, 1), "L": (1, 2), "H": (1, 2),
       "e": (1, 1), "eb": (1, 1), "W3": (1, 3), "1": (1, 1)}


def anomaly(c, x, n):
    a = Counter()
    for k in c.mult:
        d3, d2 = ALL[c.name[k]]
        v = x[k]
        a["colour"] += v * (d2 if d3 == 3 else 0)
        a["weak"] += v * d3 * {1: 0, 2: 1, 3: 4}[d2]
        a["gravity"] += v * d3 * d2
    return {k: (v, v % n) for k, v in a.items()}


def main(which=0):
    c = ru.Content()
    s = c.d["sets"][which]
    comps = [c.neutral[tuple(k)] for k in s["set"]]
    print(len(comps), "vevs; neutral components", len(c.neutral), "multiplets", len({k[0] for k in c.neutral}))
    xi, off, rk, left = dflat(c, comps, [Fr(v) for v in s["v2"]])
    print("D = 0 with FI constant c =", xi, "| off-diagonal pairs", off, "| rank of vevs", rk, "of", c.d["rank"], "| roots left", len(left),
          "| all in Standard Model", all(any((r == t).all() for t in (*sm_roots(c),)) for r in left))
    lab = labels(c)
    y = c.q.astype(object) @ c.g.astype(object) @ c.y36.astype(object)
    fi = [int(x) for x in c.q.sum(0)]
    print("Tr Y", int(y.sum()), "norm of the anomalous direction", float(np.array(fi) @ c.g @ np.array(fi)) / 432**2)
    print("vevs neutral under Y and the Standard Model Cartan", not c.sm[comps].any())
    rel = trivial(c)
    vv = lab[comps].tolist()
    # the full group: 4 continuous directions (Cartan of colour, weak, Y) and a finite part
    full = Quotient([*lab.tolist(), W], [*rel, *vv])
    print("labels / <trivial, vevs>: divisors", full.div)
    # Standard Model invariant part of it: labels combined with all Standard Model charges removed
    x, n, w = character(c, full, lab)
    print("class of W", w, "mod", n)
    table = {}
    for k in c.mult:
        table.setdefault(c.name[k], Counter())[x[k]] += 1
    for k, v in table.items():
        print("  ", k, dict(v))
    print("vevs with X = 0:", all(x[tuple(k)] == 0 for k in s["set"]), "| neutral multiplets with X = 0, 1, 2:", dict(table["1"]))
    print("anomalies (sum over all massless fermions, then mod", n, "):", anomaly(c, x, n))
    parts(c, comps, lab, rel, x, n)
    return c, comps, x, n


def sm_roots(c):
    r = [c.a, c.b, c.a + c.b, c.wk]
    return [t * z for z in r for t in (1, -1)]


def character(c, full, lab):
    """The torsion character X, shifted by Standard Model Cartan charges so that it is constant on multiplets, 0 on Q, e and W3."""
    assert full.div.count(0) == 4
    t = [i for i, k in enumerate(full.div) if k]
    n = full.div[t[0]]
    assert len(t) == 1
    val = np.array([full.value(r)[t[0]] for r in lab.tolist()])
    w = full.value(W)[t[0]]
    # shift by colour, weak weights and 6Y with coefficients mod n (times 1/k for fractions of a turn: k = 1, 2, 3, 6)
    best = []
    for k in (1, 2, 3, 6):
        for a in itertools.product(range(n * k), repeat=4):
            z = (k * val + c.sm @ np.array(a)) % (n * k)
            if (z % k).any():
                continue
            z = z // k
            x = {m: {int(z[i]) for i in v} for m, v in c.mult.items()}
            if any(len(v) > 1 for v in x.values()):
                continue
            x = {m: v.pop() for m, v in x.items()}
            if all(x[m] == 0 for m in (*c.by["Q"], *c.by["W3"])):
                best.append(x)
        if best:
            break
    uniq = {tuple(x[k] for k in c.mult): x for x in best}
    print("choices constant on multiplets with X(Q) = 0:", len(uniq), "(k =", k, ")")
    for x in uniq.values():
        print("   ", {r: dict(Counter(x[m] for m in c.by[r])) for r in c.by if r != "1"})
    good = [x for x in uniq.values() if Counter(x[m] for m in c.by["u"]).most_common(1)[0][0] == 1]
    return good[0], n, w


def parts(c, comps, lab, rel, x, n):
    """Is the symmetry a gauge transformation alone? Characters of the charge lattice modulo the vev charges."""
    q = lab[:, :22]
    g = Quotient(q.tolist(), q[comps].tolist())
    print("gauge transformations that keep the vevs: divisors", g.div)
    print("gauge and sector labels only:", Quotient(lab[:, :24].tolist(), [*lab[comps, :24].tolist(), *[r[:24] for r in rel[:2]]]).div)
    t = [i for i, k in enumerate(g.div) if k]
    if t:
        val = {k: [g.value(q[i])[t[0]] for i in v] for k, v in c.mult.items()}
        ne = Counter((val[k][0], x[k]) for k in c.by["1"])
        print("   its values against X on the Standard Model singlets:", dict(ne))


if __name__ == "__main__":
    main(*map(int, sys.argv[1:]))

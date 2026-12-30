# ruff: noqa: E501, E741
r"""core-m1mark: does M1 (551D40AD725A) carry the remainder of three of step 3?  (report core-m1mark.md, R14360 to R14379)

Five counts modulo 3 of every stored field, all read from its right side or its class A^a B^b:
  p3  class of the right momentum in plane 3 (the count of R14165);  a, b  class of the two operations;
  tA  J1 + J2 + J3 and tB = J1 - J2: phase of the right state under the thirds of A and B (J_k: turn of plane k, core_rules23.py)
fields : hypothesis on plane 3, the five counts of every charged field, handed fields (net number of the full charge), choices of the count
gauge  : the 959 stored couplings; are the counts phases of the forces, which forces; the left vector behind p3
rules  : what the counts allow with every value off (masses, proton)
points : what the fields that are on leave, at the stored points
Run: CORE_DATA=<stored data> PYTHONPATH=src:agents/opus-5.5-high/scripts python core_m1mark.py fields gauge rules points      (half a minute)
"""
import itertools
import sys
from collections import Counter, defaultdict
from fractions import Fraction as F

import core_m1law as cl
import cypari2
import numpy as np

pari = cypari2.Pari()
pari.allocatemem(10**9, silent=True)
TAGS = ("p3", "a", "b", "tA", "tB")
FAMILY = ("Q", "u", "d", "L", "e")


class Marks:
    def __init__(self):
        self.M = cl.M1()
        self.f = self.M.f["fields"]
        self.q, self.lab, _, _ = cl.labels(self.M)
        self.ch = [tuple(x["charge"]) for x in self.f]
        self.name = [f"{x['m']}.{x['h']}" for x in self.f]
        self.J, self.V = [], []
        for x in self.f:
            p, r = x["pr"], x["r"]
            J = [F(r[k], 6) - F(v, 12) for k, v in enumerate((p[0] + p[1], p[2] + p[3], -p[4] - p[5]))]
            assert all(j.denominator == 1 for j in J) and (p[5] - p[4]) % 4 == 0
            self.J.append([int(j) for j in J])
            self.V.append(((p[5] - p[4]) // 4 % 3, x["n"][0] % 3, x["n"][1] % 3, int(sum(J)) % 3, int(J[0] - J[1]) % 3))
        c = Counter(self.ch)
        self.net = [c[z] - c.get(tuple(-v for v in z), 0) for z in self.ch]
        self.kind = [self.species(*map(int, z)) for z in self.lab]
        t = cl.data("chosen_551d_quartic.json")
        self.terms = [t_ for k in ("C3", "lambda") for t_, v in t[k] if abs(v) > 1e-6]

    @staticmethod
    def species(a, b, w, y):
        """name from the highest weight; None for the other components"""
        if min(a, b, w) < 0:
            return None
        r, w, y = cl.name(a, b, w, y)
        o = (r if abs(r) in (1, 8) else -r, w, -y)
        return cl.NAMES.get((r, w, y)) or ("anti-" + cl.NAMES[o] if o in cl.NAMES else {(1, 1, 0): "neutral", (8, 1, 0): "octet", (1, 3, 0): "weak triplet"}[r, w, y])

    def of(self, *names):
        return [i for i, k in enumerate(self.kind) if k in names]

    def is_function(self, rows, mods, columns=range(5)):
        """is each count a combination of the rows (free real coefficients; mods: whole multiples of 1/mods)?  Yes iff every relation of the rows is a relation of the count modulo 3"""
        n, e = len(self.f), [i for i, m in enumerate(mods) if m]
        A = pari.matrix(len(rows), n + len(e), [int(v) for i, r in enumerate(rows) for v in [*r, *(mods[i] if i == j else 0 for j in e)]])
        K = pari.matkerint(A)
        K = [[int(K[i, j]) for i in range(n)] for j in range(int(pari.matsize(K)[1]))]
        return {TAGS[k]: all(sum(x * v[k] for x, v in zip(r, self.V, strict=True)) % 3 == 0 for r in K) for k in columns}


def dot(c, v):
    return sum(x * y for x, y in zip(c, v, strict=True)) % 3


def fields():
    m = Marks()
    s = defaultdict(set)
    for x in m.f:
        s[tuple(x["n"])].add((tuple(x["pr"][4:]), x["r"][2]))
    print("plane 3, classes with no third of A:", {n: sorted(v) for n, v in sorted(s.items()) if n[0] % 3 == 0}, "=> right momentum 0: B and the half turn A^3 neither turn nor shift it")
    print("fields", len(m.f), "| p3 =", dict(sorted(Counter(v[0] for v in m.V).items())))
    print("counts", TAGS, "; one line for each multiplet; * : no net number of its full charge")
    for k in (*FAMILY, "anti-Q", "anti-d", "anti-L", "anti-e", "octet", "weak triplet"):
        print("  ", k, "  ".join(f"{m.name[i]}{'' if m.net[i] > 0 else '*'} {''.join(map(str, m.V[i]))}" for i in sorted(m.of(k), key=lambda i: m.V[i])))
    H = [i for i, n in enumerate(m.net) if n > 0]
    S = [i for i in H if m.kind[i] in FAMILY]
    print("handed components", len(H), "| all five counts zero:", sum(not any(m.V[i]) for i in H), "| p3 zero:", sum(m.V[i][0] == 0 for i in H))
    print("not handed", len(m.f) - len(H), "| all five zero:", sum(not any(m.V[i]) for i, n in enumerate(m.net) if n <= 0), "| different vectors met", len(set(m.V)))
    print("handed Q, u, d, L, e:", len(S), "| p3 zero:", sum(m.V[i][0] == 0 for i in S), {k: f"{sum(m.V[i][0] == 0 for i in S if m.kind[i] == k)} of {sum(m.kind[i] == k for i in S)}" for k in FAMILY})
    nine = [(1, a, b, 0, 0) for a in range(3) for b in range(3)]
    print("the nine choices of p3 (p3 + x a + y b): zeros among them", {c[1:3]: sum(dot(c, m.V[i]) == 0 for i in S) for c in nine}, "| zero in every choice:", [(m.kind[i], m.name[i]) for i in S if all(dot(c, m.V[i]) == 0 for c in nine)])
    all_ = [c for c in itertools.product(range(3), repeat=5) if any(c) and next(x for x in c if x) == 1]
    z = {c: frozenset(i for i in H if dot(c, m.V[i]) == 0) for c in all_}
    best = min(all_, key=lambda c: len(z[c] & set(S)))
    print("121 single counts: fewest zeros among the handed Q, u, d, L, e", len(z[best] & set(S)), "with", best, [(m.kind[i], m.name[i]) for i in sorted(z[best] & set(S))], "| among all handed", min(map(len, z.values())))
    pairs = [t for t in itertools.combinations(all_, 2) if not z[t[0]] & z[t[1]]]
    print("two counts that never vanish together on a handed field:", len(pairs), "pairs, e.g.", pairs[0])
    same = [c for c in all_ if any(len({dot(c, m.V[i]) for i in S if m.kind[i] == k}) == 1 for k in FAMILY)]
    print("counts equal in all copies of one kind (Q, u, d, L or e), any kind:", len(same), "; in all copies of both Q and u:", sum(all(len({dot(c, m.V[i]) for i in S if m.kind[i] == k}) == 1 for k in "Qu") for c in all_))


def ours(m):
    G, rt = np.array(m.M.f["gram"], int), np.array(m.M.f["sm roots a, b, w"], int)
    y = [int(round(12 * v)) for v in m.M.f["6Y functional (6 q gram y / 432)"]]
    return G, rt, np.vstack([rt, y])


def outside(m):
    """charges with colour, weak force and Y projected out (exact, times a whole number)"""
    import sympy as sp
    G, _, B = ours(m)
    Bm, Gm = sp.Matrix(B.tolist()), sp.Matrix(G.tolist())
    P = sp.eye(22) - Gm * Bm.T * (Bm * Gm * Bm.T).inv() * Bm
    n = sp.ilcm(*[z.q for z in P])
    out = np.array(m.ch) @ np.array((P * n).tolist(), dtype=object).astype(int)
    assert not (out @ G @ B.T).any()
    return out


def gauge():
    m = Marks()
    print("stored couplings of three and four fields", len(m.terms), "| not adding to 0 modulo 3:", {t: sum(sum(m.V[i][k] for i in x) % 3 != 0 for x in m.terms) for k, t in enumerate(TAGS)})
    G, rt, _ = ours(m)
    C = np.array(m.ch)
    c, w, y = (m.lab[:, 0] - m.lab[:, 1]) % 3, m.lab[:, 2] % 2, m.lab[:, 3]
    hid = [r for r in np.array(m.M.f["roots"], int) if not any(r @ G @ s for s in rt)]
    H = [2 * (C @ G @ r) // (r @ G @ r) for r in hid]
    print("is each count a phase of ...")
    print("   all 22 left charges:", m.is_function(C.T, [0] * 22))
    print("   centre of colour, of the weak force, Y:", m.is_function([c, w, y], [3, 2, 0]))
    print("   the same and every charge of the hidden groups (", len(hid), "roots ):", m.is_function([c, w, y, *H], [3, 2, 0] + [0] * len(H)))
    print("   the charges outside colour, weak force and Y:", m.is_function(outside(m).T, [0] * 22))
    # the left vector behind p3: a vector of L* in the class that the exchange keeps, made invariant
    L = m.M.lat
    g = np.array(L.gram, float)
    dual = np.linalg.inv(L.L @ g @ L.L.T) @ L.L                                # rows: basis of L*
    whole = lambda v: np.abs((z := v @ g @ dual.T) - np.round(z)).max() < 1e-6          # noqa: E731    v in L
    found = []
    for d in dual:
        u = 2 * (d + d @ L.nu)                                                 # exchange invariant; 2 (1 + 1) = 1 modulo 3 on the class kept
        assert np.abs(u @ L.nu - u).max() < 1e-9 and whole(3 * u)
        if whole(u):
            continue
        x = 3 * (m.q @ g @ u)
        k = [(s, i, j) for s in (1, 2) for i in range(3) for j in range(3) if all(abs((v := x[n] - s * m.V[n][0] - i * m.V[n][1] - j * m.V[n][2]) - 3 * round(v / 3)) < 1e-4 for n in range(len(m.f)))]
        found.append(k)
    print("invariant left vectors u of L*, not in L:", len(found), "| 3 u.p = s p3 + i a + j b on the 272 fields, (s, i, j):", found)


def rules():
    m = Marks()
    X = outside(m)
    print("terms with every value off: total / allowed by the five counts / allowed by the forces too / and by the three plane counts (J sums to 1 in each plane)")
    k = {n: m.of(n) for n in (*FAMILY, "anti-L")}
    for tag, ks in (("Q u H", ("Q", "u", "anti-L")), ("Q d L", ("Q", "d", "L")), ("L e L", ("L", "e", "L")), ("u d d", ("u", "d", "d")), ("Q Q Q L", ("Q", "Q", "Q", "L")), ("u u d e", ("u", "u", "d", "e"))):
        n = Counter()
        for t in {tuple(sorted(t)) for t in itertools.product(*(k[x] for x in ks))}:
            a = all(sum(m.V[i][j] for i in t) % 3 == 0 for j in range(5))
            b = not X[list(t)].sum(0).any()
            assert a or not b                                                  # the counts never forbid what the forces allow
            n["all"] += 1
            n["counts"] += a
            n["forces"] += b
            n["planes"] += b and all(sum(m.J[i][j] for i in t) % 3 == 1 for j in range(3))
        print("  ", tag, n["all"], n["counts"], n["forces"], n["planes"])


def points():
    m = Marks()
    a, b = cl.data("core_m1both.json"), cl.data("core_m1ten.json")["points"]
    B = pari.mathnf(pari.matrix(22, len(m.ch), [c[k] for k in range(22) for c in m.ch]))
    for tag, names in ({t: v["names"] for t, v in a.items() if t in ("P1", "P2") or "draw" in t} | {"ten fields, " + t: v["names"] for t, v in b.items()}).items():
        on = [m.name.index(x) for x in names]
        S = {(0,) * 5}
        for i in on:
            S |= {tuple((t * x + y) % 3 for x, y in zip(m.V[i], s, strict=True)) for s in S for t in (1, 2)}
        O = pari.matinverseimage(B, pari.matrix(22, len(on), [m.ch[i][k] for k in range(22) for i in on]))
        d = [abs(int(e)) for e in pari.matsnf(O)]
        print(f"{tag}: {len(on)} fields on, p3 {dict(sorted(Counter(m.V[i][0] for i in on).items()))}; vectors generated {len(S)} of 243 => counts of three left: {243 // len(S) - 1}; finite phases of the forces left {[e for e in d if e > 1]}, continuous {len(d) and int(pari.matsize(B)[1]) - int(pari.matrank(O))}")


if __name__ == "__main__":
    for t in sys.argv[1:] or ("fields", "gauge", "rules", "points"):
        print("==", t)
        globals()[t]()

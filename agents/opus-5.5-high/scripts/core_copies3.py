# ruff: noqa: E501, E741
r"""core-copies3: does the third of a turn give the families by threes ?  (report core-copies3.md, R13780 to R13799)

hand   : exact fractions.  Even lattices of rank six that admit the scalar third on one side only: discriminant 3 or 27 (E6, A2^3).  On E6 the right translations d with (1 - z) d in E6,
         modulo E6*: a group 3 x 3 whose commutator in the class of z is a third root of one, so every copy number is a multiple of three.  On A2^3 the group is trivial.
         What the half turn of the sixth and the turn (0,1,-1)/3 do to that group.
table  : M1, M61, M62 (right lattice A2^3, engine of a2cubed-check) and M56 (right lattice E6): net Q, u, d, L, e of every class of the operations
handed : M56 and the stored Z3 x Z3 (right side) string z3xz6 A6 on E6: net numbers of handed types that are not multiples of three
Run: CORE_DATA=<folder with the stored data> PYTHONPATH=src:agents/opus-5.5-high/scripts python core_copies3.py hand | table | handed        (a few minutes in all)
"""
import itertools
import json
import os
import sys
from collections import Counter, defaultdict
from fractions import Fraction as F
from pathlib import Path

import numpy as np

DATA = Path(os.environ.get("CORE_DATA", Path(__file__).resolve().parents[1] / "data"))
A2 = np.array([[2, -1], [-1, 2]])
G = np.kron(np.eye(3, dtype=int), A2)                                       # Gram matrix of A2^3; vectors = integers over 9 in simple roots
T = np.array([[0, -1], [1, -1]])                                            # third of a turn of one A2 (columns: images of a1, a2)
KINDS = ("Q", "u", "d", "L", "e")


# ------------------------------------------------------------------ by hand, checked
def block(*k):
    m = np.zeros((6, 6), int)
    for i, p in enumerate(k):
        m[2 * i:2 * i + 2, 2 * i:2 * i + 2] = np.linalg.matrix_power(T, p % 3)
    return m


def hand():
    z = block(1, 1, 1)
    assert (z.T @ G @ z == G).all() and round(np.linalg.det(np.eye(6) - z)) == 27
    # discriminant 3^k: signature 6 mod 8 of a 3-elementary form, Gauss sum = product over a_i x^2 / 3, a_i = +-1
    ok = []
    for k in range(7):
        for minus in range(k + 1):                                         # diagonal form with norms 2/3 (k - minus times) and 4/3 (minus times)
            g = np.prod([sum(np.exp(2j * np.pi * (n * x * x) / 3) for x in range(3)) / 3**.5 for n in [1] * (k - minus) + [2] * minus] or [1])
            if abs(g - np.exp(2j * np.pi * 6 / 8)) < 1e-9:
                ok.append(k)
    print("even, rank 6, discriminant group 3^k: k allowed by the Gauss sum", sorted(set(ok)), "; the third trivial on R*/R means (1 - z) R* inside R, so 3^k divides 27: k = 1 (copies sqrt(27/3) = 3) or 3 (copies 1)")
    w = np.array([F(2, 3), F(1, 3)], object)
    glue = np.concatenate([w, w, w])
    roots = np.eye(6, dtype=int).astype(object)
    pair = lambda x, y: sum(x[i] * int(G[i, j]) * y[j] for i in range(6) for j in range(6) if G[i, j])                                    # noqa: E731
    e6 = [*roots, glue]
    dual = lambda x, gen: all(F(pair(x, g)).denominator == 1 for g in gen)                                                                # noqa: E731
    ins = {"E6": lambda x: any(all(F(c).denominator == 1 for c in x - k * glue) for k in range(3)), "A2^3": lambda x: all(F(c).denominator == 1 for c in x)}
    inv = np.array([[F(int(round(v)), 3) for v in r] for r in 3 * np.linalg.inv(np.eye(6) - z)], object)
    half = {"half turn (1,1,0)/2": -block(0, 0, 0) + 2 * np.diag([0, 0, 0, 0, 1, 1]), "(0,1,-1)/3": block(0, 1, 2)}
    for name, gen in (("E6", e6), ("A2^3", [*roots])):
        N = {}
        for c in itertools.product(range(3), repeat=len(gen)):
            d = inv @ sum(a * g for a, g in zip(c, gen, strict=True))
            for r, k in N.items():
                if dual(d - r, gen):
                    N[r] = k + 1
                    break
            else:
                N[tuple(d)] = 1
            N = {(x if isinstance(x, tuple) else tuple(x)): k for x, k in N.items()}
            N = {Vec(x): k for x, k in N.items()}
        R = list(N)
        com = lambda a, b: pair(a, (np.eye(6, dtype=int) - z).astype(object) @ np.array(b, object)) % 1             # noqa: E731  Lepowsky: <(1 - z)^-1 x, y> with x = (1 - z) a, y = (1 - z) b
        assert all((com(a, b) + com(b, a)) % 1 == 0 for a in R for b in R)
        com3 = Counter(str(com(a, b)) for a in R for b in R)
        print(name, ": translations that commute with the third, modulo those that only see the left charge:", len(R), "; commutator phase in the class of the third:", dict(com3))
        if name == "E6":
            assert len(R) == 9 and all(ins["E6"]((np.eye(6, dtype=int) - z).astype(object) @ np.array(a, object)) for a in R)
            radical = [a for a in R if all(com(a, b) == 0 for b in R)]
            assert len(radical) == 1
            for h, m in half.items():
                if h.startswith("half"):
                    m = next(s for s in e6_halves(z, gen, ins["E6"]))
                m = m.astype(object)
                assert all(ins["E6"](m @ g) for g in gen) and (m @ z == z @ m).all()
                print("   ", h, ": translations unmoved", sum(dual(m @ np.array(a, object) - np.array(a, object), gen) for a in R), "of 9; sent to their opposite", sum(dual(m @ np.array(a, object) + np.array(a, object), gen) for a in R))


class Vec(tuple):
    __slots__ = ()

    def __rsub__(self, d):
        return d - np.array(self, object)


def e6_halves(z, gen, inside):
    """half turns (order 2, one still complex line) that keep E6 and commute with the third"""
    for c in itertools.product((-1, 0, 1), repeat=6):
        r = np.array(c)
        if r @ G @ r != 4:                                                   # the still plane of -1 on a D4 has least norm 4
            continue
        B = np.stack([r, z @ r], 1)
        g = B.T @ G @ B
        P = B @ np.round(6 * np.linalg.inv(g)).astype(int) @ B.T @ G         # 6 x projector
        m = np.array([[F(int(v), 3) for v in row] for row in P - 3 * np.eye(6, dtype=int)], object)
        if all(inside(m @ x) for x in gen):
            assert (m @ m == np.eye(6, dtype=int)).all() and np.trace(m) == -2
            yield m


# ------------------------------------------------------------------ stored strings
NAMES = {"Q": (0, 1, 1, 1), "u": (1, 0, 0, -4), "d": (1, 0, 0, 2), "L": (0, 0, 1, -3), "e": (0, 0, 0, 6)}
fold = lambda g: min(tuple(g), (-g[0] % 6, -g[1] % 3))                       # noqa: E731    class and inverse class


def low(c, k):
    """fields minus mirrors, read on one component"""
    return c[k] - c[tuple(-x for x in k)]


def nine():
    """M1, M61, M62: right lattice A2^3; right turns A = (1,1,-2)/6 and B = (1,-1,0)/3 (planes 1 and 2 may be exchanged)"""
    import a2cubed_check_models as cm
    import a2cubed_lattices as al
    import a2cubed_wide_filters as wf
    get = lambda f: {m["key"]: m for m in json.loads((DATA / f).read_text())["models"]}            # noqa: E731
    W, one = get("wide2_c.json"), get("a2cubed_wide.json")
    for name, m in (("M1", one["551D40AD725A"]), ("M61", W["7FC8358B7819"]), ("M62", W["8F71D8187AE6"])):
        x = list(al.cases().values())[int(m["case"])]
        lat = wf.Left(x.kinds, x.code.tolist(), x.perm, x.sign)
        o, t = (m["order"], m["torsion"]) if "order" in m else m["engine (order of planes, torsion)"]
        st = wf.Study(lat, {"h": m["432 h"], "s": m["432 s"], "frame": m["432 frame a, b, w, F"]}, o, t, cm.glue_vectors(lat))
        a, b, w, f = st.fr
        y = f - (4 * a + 2 * b) / 3 - w
        out = defaultdict(Counter)
        for g, c in st.sp.sector_of.items():
            for q, n in c.items():
                x = np.array(q) / 432
                r = [2 * lat.ip(x, v) / lat.ip(v, v) for v in (a, b, w)] + [6 * lat.ip(x, y)]
                out[fold(g)][tuple(int(round(float(v))) for v in r)] += n
        yield name, out


def rows(name, out):
    tot = Counter()
    s = {}
    for g in sorted(out):
        s[g] = {k: low(out[g], NAMES[k]) for k in KINDS}
        tot.update(s[g])
        if any(s[g].values()):
            print("  ", g, s[g])
    sign = 1 if sum(v["Q"] for v in s.values()) > 0 else -1
    print(name, "total", {k: sign * sum(v[k] for v in s.values()) for k in KINDS}, "" if sign == 1 else "(all signs above reversed)")


def m56():
    from core_m56 import string
    return string(51)[0]


def table():
    for name, out in nine():
        print(name, ": right lattice A2^3, discriminant 27; class (m, n) of A^m B^n with its inverse: net")
        rows(name, out)
    M = m56()
    print("M56 : right lattice E6, discriminant 3; class k of g^k, turn (1,1,-2)/6: net")
    pair = {"Q": ("Q+", "~Q+"), "u": ("u", "~u"), "d": ("d", "~d"), "L": ("L+", "Hu+"), "e": ("e", "~e")}
    for k in ((0,), (1, 5), (2, 4), (3,)):
        print("  ", k, {q: int(np.isin(M.K[M.at[a]], k).sum() - np.isin(M.K[M.at[b]], k).sum()) for q, (a, b) in pair.items()})
    print("   total", {q: len(M.at[a]) - len(M.at[b]) for q, (a, b) in pair.items()})


def handed():
    M = m56()
    c = Counter(tuple(np.round(p * 5040).astype(int).tolist()) for p in M.P)
    n = Counter(abs(low(c, k)) for k in c)
    print("M56, E6 with the half turn: left charge vectors by |net number|", dict(sorted(n.items())))
    out = Counter()
    for nm, s in M.al:
        lab = Counter(tuple(int(v) for v in x) for x in np.round(M.P @ np.asarray(s).T))
        for z in lab:
            if min(z) >= 0 and max(z) > 0 and nm[0] == "A" and len(s) > 1 and low(lab, z):
                out[nm, z] = low(lab, z)
    print("   handed types of one simple force, dominant weight: net", dict(out))
    for name, f in (("A6", "z3xz6_check_fields.json"),):
        d = json.loads((DATA / f).read_text())[name]
        F_ = d["fields"]
        print("z3xz6", name, ": right lattice E6, right turns (1,1,-2)/3 and (0,1,-1)/3, no half turn on the right")
        by, q = defaultdict(Counter), Counter()
        for x in F_:
            by[fold(x["sector"])][tuple(x["SM weight (l1, l2, 2T3, 6Y)"])] += 1
            q[tuple(x["charge"])] += 1
        rows(name, by)
        print("   left charge vectors by |net number|", dict(sorted(Counter(abs(low(q, k)) for k in q).items())))


if __name__ == "__main__":
    for a in sys.argv[1:]:
        print("==", a)
        globals()[a]()

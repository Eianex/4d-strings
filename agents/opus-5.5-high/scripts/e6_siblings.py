"""Every supersymmetric Z6-II model of the transposition kind without a half period (census).

Such a model is a pair (I, h): I = the even lattice of rank 14 fixed by theta, h = the shift modulo
I*. The seven orbits, their order-2 shifts without half period (S5, S5b, S5c) and all their order-3
shifts are pairs of this kind with I in ONE genus (determinant 3072 = 2^10 3). At generic plane-3
moduli the left-handed fermions depend on (I, h) only (`Only`), so the census needs no search:

`genus`    classes of the genus of J = (dual of I at 2)(2), even, determinant 48, by 3-neighbours;
           complete because sum 1/|Aut| equals the mass of Conway and Sloane (`mass`).
`orbits`   h = x/3 + y/2 (x in I/3I*, y in I/2I*) with level matching, x^2 = 0 mod 6 and y^2 = 0
           mod 4, up to the whole group O(I).
`scan`     for each h: the vectors F and the roots of colour and weak SU(2) at level 2 that give
           k_Y/k_2 = 5/3 and standard charges at every mass (e6_parent_first.embeddings), and the
           net content. Models with three families are stored with the content of theta and theta^3
           (independent of the moduli) and `outer` = |stabilizer of h in O(I)| / |Weyl group of the
           unbroken roots|: 1 means that no symmetry of the charges other than gauge rotations is
           left, 2 is the mirror symmetry of S5c.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE [--check ORB5 ORB0 | --run DIR]
     no option: the stored census. --run: everything again, 25 min.
"""

import json
import math
import pickle
import sys
import time
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path
from types import SimpleNamespace

import cypari2
import e6_parent_first as pf
import numpy as np
import sympy as sp
import verify_610_hamiltonian as vh
from mpmath import mp, mpf
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

pari = cypari2.Pari()
pari.allocatemem(10**9, 10**9, silent=True)
DATA = Path(__file__).resolve().parents[1] / "data" / "e6_siblings.json"


# ------------------------------------------------------------------ PARI

def to_pari(g):
    return pari.matrix(len(g), len(g), [int(x) for x in np.asarray(g).ravel()])


def from_pari(m, n):
    return np.array([[int(m[a, b]) for b in range(n)] for a in range(n)])


def lll(g):
    """Reduced Gram matrix."""
    for _ in range(3):
        t = from_pari(pari.qflllgram(to_pari(g)), len(g))
        g = t.T @ g @ t
    return g


def isometric(a, b):
    return pari.qfisom(to_pari(a), to_pari(b)) != 0


# ------------------------------------------------------------------ the genus

def rescaled_dual(g):
    """J = (dual at 2)(2); an involution between I (determinant 3072) and J (48)."""
    x = pf.even_dual(g) / 2
    return np.round(2 * x @ g @ x.T).astype(int)


def theta(g):
    """Half the numbers of vectors of norm 2, 4, 6, 8."""
    return tuple(int(x) for x in pari.qfrep(to_pari(g), 4, 1))


def neighbour(g, p, rng):
    """Random p-neighbour of an even lattice: ({x: x.u = 0 mod p} + u/p), u^2 = 0 mod 2 p^2."""
    n = len(g)
    while True:
        v = rng.integers(0, p, n)
        w = v @ g % p
        if not w.any() or int(v @ g @ v) % p:
            continue
        i = int(np.flatnonzero(w)[0])
        for k in range(2 * p):
            u = v.copy()
            u[i] += p * k
            if int(u @ g @ u) % (2 * p * p) == 0:
                break
        else:
            continue
        w = u @ g % p
        i = int(np.flatnonzero(w)[0])
        b = np.eye(n, dtype=int)
        b[:, i] = -w * pow(int(w[i]), -1, p) % p
        b[i, i] = p
        rows = np.vstack([p * b, u])
        h = pari.mathnf(pari.matrix(n + 1, n, [int(x) for x in rows.ravel()]).mattranspose())
        b = from_pari(h, n).T
        q = b @ g @ b.T
        assert not (q % (p * p)).any()
        return lll(q // (p * p))


def genus(start, seconds, seed=7):
    """[{i: Gram of I, theta: of J, aut: |O(I)|}]."""
    out, rng, total = [], np.random.default_rng(seed), mass()

    def add(j):
        t, i = theta(j), lll(rescaled_dual(j))
        if not any(c["theta"] == t and isometric(c["i"], i) for c in out):
            out.append({"j": j, "i": i, "theta": t, "aut": int(pari.qfauto(to_pari(i))[0])})
    add(lll(rescaled_dual(start)))
    end = time.time() + seconds
    while time.time() < end and abs(found(out) / total - 1) > 1e-9:
        c = max(rng.choice(len(out), 4), key=lambda k: out[k]["aut"])
        add(neighbour(out[c]["j"], 3, rng))
    return out


def found(classes):
    return float(sum(Fraction(1, c["aut"]) for c in classes))


def mass():
    """Conway-Sloane mass of even lattices of rank 14 and genus 2_II^(4, plus) 3^1."""
    mp.dps = 30
    n, s = 14, 7

    def diagonal(d, p, e):
        r = mpf(1) / 2
        for i in range(1, (d + 1) // 2):
            r /= 1 - mpf(p) ** (-2 * i)
        return r / (1 - e * mpf(p) ** (-d // 2)) if d % 2 == 0 else r
    std = 2 * mp.pi ** (-mpf(n * (n + 1)) / 4)
    for j in range(1, n + 1):
        std *= mp.gamma(mpf(j) / 2)
    for i in range(1, s):
        std *= mp.zeta(2 * i)
    std *= (mp.zeta(7, mpf(1) / 3) - mp.zeta(7, mpf(2) / 3)) / mpf(3) ** 7   # L(7, chi_-3)
    three = diagonal(13, 3, 0) / 2 * mpf(3) ** (mpf(13) / 2) / diagonal(14, 3, 0)
    two = diagonal(10, 2, -1) * diagonal(4, 2, 1) * 2 ** (20 - 14) / diagonal(14, 2, -1)
    return float(std * three * two)


# ------------------------------------------------------------------ shifts up to O(I)

def reduction(g, p):
    """(pivot columns of g mod p, X), X[k].g = 1 at the k-th pivot and 0 at the others."""
    n, r, piv = len(g), 0, []
    m = np.hstack([g % p, np.eye(n, dtype=int)])
    for c in range(n):
        k = next((i for i in range(r, n) if m[i, c]), None)
        if k is None:
            continue
        m[[r, k]] = m[[k, r]]
        m[r] = m[r] * pow(int(m[r, c]), -1, p) % p
        for i in range(n):
            if i != r:
                m[i] = (m[i] - m[i, c] * m[r]) % p
        piv.append(c)
        r += 1
    return piv, m[:r, n:]


def generators(g):
    """Generators of O(I) acting on row vectors, x -> x t."""
    a, out = pari.qfauto(to_pari(g)), []
    for m in a[1]:
        t = from_pari(m, len(g))
        t = t if (t.T @ g @ t == g).all() else t.T
        out.append(t.T)
    return out


def orbits(g):
    """[(x, y, size)], h = x/3 + y/2: one per orbit of O(I)."""
    ms, part = generators(g), []
    for p, mod in ((3, 3), (2, 4)):
        piv, lift = reduction(g, p)
        k = len(piv)
        q = np.array(np.unravel_index(np.arange(p**k), (p,) * k)).T
        x = q @ lift
        ok = np.flatnonzero(np.einsum("ni,ni->n", x @ g, x) % mod == 0)
        where = np.full(len(q), -1)
        where[ok] = np.arange(len(ok))
        weight = p ** np.arange(k - 1, -1, -1)
        part.append((x[ok], [where[q[ok] @ ((lift @ m @ g)[:, piv] % p) % p @ weight] for m in ms]))
    (x3, a3), (x2, a2) = part
    n2, n = len(x2), len(x3) * len(x2)
    cols = np.concatenate([(i[:, None] * n2 + j[None]).ravel().astype(np.int32)
                           for i, j in zip(a3, a2, strict=True)])
    rows = np.tile(np.arange(n, dtype=np.int32), len(ms))
    lab = connected_components(coo_matrix((np.ones(len(rows), np.int8), (rows, cols)),
                                          shape=(n, n)), directed=False)[1]
    first = np.unique(lab, return_index=True)[1]
    return [(x3[i // n2], x2[i % n2], int(s)) for i, s in zip(first, np.bincount(lab), strict=True)]


# ------------------------------------------------------------------ spectrum from (I, h)

class Only(pf.Generic):
    """Left-handed fermions at generic plane-3 moduli; `like` = any Model of the seven orbits."""

    def __init__(self, g, like):
        g = np.round(np.asarray(g)).astype(float)
        n, d = len(g), round(np.linalg.det(g))
        self.s, self.g, self.gl, self.ib = 1, g, g, np.eye(n)
        for k in ("v", "phil", "phir", "el", "er", "deg"):
            setattr(self, k, getattr(like, k))
        self.dual = self.igi = np.linalg.inv(g)
        self.vol, self.glue, two = math.sqrt(d), self._glue(g), d // 3
        assert d % 3 == 0 and two % 3

        def span(m):
            return pf.num(pf.span(sp.Matrix([[sp.Rational(int(round(x * d)), d) for x in r]
                                             for r in np.vstack([np.eye(n), m])])))
        # sector a: I, I*, I* without its 2-part, I* without its 3-part
        self.lat = {}
        for a, b in enumerate((np.eye(n), self.dual, span(two * self.dual), span(3 * self.dual))):
            q = np.round(6 * b @ g @ b.T).astype(int)
            b = from_pari(pari.qflllgram(to_pari(q)), n).T @ b
            self.lat[a] = b, b @ g @ b.T, np.linalg.inv(b)
        self.massless = {a: [r for r, e in self.right(a, 0, 0.) if abs(e) < 1e-6]
                         for a in range(4)}

    def points(self, a):
        b, q, inv = self.lat[a]
        c = a * self.h @ inv
        return vh.short(q, c - np.round(c), -2 * self.el[a]) @ b

    def left(self, h):
        """{(sector, 6 q): number}."""
        self.h, g, out = h, self.g, defaultdict(complex)
        k = {a: self.deg[1] * self._constant(a) for a in (2, 3)}
        for a in range(4):
            p = self.points(a)
            if not len(p):
                continue
            l2, q = np.einsum("ni,ij,nj->n", p, g, p), np.round(6 * p @ g).astype(int)
            gauss = self.gauss(a, p - a * h) if a > 1 else None
            for r in self.massless[a]:
                s = -int(round(2 * r[0]))
                if abs(s) != 1 or (a in (0, 3) and s < 0):
                    continue
                for i in range(len(p)):
                    for n, sg in self.left_osc(a, -l2[i] / 2 - self.el[a]):
                        th = vh.e(p[i] @ g @ h - r @ self.v) * sg
                        t = k[a] * gauss[i] * th if a > 1 else 0
                        tr = (sum(th**b for b in range(6)) / 6, self.deg[1],
                              (self.deg[2] + t) / 2, (self.deg[3] + 2 * np.real(t)) / 3)[a]
                        out[a, tuple(int(s * x) for x in q[i])] += n * tr
        res = {x: round(c.real) for x, c in out.items()}
        assert all(abs(c - res[x]) < 1e-5 and res[x] >= 0 for x, c in out.items())
        return {x: n for x, n in res.items() if n}


# ------------------------------------------------------------------ census

class Embeddings:
    """e6_parent_first.embeddings with the short vectors of I computed once."""

    def __init__(self, g):
        self.g, self.roots = g, pf.level_two_roots(g)
        self.vectors = {2: pf.of_norm(g, 2), 4: pf.of_norm(g, 4)}

    def __call__(self, h6):
        old = pf.level_two_roots, pf.of_norm
        pf.level_two_roots, pf.of_norm = lambda g: self.roots, lambda g, n: self.vectors[n]
        try:
            return pf.embeddings(self.g, h6)
        finally:
            pf.level_two_roots, pf.of_norm = old


SIMPLE = {(1, 2): "A1", (2, 6): "A2", (3, 12): "A3", (4, 20): "A4", (5, 30): "A5", (6, 42): "A6",
          (7, 56): "A7", (8, 72): "A8", (4, 24): "D4", (5, 40): "D5", (6, 60): "D6",
          (7, 84): "D7", (6, 72): "E6", (7, 126): "E7", (8, 240): "E8"}


def components(roots, g):
    """[(type, level, roots)] of the simple factors."""
    roots, out = np.array(roots, float).reshape(-1, len(g)), []
    ip, left = roots @ g @ roots.T, set(range(len(roots)))
    while left:
        c = [left.pop()]
        for i in c:
            near = {j for j in left if abs(ip[i, j]) > 1e-6}
            left -= near
            c += near
        norms = [round(float(ip[i, i]), 3) for i in c]
        rank, short = int(np.linalg.matrix_rank(roots[c])), norms.count(min(norms))
        if len(set(norms)) == 1:
            kind = SIMPLE[rank, len(c)]
        elif (rank, len(c)) == (4, 48):
            kind = "F4"
        else:
            kind = ("B" if short == 2 * rank else "C") + str(rank)
        out.append((kind, round(2 / max(norms)), roots[c]))
    return out


def weyl(kind):
    n, f = int(kind[1:]), math.factorial
    special = {"E6": 51840, "E7": 2903040, "E8": 696729600, "F4": 1152}
    return special.get(kind) or {"A": f(n + 1), "D": 2 ** (n - 1) * f(n), "B": 2**n * f(n),
                                 "C": 2**n * f(n)}[kind[0]]


def scan(cl, hs, like):
    """(statistics, models with three families) of one lattice."""
    g, count, models = cl["i"], Counter(), []
    emb, only = Embeddings(g), Only(g, like)
    for x, y, size in hs:
        h6 = np.round((2 * x + 3 * y) @ g).astype(int)
        es = emb(h6)
        if not es:
            count["no embedding"] += 1
            continue
        states, ferm, twisted = only.left(x / 3 + y / 2), Counter(), Counter()
        for (a, q), n in states.items():
            ferm[q] += n
            if a in (1, 3):
                twisted[q] += n
        got, kinds = set(), defaultdict(list)
        for e in es:
            c = pf.content(ferm, e)
            n = pf.families({z: c.get(z, 0) - c.get(pf.bar(z), 0) for z in {*c, *map(pf.bar, c)}})
            got.add(None if n is None else abs(n))
            if n in (3, -3):
                c = pf.content(twisted, e)
                if n < 0:
                    c, e = {pf.bar(z): m for z, m in c.items()}, tuple(-t for t in e)
                kinds[tuple(sorted(c.items()))].append(e)
        for n in got:
            count[n] += 1
        if kinds:
            un = [r / 2 for r in emb.roots if r @ h6 % 6 == 0] + [
                r for r in emb.vectors[2] if r @ h6 % 6 == 0]
            parts = components(un, g)
            tr = np.array([sum(q[i] * n for q, n in ferm.items()) for i in range(14)]) / 6
            stab = cl["aut"] // size
            w = math.prod(weyl(t) for t, *_ in parts)
            assert stab % w == 0
            models.append({"x": x.tolist(), "y": y.tolist(), "outer": stab // w,
                           "Tr q squared": round(float(tr @ np.linalg.inv(g) @ tr), 4),
                           "roots": sorted(f"{t}_{k}" for t, k, _ in parts),
                           "contents": [{"twisted": [[*k, n] for k, n in c],
                                         "embedding": [t.tolist() for t in v[0]],
                                         "embeddings": len(v)} for c, v in kinds.items()]})
    return {str(k): n for k, n in count.items()}, models


def pairs(c, name):
    z, d = pf.NAMES[name], {tuple(x[:4]): x[4] for x in c}
    return min(d.get(z, 0), d.get(pf.bar(z), 0))


def twist_of(path):
    m = vh.Model(pickle.loads(Path(path).read_bytes())["orb"], [0] * 14, 1)
    return SimpleNamespace(**{k: getattr(m, k) for k in ("v", "phil", "phir", "el", "er", "deg")})


def main():
    if "--run" in sys.argv:
        folder = Path(sys.argv[-1])
        like = twist_of(folder / "orb5.pkl")
        raw = pickle.loads((folder / "orb5.pkl").read_bytes())["orb"]
        classes, out = genus(np.array(raw.I.G.tolist(), int), 900), []
        print("classes", len(classes), "mass", found(classes), "Conway-Sloane", mass(), flush=True)
        for c in classes:
            hs = orbits(c["i"])
            stat, models = scan(c, hs, like)
            out.append({"gram of I": c["i"].tolist(), "theta of J, halves": c["theta"],
                        "order of O(I)": str(c["aut"]), "shifts": len(hs), "families": stat,
                        "three families": models})
            print(c["theta"][:2], c["aut"], len(hs), stat, len(models), flush=True)
        DATA.write_text(json.dumps(out, separators=(",", ":")) + "\n")
    raw = json.loads(DATA.read_text())
    if "--check" in sys.argv:                       # against the enumeration with the full lattice
        for path in sys.argv[2:]:
            orb = pickle.loads(Path(path).read_bytes())["orb"]
            gen = pf.Generic(orb)
            a = gen.left(gen.h.copy())
            b = Only(np.array(orb.I.G.tolist(), int), twist_of(path)).left(
                np.array([float(x) for x in orb.I.coords(orb.h)]))
            print(path, "fermions", sum(a.values()), sum(b.values()), "equal", a == b)
    total = sum(Fraction(1, int(c["order of O(I)"])) for c in raw)
    print("lattices", len(raw), "mass", float(total), "of", mass(), "models",
          sum(c["shifts"] for c in raw), "with three families",
          sum(len(c["three families"]) for c in raw))
    rows = [(pairs(z["twisted"], "d") + pairs(z["twisted"], "L"), pairs(z["twisted"], "d"),
             pairs(z["twisted"], "L"), pairs(z["twisted"], "Q"), pairs(z["twisted"], "X"),
             m["outer"], m["Tr q squared"], (k, i), " ".join(m["roots"]))
            for k, c in enumerate(raw) for i, m in enumerate(c["three families"])
            for z in m["contents"]]
    print("extra pairs d+L, d, L, Q, X; outer; |Tr q|^2; (lattice, model); roots")
    for r in sorted(rows):
        print(*r)


if __name__ == "__main__":
    main()

# ruff: noqa: E501, E731, E741, N806
r"""build-m65coef: the three-field couplings of M65 as the string gives them (report build-m65coef.md)

uses  : which three-field couplings the stored vacua of build-m65two use, by class
signs : the momentum of every field, the test that all of them live in one lattice, every coupling with its sign, gauge identities
m30   : the same signs program on M30, against m30_values
fterms: F equations with three fields: how many products each has, which signs and phases a change of names removes
write : the same couplings in the signs of build_sixthree.Group and the table for build-m65three (data/build_m65coef.json)
stored: F of the stored vacua of build-m65two with the exact strengths
Needs the programs of branch build-planefam (build_m65two and those it imports) in PYTHONPATH.
"""
import collections
import itertools
import json
import sys
from pathlib import Path

import build_m65two as M
import numpy as np

B, G, C = M.B, M.G, collections.Counter
HERE = Path(__file__).resolve().parent
STORE = HERE.parent / "data" / "build_m65coef.json"
VAC = ("18", "33")


def kind(v, a):
    n = v.f.nm[v.m.fa[a]]
    return "U" if n == "U" else "t" if n == "t" else "w"                      # w: any sector turned by the second operation (w, wt, wtt)


def cubics(v, L=None):
    """all three-field products allowed by charges, planes and copies; L: only these fields"""
    L = list(range(v.n)) if L is None else list(L)
    by, out = collections.defaultdict(list), set()
    for a in L:
        by[int(v.h[a])].append(a)
    for a, b in itertools.combinations_with_replacement(L, 2):
        for c in by.get(int(-v.h[a] - v.h[b]), ()):
            if c >= b and v.m.right((a, b, c)):
                out.add((a, b, c))
    return sorted(out)


def uses():
    P = json.loads(M.STORE.read_text())
    print("stored vacua by set:", dict(C(k.split()[0] for k in P)))
    for n in sorted({k.split()[0] for k in P}, key=int):
        v, E = M.ready(n)
        s = set(E)
        T = cubics(v)
        ev = set(v.even)
        W = [t for t in T if set(t) <= ev]
        F = [t for t in W if len(s & set(t)) >= 2]
        on = [t for t in T if s & set(t)]
        vis = [t for t in on if sum(x in s for x in t) == 1 and not set(t) <= ev]
        print("set", n, "fields on", len(E), "| all three-field products of the string", len(T), "| neutral even", len(W), "of them with two or three on (enter F)", len(F), dict(C("".join(sorted(kind(v, a) for a in t)) for t in F)))
        print("     masses with one value", len(vis), dict(C("".join(sorted(kind(v, a) for a in t)) for t in vis)), "| top", [v.lab(a) for a in v.t], "same field twice", sum(len(set(t)) < 3 for t in T), flush=True)


# ---- momenta and signs
def momenta(v):
    """(22 left; 6 right; 3 of the turn; 1 of the ghost) of every field.  Plane i of a turned field carries +-(corner f of a triangle)/sqrt 3; the turn momentum is N + (sum of D)/3"""
    e = np.array([[2**.5 * np.cos(x), 2**.5 * np.sin(x)] for x in 2 * np.pi * np.arange(3) / 3]) / 3**.5      # corners, square 2/3
    q = np.einsum("aif,fx->aix", v.m.D, e).reshape(v.n, 6) / 3**.5
    return np.hstack([v.X, q, v.m.N + v.m.D.sum(2) / 3, np.ones((v.n, 1))])


class Signs:
    """signs of plain waves from the two-cocycle of the lattice of all fields and forces; flip: another basis and the other triangle, for controls"""

    def __init__(s, lam, roots, flip=False):
        import m30_values as V30
        n, k = lam.shape
        rt = np.hstack([roots, np.zeros((len(roots), k - roots.shape[1]))])
        met = np.r_[np.ones(roots.shape[1]), -np.ones(k - roots.shape[1] - 1), 1.]
        o = np.random.default_rng(5).permutation(n + len(rt)) if flip else np.arange(n + len(rt))
        x = np.vstack([lam, rt])
        d, b = V30.integer_basis(x[o])
        c = np.empty_like(d)
        c[o] = d
        g = (b * met) @ b.T
        s.off = float(abs(g - g.round()).max())
        g = g.round().astype(np.int64)
        s.even = bool((np.diag(g) % 2 == 0).all())
        s.F = (np.triu(g, 1) if flip else np.tril(g, -1)) + np.diag(np.diag(g) // 2)
        s.c, s.r = c[:n], c[n:]

    def eps(s, a, b):
        return 1 - 2 * int(a @ s.F @ b % 2)

    def three(s, t):
        a, b, c = (s.c[i] for i in t)
        return s.eps(a, b) * s.eps(a, c) * s.eps(b, c)

    def identities(s, W):
        """E_r W = 0 for every force r: (number, failures)"""
        key = {tuple(x): i for i, x in enumerate(s.c.tolist())}
        n = bad = 0
        for r in s.r:
            back = {}
            for i, x in enumerate(s.c):
                j = key.get(tuple((x + r).tolist()))
                if j is not None:
                    back[j] = i, s.eps(r, x)
            tot = C()
            for t, z in W.items():
                for k in range(3):
                    if t[k] in back:
                        i, e = back[t[k]]
                        tot[tuple(sorted((i, *t[:k], *t[k + 1:])))] += z * e
            n += len(tot)
            bad += sum(x != 0 for x in tot.values())
        return n, bad


def renaming(A, B_, n):
    """are two sets of signs of the same products equal up to one sign per field and one global sign?"""
    rows = []
    for t in A:
        r = 1 << n
        for i in t:
            r ^= 1 << i
        rows.append((r, A[t] != B_[t]))
    piv = {}
    for r, y in rows:
        while r:
            h = r.bit_length()
            if h not in piv:
                piv[h] = r, y
                break
            r, y = r ^ piv[h][0], y ^ piv[h][1]
        else:
            if y:
                return False
    return True


def string():
    v, _ = M.ready("18")
    T = cubics(v)
    s = Signs(momenta(v), v.f.roots)
    return v, T, s, {t: s.three(t) for t in T}


def signs():
    v, T, s, W = string()
    P = momenta(v)
    met = np.r_[np.ones(22), -np.ones(9), 1.]
    g = (P * met) @ P.T
    print("M65: fields", v.n, "different momenta", len({tuple(x) for x in np.round(P, 4).tolist()}), "| products of momenta, farthest from an integer", f"{abs(g - g.round()).max():.0e}", "| own products", sorted({int(x) for x in np.diag(g).round()}), "| lattice even", s.even)
    key = collections.defaultdict(list)
    for i, x in enumerate(np.round(P[:, :31] * 1000).astype(int).tolist()):
        key[tuple(x)].append(i)
    new = set()
    want = np.r_[np.zeros(28), 1, 1, 1]
    K = np.array(list(key))
    for a, b in itertools.combinations(range(v.n), 2):
        x = want - P[a, :31] - P[b, :31]
        if x[:22] @ x[:22] < 2.01 and x[22:28] @ x[22:28] < 1:
            new |= {tuple(sorted((a, b, i))) for m in np.flatnonzero(abs(K - 1000 * x).max(1) < 2) for i in key[tuple(K[m])]}
    print("   products with every momentum closed", len(new), "| the same list as the rule of the copies", new == set(T))
    print("   signs + and -:", dict(C(W.values())), "| gauge identities (number, failures)", s.identities(W))
    u = Signs(P, v.f.roots, flip=True)
    print("   another basis gives the same up to names", renaming(W, {t: u.three(t) for t in T}, v.n))
    rng = np.random.default_rng(0)
    bad = dict(W)
    bad[T[int(rng.integers(len(T)))]] *= -1
    print("   control, one sign changed by hand: failures", s.identities(bad)[1], "same up to names", renaming(W, bad, v.n))


def m30():
    import m30_values as V30
    q = V30.Values()
    u = Signs(np.hstack([q.P, q.q, q.H, np.ones((len(q.P), 1))]), q.gauge, flip=True)
    W = {t: u.three(t) for t in q.triples}
    print("M30: fields", len(q.P), "products", len(W), "| signs of this program against the stored ones: equal", sum(W[t] == q.sign[t] for t in W), "| the same up to names", renaming(W, q.sign, len(q.P)), "| identities (number, failures)", u.identities(W))


def pieces(L):
    """connected groups of products"""
    out = []
    for t in L:
        hit = [g for g in out if set(t) & {x for y in g for x in y}]
        for g in hit:
            out.remove(g)
        out.append(sum(hit, []) + [t])
    return sorted(out, key=len, reverse=True)


def fterms():
    _, T, _, Z = string()
    for n in ("18", "3"):
        v, E = M.ready(n)
        ev, on = set(v.even), set(E)
        L = [t for t in T if set(t) <= ev]
        eq = collections.defaultdict(list)
        for t in L:
            for a in t:
                y = [x for x in t if x != a]
                if set(y) <= on:
                    eq[a].append((tuple(y), Z[t]))
        print("set", n, "| even neutral fields", len(ev), "on", len(on), "| equations with products", len(eq), "by number of products", dict(sorted(C(map(len, eq.values())).items())), "| of fields that are off", sum(a not in on for a in eq))
        print("   all signs removable by names", renaming({t: Z[t] for t in L}, dict.fromkeys(L, 1), v.n))
        for g in pieces(L):
            F = {x for t in g for x in t}
            print("   group: products", len(g), dict(C("".join(sorted(kind(v, a) for a in t)) for t in g)), "fields", len(F), "on", len(F & on), "| products per equation", dict(sorted(C(len(eq[a]) for a in F if eq[a]).items())), "| multiplets", len({int(v.g.of[a]) for a in F}), "| signs removable", renaming({t: Z[t] for t in g}, dict.fromkeys(g, 1), v.n))
            for t in g if len(g) < 13 else g[:18]:
                print("      ", "+" if Z[t] > 0 else "-", " ".join(v.lab(a) + ("" if a in on else "(off)") for a in t))


def table():
    """every product in the signs of build_sixthree.Group (v.g), and the strength of every invariant of the whole group"""
    v, T, s, W = string()
    g = v.g
    root = {tuple(np.round(r, 4) + 0.): s.r[i] for i, r in enumerate(v.f.roots)}
    sg, loops, bad = {}, 0, 0
    edges = collections.defaultdict(list)
    for a in range(v.n):
        for r in g.S:
            if u := g.up(a, r):
                z = u[1] * s.eps(root[tuple(np.round(r, 4) + 0.)], s.c[a])
                edges[a].append((u[0], z))
                edges[u[0]].append((a, z))
    for a in range(v.n):
        if a in sg:
            continue
        sg[a], todo = 1, [a]
        while todo:
            x = todo.pop()
            for y, z in edges[x]:
                if y not in sg:
                    sg[y] = sg[x] * z
                    todo.append(y)
                else:
                    loops += 1
                    bad += sg[y] != sg[x] * z
    V = {t: W[t] * sg[t[0]] * sg[t[1]] * sg[t[2]] for t in T}
    fam = collections.defaultdict(dict)
    for t, z in V.items():
        fam[tuple(sorted(int(g.of[a]) for a in t))][t] = z
    rows, miss = [], 0.
    for ms, d in sorted(fam.items()):
        X = g.tensors(ms)
        mono = sorted(set(d) | {x for y in X for x in y})
        A = np.array([[y.get(m, 0.) for y in X] for m in mono])
        b = np.array([d.get(m, 0) for m in mono], float)
        c = np.linalg.lstsq(A, b, rcond=None)[0]
        miss = max(miss, float(abs(A @ c - b).max()))
        rows.append([list(ms), [round(float(x), 6) for x in c]])
    return v, V, rows, (loops, bad, miss), s


def write():
    v, V, rows, (loops, bad, miss), s = table()
    print("signs in the names of build_sixthree.Group: closed loops", loops, "failures", bad, "| farthest from an invariant", f"{miss:.0e}")
    print("   invariants of the whole group", len(rows), "| invariants per set of multiplets", dict(C(len(r[1]) for r in rows)), "| strengths in units of g", dict(C(abs(x) for r in rows for x in r[1])))
    for n in ("18", "3"):
        v, E = M.ready(n)
        ev, on = set(v.even), set(E)
        q = collections.defaultdict(set)
        for t in V:
            if set(t) <= ev:
                for a in t:
                    if set(t) - {a} <= on:
                        q[a].add(tuple(sorted(int(v.g.of[x]) for x in t)))
        k = {m for z in q.values() for m in z}
        mult = sorted({x for m in k for x in m})
        R = np.array([[m.count(x) for x in mult] for m in k])
        print("   set", n, "| different invariants in F", len(k), "| invariants per equation", dict(C(map(len, q.values()))), "| multiplets", len(mult), "| signs one can remove by renaming whole multiplets: rank", int(np.linalg.matrix_rank(R)), "| top", v.t, "strength", V[tuple(sorted(v.t))])
    STORE.write_text(json.dumps(dict(
        what="W3 = g * sum of sign * field a * field b * field c over the unordered products below; canonical fields; string M65 = content 23 of build_sisters",
        fields="index a = 0..n-1 of build_m65two.m65() / build_m65two.ready(n)[0]; signs in the names of v.g = build_sixthree.Group(v, v.f.roots)",
        g="gauge coupling of one copy at the string scale, level one; every coupling not listed is zero at three fields",
        n=v.n, labels=[v.lab(a) for a in range(v.n)], terms=[[*map(int, t), int(z)] for t, z in sorted(V.items())], strengths=rows), indent=None))
    print("   written", STORE.name, "terms", len(V))


def stored():
    """what the exact couplings change in the stored vacua of build-m65two: F with three fields at each point, drawn against exact strengths"""
    D, P = json.loads(STORE.read_text()), json.loads(M.STORE.read_text())
    al = [m for m, _ in D["strengths"]]
    mu = sorted({x for m in al for x in m})
    print("whole string: invariants", len(al), "multiplets in them", len(mu), "| rank of the renamings", int(np.linalg.matrix_rank(np.array([[m.count(x) for x in mu] for m in al]))))
    v, E = M.ready("18")
    pos = {a: i for i, a in enumerate(E)}
    X = [(a, b, c, s) for a, b, c, s in D["terms"] if {a, b, c} <= set(E)]
    for seed in range(3):
        s = M.M.Six(v, E, seed)
        r = []
        for k, q in P.items():
            if k.startswith(f"18 {seed} ") and len(k.split()) == 3:
                p = np.r_[np.array(q["re"]) + 1j * np.array(q["im"]), 1]
                f3, f6 = np.zeros(s.nF, complex), np.zeros(s.nF, complex)
                np.add.at(f3, s.Ti[:s.n3], s.Tc[:s.n3] * p[s.Ty[:s.n3]].prod(1))
                np.add.at(f6, s.Ti[s.n3:], s.Tc[s.n3:] * p[s.Ty[s.n3:]].prod(1))
                e = np.zeros(len(E), complex)
                for a, b, c, z in X:
                    for x, y, w in ((a, b, c), (b, a, c), (c, a, b)):
                        e[pos[x]] += z * p[pos[y]] * p[pos[w]]
                r.append((abs(f3 + f6).max(), abs(f3).max(), abs(f6).max(), abs(e).max(), k))
        m = lambda i: np.round(np.quantile([x[i] for x in r], [0, .5, 1]), 4).tolist()  # noqa: B023
        print("set 18, draw", seed, "points", len(r), "| F, worst", f"{max(x[0] for x in r):.0e}", "| least, median, most of the largest entry: three fields drawn", m(1), "six drawn", m(2), "three fields exact", m(3), "| the three-field part alone vanishes (< 1e-6) in", sum(x[1] < 1e-6 for x in r), flush=True)


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])

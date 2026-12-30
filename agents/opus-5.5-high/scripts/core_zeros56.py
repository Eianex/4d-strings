# ruff: noqa: E501, E741, SIM
r"""M56: are the long products that give mass to the last four half-charged pairs, and the proton terms, exactly zero?  (report core-zeros56.md, R12840 to R12859)

A product of n fields uses n - 3 currents of the right side: three fields carry none and each of the others takes one.  Two exact tests of a product:
  choice   for some choice of the three fields without current no set of currents that the others accept adds up to what is needed: the product is zero.  ALL choices are tried.
  sum      the sum over all sets of currents, as a function of the positions, cancels (the cheapest choice of the three fields, two of them up to 12 fields; in the control the choice never matters)
"not zero" = the function to be integrated is not identically zero for the choices tried.  The integral itself is not computed.
hidden    the rule of M60: does any term need two components of one hidden multiplet?
control   the 3752 terms of six neutral fields: 1445 zeros must come out
pairs d|s [TOP]   half-charged doublets (d) or singles (s): terms to TOP values, exact tests, rank and masses with drawn coefficients
last      the terms of the doublets that stay light to 11 values (after pairs d)
relic     how hot the universe may have been, by size only
proton [TOP]      the lowest proton terms
four      control: the test against the exact integrals of the terms of four neutral fields
Run: PYTHONPATH=../../../src:. CORE_DATA=<folder with the stored data> CORE_TMP=<scratch> python core_zeros56.py <command>   (the first run spends 20 s on the operators and keeps them in CORE_TMP)
"""
import itertools
import os
import pickle
import sys
import time
from collections import Counter
from functools import lru_cache
from pathlib import Path

import core_check70 as C
import numpy as np
from core_check70 import (
    CL,
    KR,
    ON,
    ROOTS,
    S3,
    SG,
    G,
    H,
    K,
    Mono,
    P,
    Q,
    allowed,
    down,
    families,
    kinds,
    name,
    point_values,
    sizes,
    tensor,
    value,
    why,
)

T0 = time.time()
TMP = Path(os.environ.get("CORE_TMP", "/tmp"))
SAY = 1e-13                                                              # a singular value below this part of the largest one counts as zero


def clock():
    return f"{time.time() - T0:.0f} s"


# ---------- operators ----------
def operators():
    f = TMP / "core_zeros56_operators.pkl"
    if not f.exists():
        import core_check70_zero as Z
        f.write_bytes(pickle.dumps(({(i, x): Z.opts(i, x) for i in range(len(P)) for x in "pmb0"}, Z.q.B, Z.q.d, Z.q.np)))
    return pickle.loads(f.read_bytes())


class Operators:
    def __init__(self):
        O, self.B, d, n = operators()
        self.o = {k: (np.array([a[0] for a in o]), np.array([a[1] for a in o]).astype(np.int64), np.array([a[2] for a in o], complex)) for k, o in O.items()}
        self.R, self.d = slice(n, None), d[n:]
        v, c = np.vstack([a for a, _, _ in self.o.values()]), np.vstack([b for _, b, _ in self.o.values()])
        X = np.linalg.lstsq(v, c.astype(float), rcond=1e-9)[0]
        assert abs(v @ X - c).max() < 1e-6                                 # c = integer coordinates of the vectors v
        t = np.zeros(v.shape[1])
        t[-1] = -2                                                       # the vectors of a product add up to zero, the ghost to -2
        t = t @ X
        assert abs(t - t.round()).max() < 1e-6
        self.m = np.random.default_rng(6).integers(1, 2**40, size=c.shape[1])
        self.goal = int(t.round().astype(np.int64) @ self.m)
        self.h = {k: b @ self.m for k, (_, b, _) in self.o.items()}
        self.n = np.random.default_rng(5).integers(1, 2**50, size=(24, 24))

    @lru_cache(None)                                                     # noqa: B019
    def link(self, i, x, j, y):
        (v, c, _), (w, e, _) = self.o[i, x], self.o[j, y]
        return 1 - 2 * ((c @ self.B @ e.T) % 2), np.round(-12 * (v[:, self.R] * self.d) @ w[:, self.R].T).astype(np.int64)

    def choices(self, f):
        """{three fields without current: number of sets of currents that the others accept and that add up}"""
        def half(g):
            """{fields left without current: (sums of the others, how often)}, for one half of the product"""
            out = {}
            for e in range(4):
                for t in itertools.combinations(range(len(g)), e):
                    k = tuple(g[i] for i in t)
                    if k not in out:
                        s, n = np.zeros(1, np.int64), np.ones(1)
                        for i in range(len(g)):
                            if i not in t:
                                h = self.h[g[i], "0"]
                                s, inv = np.unique((s[:, None] + h).ravel(), return_inverse=True)
                                n = np.bincount(inv, np.repeat(n, len(h)))
                        out[k] = s, n
            return out
        f = sorted(f)
        l, r, out = half(f[:len(f) // 2]), half(f[len(f) // 2:]), {}
        for (a, (s, n)), (b, (t, m)) in itertools.product(l.items(), r.items()):
            if len(a) + len(b) == 3:
                k = (*a, *b)
                z = self.goal - int(sum(self.h[i, x][0] for i, x in zip(k, "pmb", strict=True))) - s
                j = np.minimum(np.searchsorted(t, z), len(t) - 1)
                out[k] = max(out.get(k, 0), int((n * m[j])[t[j] == z].sum()))
        return out

    def cancels(self, f, three):
        """is the sum over the currents zero as a function of the positions, with these three fields without current?"""
        rest = list(f)
        for i in three:
            rest.remove(i)
        f, x = [*three, *rest], "pmb" + "0" * len(rest)
        suf = [np.array([self.goal])]
        for i, y in zip(f[::-1], x[::-1], strict=True):
            suf.append(np.unique((suf[-1][:, None] - self.h[i, y]).ravel()))
        suf, idx = suf[::-1], np.zeros((1, 0), np.int8)
        w, key, s = np.ones(1, complex), np.zeros(1, np.int64), np.zeros(1, np.int64)
        for k, (i, y) in enumerate(zip(f, x, strict=True)):
            new = s[:, None] + self.h[i, y]
            a, b = np.nonzero(np.isin(new, suf[k + 1]))
            w, key, s, old = w[a] * self.o[i, y][2][b], key[a], new[a, b], idx[a]
            for j in range(k):
                sg, r = self.link(f[j], x[j], i, y)
                w, key = w * sg[old[:, j], b], key + r[old[:, j], b] * self.n[j, k]
            idx = np.c_[old, b.astype(np.int8)]
        u, inv = np.unique(key, return_inverse=True)
        z = np.bincount(inv, w.real) + 1j * np.bincount(inv, w.imag)
        return bool(abs(z).max() < 1e-9 * abs(w).max())


def kind(i):
    return int(K[i]), int(CL[i]), int(SG[i]), int(S3[i]), int(H[i][2] // 6) if K[i] == 0 else 0


class Test:
    """verdict for a product: 'choice', 'sum' or 'not zero'; it depends only on the kinds of the fields"""

    def __init__(self):
        self.op, self.f = Operators(), TMP / "core_zeros56_memo.pkl"
        self.memo = pickle.loads(self.f.read_bytes()) if self.f.exists() else {}

    def __call__(self, f, full=True):
        if len(f) < 4:
            return "not zero"
        k = tuple(sorted(map(kind, f)))
        z = self.memo.get(k)
        if z is None or (z == "accepted" and full):
            c = self.op.choices(f)
            if min(c.values()) == 0:
                z = "choice"
            elif not full:
                z = "accepted"
            else:
                r = [self.op.cancels(f, t) for t in sorted(c, key=c.get)[:2 if len(f) < 13 else 1]]
                assert r[0] == r[-1], f                                    # both choices must agree
                z = "sum" if r[0] else "not zero"
            self.memo[k] = z
        return z

    def keep(self):
        self.f.write_bytes(pickle.dumps(self.memo))


# ---------- commands ----------
def control():
    T, M, c = Test(), Mono(np.flatnonzero((Q == 0).all(1)).tolist(), 3), Counter()
    for m in M((), 6).tolist():
        if why(m) is None:
            c[T(tuple(m))] += 1
    print("six neutral fields that charges and the two known rules allow:", dict(c), "| kinds", len(T.memo), clock())


def hidden():
    S = {tuple(r) for r in ROOTS}

    def mates(i, j):
        """two components of one field: joined by a root, same right side"""
        return tuple(P[i] - P[j]) in S and (KR[i] == KR[j]).all() and K[i] == K[j] and SG[i] == SG[j] and CL[i] == CL[j]
    left, f = set(range(len(ROOTS))), []
    while left:
        c = new = {left.pop()}
        while new:
            new = {j for i in new for j in left if abs(ROOTS[i] @ G @ ROOTS[j]) > .1}
            left -= new
            c = c | new
        f.append((len(c), bool((abs(P[ON] @ G @ ROOTS[sorted(c)].T) > 1e-9).any())))
    print("roots of each simple group, touched by the values:", sorted(f))
    print("pairs of values that are two components of one field:", [(name(i), name(j)) for i, j in itertools.combinations(ON, 2) if mates(i, j)])
    for k, (A, B) in kinds().items():
        print("  ", k, "| a value and a component of the pair in one hidden field:", [(name(i), name(j)) for i in A + B for j in ON if mates(i, j)])


def terms(A, B, top, anti, v):
    """[(row, column, number of values, fields, monomials, stays at the point)]"""
    M, out = Mono(ON, (top + 1) // 2), []
    for (i, a), (j, b) in itertools.product(enumerate(A), enumerate(B)):
        if anti and j <= i:
            continue
        for n in range(1, top + 1):
            for fam, ms in families((a, b), allowed((a, b), M((a, b), n))[0]).items():
                x, big = value((a, b), fam, v)
                out.append((i, j, n, fam, ms, abs(x) > 1e-7 * big))
    return out


def pairs(which="d", top="12", budget="50", draws="3"):
    k = {"d": "doublet of half charges", "s": "single of charge 1/2", "q": "d", "t": "triplet of half charge"}[which]
    (A, B), anti, v = kinds()[k], which == "d", point_values()
    B = [down(a) for a in A] if anti else B
    f = TMP / f"core_zeros56_terms_{which}{top}.pkl"
    if not f.exists():
        f.write_bytes(pickle.dumps(terms(A, B, int(top), anti, v)))
    L, T, st, use = pickle.loads(f.read_bytes()), Test(), Counter(), []
    print(k, "| groups of terms", len(L), clock(), flush=True)
    for i, j, n, fam, ms, stays in L:
        if not stays:
            st[n, "cancels at the point"] += 1
            continue
        z = {T.memo.get(tuple(sorted(map(kind, (A[i], B[j], *m))))) or (T((A[i], B[j], *m)) if time.time() - T0 < float(budget) else "NOT TESTED") for m in ms} if n > 1 else {"not zero"}
        assert len({q == "not zero" for q in z}) == 1 or "NOT TESTED" in z, (A[i], B[j], ms, z)
        st[n, "/".join(sorted(z))] += 1
        if z == {"not zero"}:
            use.append((i, j, n, fam, ms))
    T.keep()
    for q in sorted(st.items()):
        print("  ", *q[0], q[1])
    if any("NOT TESTED" in q for _, q in st):
        print("run again: not all tested", clock())
        return
    f, u = sizes(19.5)
    for sd in range(int(draws)):
        C.SEED = sd
        tensor.cache_clear()
        m = np.zeros((int(top) + 1, len(A), len(B)), complex)
        for i, j, n, fam, _ in use:
            x = value((A[i], B[j]), fam, v)[0]
            m[n, i, j] += x
            if anti:
                m[n, j, i] -= x
        for t in range(6, int(top) + 1):
            s = np.linalg.svd(np.tensordot(f**np.arange(t + 1), m[:t + 1], 1))[1]
            r = int((s > SAY * s[0]).sum())
            print("draw", sd, "| to", t, "values: pairs with mass", r // 2 if anti else r, "of", len(s) // 2 if anti else len(s), "| lightest (GeV)", [float(f"{x * u:.1g}") for x in s[:r][::-2 if anti else -1][:4]])
        U, s, W = np.linalg.svd(np.tensordot(f**np.arange(int(top) + 1), m, 1))
        for a in np.flatnonzero(s <= SAY * s[0]):
            print("     without mass:", {name(A[i]): round(float(abs(U[i, a])), 2) for i in np.flatnonzero(abs(U[:, a]) > .02)}, "with", {name(B[i]): round(float(abs(W[a, i])), 2) for i in np.flatnonzero(abs(W[a]) > .02)})
    print(clock())


def proton(top="8", budget="50"):
    M, v, T = Mono(ON, (int(top) + 1) // 2), point_values(), Test()

    def comp(*q):
        return np.flatnonzero((Q == q).all(1)).tolist()
    qu = [comp(*c, w, 1) for c in ((1, 0), (-1, 1), (0, -1)) for w in (1, -1)]
    ub, db = ([comp(*c, 0, y) for c in ((-1, 0), (1, -1), (0, 1))] for y in (-4, 2))
    l, e, f = comp(0, 0, -1, -3), comp(0, 0, 0, 6), sizes(18.)[0]
    for k, q in {"Q Q Q L": (qu[0], qu[2], qu[5], l), "u u d e": (ub[0], ub[1], db[2], e), "u d d": (ub[0], db[1], db[2])}.items():
        for n in range(int(top) + 1):
            c, big, kill = Counter(), (0,), Counter()
            for t in itertools.product(*q):
                ms = M(t, n)
                kill["by charges"] += len(ms)
                for fam, m in families(t, allowed(t, ms)[0]).items():
                    x, y = value(t, fam, v)
                    if abs(x) < 1e-7 * y:
                        z = "cancels at the point"
                    elif time.time() - T0 > float(budget):
                        z = "NOT TESTED"
                    else:
                        z = "/".join(sorted({T((*t, *a)) for a in m}))
                    c[z] += 1
                    if z == "not zero":
                        big = max(big, (float(f"{abs(x) * f**n:.2g}"), [name(i) for i in t], [name(i) for i in m[0]]))
            if kill["by charges"]:
                print(k, "|", n, "values | products allowed by charges", kill["by charges"], "| groups the known rules leave:", dict(c), "| largest", big, clock(), flush=True)
    T.keep()


def four():
    """the test against the exact integral of the terms of four neutral fields"""
    from core_charm56 import Exact, string
    W, T, c = Exact(string()), Test(), Counter()
    for m in Mono(np.flatnonzero((Q == 0).all(1)).tolist(), 2)((), 4).tolist():
        if why(m) is None:
            c[T(tuple(m)), "integral zero" if abs(W(*m)) < 1e-9 else "integral not zero"] += 1
    print(dict(c), clock())


def last():
    """the terms of the four doublets that stay light to 11 values"""
    A, T, L = kinds()["doublet of half charges"][0], Test(), pickle.loads((TMP / "core_zeros56_terms_d12.pkl").read_bytes())
    B, seen = [down(a) for a in A], set()
    for i, j, n, _, ms, stays in sorted(L, key=lambda x: x[2]):
        if {A[i], A[j]} & {6, 65, 83, 172, 50, 51}:
            z = T((A[i], B[j], *ms[0])) if stays else "cancels at the point"
            if (i, j, z) not in seen:
                seen.add((i, j, z))
                print("  ", name(A[i]), "with", name(A[j]), "|", n, "values |", z, "|", [name(q) for q in ms[0]])


def relic():
    """highest temperature that leaves fewer than 1.3e-23 half-charged particles per nucleon (heuristic: sigma v = 0.01 / m^2, 8 states, 229 species, instant reheating, no dilution)"""
    from scipy.optimize import brentq
    for m in (2e10, 5e11, 4e12):
        lam = .264 * 229**.5 * 1.22e19 * .01 / m
        x = brentq(lambda x, lam=lam: np.log(lam * (.145 * 8 / 229)**2 * x / 2) - 2 * x - np.log(1.3e-23 * 8.7e-11), 5, 200)
        print(f"mass {m:.0e} GeV: T below mass / {x:.0f} = {m / x:.0e} GeV")


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])

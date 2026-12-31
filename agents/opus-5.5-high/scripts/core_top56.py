# ruff: noqa: E501, E741
r"""core-top56: the two computed products of the top of M56 at its stored point of 28 values, light Higgs 100  (report core-top56.md, R16590 to R16609)

control    four fields: Tree with the signs of core_charm56.Exact, against its closed form; every order of the fields gives the same number.  Six fields: 3.9486 and 0 of core-ratio56, two orders each, signs included
six SAMPLES ORDERS : coefficient of Q(220, 221) u(140, 141) 100 (164, 165) (267, 268) 297 for the 16 choices of copies, each with ORDERS orders of the fields; kept in ../data/core_top56.json
top        the block (220, 221) x (140, 141) at the stored values and phases, coupling in units of g, errors; spreads one at a time
fine WHICH SAMPLES ORDERS : those that are not zero again, other seeds and orders
invariance the five numbers and their signs against the 24 turns of core_check70.py, with the phases tied by exact shorter couplings
frames     the same numbers in other frames of the copies (does not test the signs)
rest       with the other products (size one, drawn phases) and the mixed light Higgs of core_check70.py
mass       top mass with the running of core_topmass.py and the stored pairs of this point
Coefficients mu: W = g (g / 2 pi)^k mu x fields, k values.
Run: PYTHONPATH=../../../src:. CORE_DATA=<folder with the stored data> python core_top56.py <command>
"""
import itertools
import json
import os
import sys
import warnings
from functools import lru_cache
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parents[1] / "data"
DATA = Path(os.environ.get("CORE_DATA", HERE))
OUT = HERE / "core_top56.json"
QS, US, H = (220, 221), (140, 141), 100
PAIRS, ONE = ((164, 165), (267, 268)), 297
LAM = 2.235260532105804                                                  # unit of the stored M1 coefficients: Lambda^k


def store(key, new):
    d = json.loads(OUT.read_text()) if OUT.exists() else {}
    d[key] = d.get(key, {}) | new
    OUT.write_text(json.dumps(d, indent=0) + "\n")


class Signed:
    """Tree of core_ratio56 with the two signs of Exact, so that the number does not depend on the order of the fields"""

    def __init__(self):
        from core_charm56 import Exact
        from core_ratio56 import Tree, setup
        self.C = setup()[0]
        self.W = Exact(self.C.M)
        self.T, self.memo = Tree(self.W.q), {}

    def __call__(self, f, samples=2000000, seed=1):
        s, v, e = self.W.ep[f[0]] * self.W.em[f[1]], 0, 0
        for k, w in self.T.pieces(f).items():
            if (k, samples, seed) not in self.memo:
                self.memo[k, samples, seed] = self.T.integral(*k, len(f), samples, seed)
            x, d = self.memo[k, samples, seed]
            v, e = v + s * w * x, e + abs(w) * d
        return complex(v), float(e)

    def margin(self, f):
        return min((self.T.margin(*k, len(f)) for k in self.T.pieces(f)), default=None)

    def orders(self, f, n, tries=200, seed=0):
        """n orders of the fields: the ones with the largest margins among TRIES, with different fields at infinity and 1"""
        rng, L = np.random.default_rng(seed), []
        for _ in range(tries):
            g = [f[i] for i in rng.permutation(len(f))]
            m = self.margin(g)
            L.append((9. if m is None else m, m is None, g))
        L.sort(key=lambda t: -t[0])
        out, seen = [], set()
        for m, none, g in L:
            if (g[0], g[1]) not in seen and len(out) < n:
                seen.add((g[0], g[1]))
                out.append((m, none, g))
        return out


def control():
    S = Signed()
    for f in ((221, 132, 60, 268), (220, 140, H, 110), (221, 141, H, 110), (220, 141, H, 110), (221, 140, H, 110)):
        r = [S(list(g), 400000)[0] for g in itertools.permutations(f) if S.margin(list(g)) is None or S.margin(list(g)) > 0]
        print(f, "Exact", np.round(S.W(*f), 5), "| Tree, orders", len(r), "first", np.round(r[0], 4), "largest difference", round(max(abs(x - r[0]) for x in r), 4), flush=True)
    for n, f, x in (("strange", (269, 243, 18, 268, 2, 26), 3.9486), ("muon", (275, 244, 18, 268, 2, 26), 3.9486), ("charm", (270, 140, 60, 268, 2, 26), 0), ("strange with 295", (269, 243, 18, 267, 295, 308), 0), ("muon with 295", (275, 244, 18, 267, 295, 308), 7.91)):
        for m, _, g in S.orders(f, 4):
            v, e = S(g, 2000000)
            print(n, "stored |mu|", x, "| order", g, f"margin {m:.2f} | {v.real:+.4f} {v.imag:+.4f} i +- {e:.4f}", flush=True)


def six(samples="2000000", orders="4"):
    S, out = Signed(), {}
    for q, u, a, b in itertools.product(QS, US, *PAIRS):
        r = []
        for m, none, g in S.orders((q, u, H, a, b, ONE), int(orders)):
            v, e = S(g, int(samples))
            r.append([v.real, v.imag, e])
            print(q, u, H, "|", a, b, ONE, "order", g, "no piece" if none else f"margin {m:.2f}, pieces {len(S.T.pieces(g))}", f"| {v.real:+.4f} {v.imag:+.4f} i +- {e:.4f}", flush=True)
        out[f"{q} {u} {a} {b}"] = r
    store("six", out)


GOOD = ((220, 140, 165, 268), (220, 141, 164, 268), (220, 141, 165, 267), (221, 140, 164, 267), (221, 141, 165, 268))   # the copies whose coefficient is not zero


def fine(which="0 3", samples="2000000", orders="3"):
    """the coefficients that are not zero again: more samples, other seeds, ORDERS orders of the fields"""
    S, out = Signed(), {}
    for q, u, a, b in [GOOD[int(i)] for i in which.split()]:
        for n, (_, _, g) in enumerate(S.orders((q, u, H, a, b, ONE), int(orders))):
            v, e = S(g, int(samples), 11 + n)
            out.setdefault(f"{q} {u} {a} {b}", []).append([v.real, v.imag, e])
            print(q, u, H, "|", a, b, ONE, "order", g, f"| {v.real:+.4f} {v.imag:+.4f} i, modulus {abs(v):.4f} +- {e:.4f}", flush=True)
    store("fine", out)


def coefficients():
    """{copies: (number, error of the sampling, spread of the orders)}: the five have moduli s, s, s, sqrt 2 s, s with one common s, and phases that do not depend on the order"""
    d, out, w = json.loads(OUT.read_text()), {}, []
    for k in GOOD:
        n = " ".join(map(str, k))
        r = np.array(d["six"][n] + d["fine"].get(n, []))
        z, p = r[:, 0] + 1j * r[:, 1], 1 / r[:, 2]**2
        m = (p * z).sum() / p.sum()
        r2 = 2**.5 if k == GOOD[3] else 1.
        out[k] = m, p.sum()**-.5
        w += [(abs(x) / r2, e / r2) for x, e in zip(z, r[:, 2], strict=True)]
    w = np.array(w)
    p = 1 / w[:, 1]**2
    s = (p * w[:, 0]).sum() / p.sum()
    return out, s, p.sum()**-.5, (p * (w[:, 0] - s)**2).sum(), len(w)


def values():
    v = json.loads((DATA / "core_point56.json").read_text())["solution of D = F = 0, sizes0"]["v"]
    p = json.loads((DATA / "core_check70_input.json").read_text())["point"]
    assert all(np.hypot(p[k][0] - x[0], p[k][1] - x[1]) < 1e-9 for k, x in v.items()) and len(v) == 28
    return {int(k): complex(*x) for k, x in v.items()}


def block(four, six_, v, g):
    """(220, 221) x (140, 141) in units of g"""
    h = g / 2 / np.pi
    Y = np.array([[four[q, u] * h * v[110] for u in US] for q in QS])
    for (q, u, a, b), m in six_.items():
        Y[QS.index(q), US.index(u)] += m * h**3 * v[a] * v[b] * v[ONE]
    return Y


def setup():
    from core_charm56 import Exact
    from core_ratio56 import setup as base
    W = Exact(base()[0].M)
    six_, s, e, chi, n = coefficients()
    return {(q, u): W(q, u, H, 110) for q in QS for u in US}, {k: m for k, (m, _) in six_.items()}, s, e, chi, n


def invariance():
    """are the five numbers one invariant of the 24 turns of core_check70.py, with the SAME phases of the copies as the exact shorter couplings of those fields (one of them is the F equation of 186 that the stored values solve)?
    The turns are written in a basis that differs from ours by one phase per doublet: four phases.  All 32 choices of signs are tried"""
    import core_check70 as K
    from core_charm56 import Exact
    from core_ratio56 import setup as base
    from scipy.optimize import least_squares
    C = base()[0]
    W, F, D = Exact(C.M), (QS, US, *PAIRS), []
    L = C.terms(np.zeros(len(C.M.P), bool), [i for f in F for i in f], 2)
    six_, v, g = setup()[1], values(), (4 * np.pi / 19.5)**.5
    four = {(q, u): W(q, u, H, 110) for q in QS for u in US}

    def add(m, f, rest):
        """the 2 x 2 table of the coupling of the doublets f[0], f[1] with the single fields REST, first component of the turns first"""
        A = np.array([[W(x, y, *rest) if K.why((x, y, *rest)) is None else 0 for y in F[f[1]]] for x in F[f[0]]])
        for k in (0, 1):
            if K.UP[F[f[k]][0]]:
                A = np.flip(A, k)
        D.append((A, f, int(K.S3[[F[f[0]][0], F[f[1]][0], *rest]].sum())))
        print("   used", m, [F[k] for k in f], rest, "| moduli", np.round(abs(A), 3).tolist(), flush=True)
    add("four fields", (0, 1), (H, 110))
    add("four fields", (0, 3), (132, 60))
    assert L.coupled((186,), top=2) == {2: [(164, 268), (165, 267)]}
    add("F of 186", (2, 3), (186,))

    @lru_cache(None)
    def out(n, s):
        """projector on what the turns do not leave invariant, on tensors with n doublets"""
        P = 0
        for h, z in zip(K.G4, K.DET, strict=True):
            M = np.eye(1)
            for _ in range(n):
                M = np.kron(M, h.T)
            P = P + z**(s - 1) * M / 24
        return P - np.eye(2**n)

    def off(t, s):
        return out(t.ndim, s) @ t.ravel() / np.linalg.norm(t)

    def tensor(e):
        T = np.zeros((2,) * 4, complex)
        for t, ((q, u, a, b), m) in zip(e, six_.items(), strict=True):
            T[q - 220, u - 140, a - 164, b - 267] = t * m
        for k in range(4):
            if K.UP[F[k][0]]:
                T = np.flip(T, k)
        return T
    s6 = int(K.S3[[220, 140, H, 164, 267, ONE]].sum())

    def res(p, T, short=True):
        ph = [np.array([1, np.exp(1j * x)]) for x in p]
        r = [off(np.einsum("abcd,a,b,c,d->abcd", T, *ph), s6)] if T is not None else []
        r += [off(A * np.outer(ph[f[0]], ph[f[1]]), s) for A, f, s in D]
        r = np.concatenate(r)
        return np.r_[r.real, r.imag]
    x0 = np.random.default_rng(0).uniform(0, 6.3, (12, 4))
    best = lambda T: min((least_squares(res, x, args=(T,)) for x in x0), key=lambda z: z.cost)   # noqa: E731
    print("shorter couplings alone: not invariant", round((2 * best(None).cost)**.5, 6))
    keep = {}
    for e in itertools.product((1, -1), repeat=5):
        z = best(tensor(e))
        c = np.linalg.svd(block(four, {k: t * m for t, (k, m) in zip(e, six_.items(), strict=True)}, v, g))[1][0]
        keep[str(e)] = [float((2 * z.cost)**.5), float(c)]
        if sum(e) == 5 or keep[str(e)][0] < .1:
            print("signs", e, "not invariant", round(keep[str(e)][0], 4), "| coupling", round(float(c), 4), flush=True)
    print("least among the rest", round(min(r for r, _ in keep.values() if r > .1), 3), "| choices left", sum(r < .1 for r, _ in keep.values()), "of 32")
    store("signs", keep)


def frames(seeds="0 3"):
    """the 16 numbers in other frames of the copies (Quartic with SEED instead of the frame of Exact): each number changes, the singular values of the tensor, signs included, must not"""
    from m30_quartic import Quartic
    S = Signed()
    for seed in (None, *map(int, seeds.split())):
        if seed is not None:
            S.T.q, S.T.opt, S.T.n = Quartic(S.T.q.s, seed), {}, S.T.q.np
        T = np.zeros((2,) * 4, complex)
        for i, (q, u, a, b) in enumerate(itertools.product(QS, US, *PAIRS)):
            w = [ONE, b, H, u, a, q]
            T[np.unravel_index(i, T.shape)] = S(w, 300000)[0]
        print("frame", seed, "nonzero", int((abs(T) > 1e-6).sum()), "| norm", round(float(np.linalg.norm(T)), 3), "| unfoldings", [np.round(np.linalg.svd(np.moveaxis(T, k, 0).reshape(2, -1))[1], 3).tolist() for k in range(4)], "| pairs", [np.round(np.linalg.svd(np.moveaxis(T, (0, k), (0, 1)).reshape(4, 4))[1], 3).tolist() for k in (1, 2, 3)], flush=True)


def top(x="19.5"):
    four, six_, s, e, chi, n = setup()
    v, g = values(), (4 * np.pi / float(x))**.5
    L3 = LAM**3
    print(f"common modulus {s:.4f} +- {e:.4f}, chi2 {chi:.1f} for {n} runs | Lambda^3 / 2 = {L3 / 2:.4f}, Lambda^3 / sqrt 2 = {L3 / 2**.5:.4f} | four fields {abs(four[220, 140]):.5f} = Lambda / 2^(1/6)")
    a, b = block(four, {}, v, g), block({k: 0 for k in four}, six_, v, g)
    sv = lambda Y: np.linalg.svd(Y)[1]                                        # noqa: E731
    print("four fields alone", np.round(sv(a), 4), "| six fields alone", np.round(sv(b), 4), "\n   matrix", np.round(a + b, 4).tolist())
    y = sv(a + b)
    d = {f"{q} {u} {i} {j}": sv(block(four, {**six_, (q, u, i, j): 1.01 * m}, v, g))[0] - y[0] for (q, u, i, j), m in six_.items()}
    up = lambda t: sv(a + t * b)                                              # noqa: E731
    err, meth = abs(up(1 + e / s)[0] - y[0]), abs(up(L3 / 2 / s)[0] - y[0])
    print(f"coupling / g = {y[0]:.4f}, second {y[1]:.4f} | error of the sampling {err:.4f}, distance to the closed form {meth:.4f} | change for +1 % of each number", {k: round(float(q), 5) for k, q in d.items()})
    print("   with 1/alpha 18, 19.5, 24:", [np.round(sv(block(four, six_, v, (4 * np.pi / t)**.5)), 4).tolist() for t in (18, 19.5, 24)])
    print("   any relative phase of the two products (not free at the point): from", round(min(sv(a + np.exp(1j * t) * b)[0] for t in np.linspace(0, 6.283, 361)), 3), "to", round(max(sv(a + np.exp(1j * t) * b)[0] for t in np.linspace(0, 6.283, 361)), 3))
    w = [sv(a + block({k: 0 for k in four}, {k: t * m for t, (k, m) in zip(e, six_.items(), strict=True)}, v, g))[0] for e in itertools.product((1, -1), repeat=5)]
    print("   any signs of the five six-field numbers: from", round(min(w), 3), "to", round(max(w), 3))
    S = sum(abs(z)**2 for z in v.values())
    d = S / 4 / np.pi**2 * (1.217 * g / 2.435)**2                             # estimate of core_topmass.band, level one
    print(f"   sum of X {S:.1f}; normalisation of the three fields, size only: d = {d:.2f}, factor {(1 + d)**1.5:.2f} either way: {y[0] / (1 + d)**1.5:.2f} to {y[0] * (1 + d)**1.5:.2f}")
    store("top", {f"1/alpha {x}": {"coupling over g": float(y[0]), "second": float(y[1]), "sampling": float(err), "to the closed form": float(meth), "four fields alone": float(sv(a)[0]), "six fields alone": float(sv(b)[0])}})


def rest(draws="8"):
    """the same with the light Higgs of core_check70 (one entry tuned) and all other products up to five values, size one and drawn phases"""
    import core_check70 as K
    four, six_, *_ = setup()
    v, U = values(), K.Up()
    B, w = block(four, six_, v, (4 * np.pi / 19.5)**.5), K.point_values()
    done = {(164, 267, 297), (110,)}
    r = []
    for tune, sd in itertools.product(((17, 60), (18, 100), (212, 60), (292, 60)), range(int(draws))):
        h, m = U(w, sd, tune)
        for (i, q), (j, u) in itertools.product(enumerate(K.QS), enumerate(K.US)):
            for n in (1, 3):
                m[i, j] -= h[1] * sum(U.f**n * K.value((q, u, H), k, w)[0] for k in U.y[q, u, H][n] if k in done)
        m[:2, 1:] += h[1] * B
        s = np.linalg.svd(m)[1]
        r.append([abs(h[1])**2, *s])
    r = np.array(r)
    q = np.quantile(r, [0, .16, .5, .84, 1], axis=0)
    print("weight of 100: least", q[0, 0].round(3), "| heaviest up / g: least, 16 %, median, 84 %, most", q[:, 1].round(3), "| second", q[:, 2].round(3), "| below 0.4 in", int((r[:, 1] < .4).sum()), "of", len(r))
    store("rest", {"heaviest up over g: least, 16 %, median, 84 %, most": q[:, 1].round(4).tolist(), "least weight of 100": float(q[0, 0])})


def mass(kind="all"):
    """top mass; coupling as a function of g at the string; level one: g_st = g"""
    import inspect

    import core_check70 as K
    import core_topmass as T
    four, six_, *_ = setup()
    v = values()
    exec(compile(inspect.getsource(T.up).replace("5.27e17 * 2**.5 * x[1]", "5.27e17 * x[1]"), "up", "exec"), T.__dict__)
    pairs = [(np.array(K.PAIR[k]) * (.6, 1, 1), m) for k, m in K.pair_list(0)]
    T.pairs = lambda _, f=1.: [(p, f * m) for p, m in pairs]
    y = lambda q: lambda gs: q * (gs / 2**.5) * np.linalg.svd(block(four, six_, v, gs / 2**.5))[1][0]                     # noqa: E731
    X = {"central": {}, "m_S 1.5e7": {"ms": 1.5e7}, "m_S 1e8": {"ms": 1e8}, "pairs x 3": {"f": 3.}, "pairs / 3": {"f": 1 / 3}, "Higgs +1 GeV": {"dh": 1.}, "alpha_3 +": {"a3": .1189}, "normalisation / 1.5": {"y": y(1 / 1.5)}, "normalisation x 1.5": {"y": y(1.5)}, "six fields and four at the stored g": {"y": None, "rel": np.linalg.svd(block(four, six_, v, (4 * np.pi / 19.5)**.5))[1][0]}}
    out = {}
    for k, a in X.items() if kind == "all" else ():
        out[k] = T.show(k, T.solve(**{"y": y(1.), "ms": 4e7, "tag": "x", **a}))
    for c in (.3, .4, .5, .7, 1.) if kind != "all" else ():
        out[f"{c} g"] = T.show(f"{c} g", T.solve(None, 4e7, "x", rel=c))
    store("mass", out)


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    globals()[sys.argv[1]](*sys.argv[2:])

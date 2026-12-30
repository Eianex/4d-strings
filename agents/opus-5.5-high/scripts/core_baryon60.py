# ruff: noqa: B023, E501, E741
r"""core-baryon60: can M60 break its baryon-number force with D = F = 0, and what does the proton allow?  (report core-baryon60.md, R12720 to R12739)

terms        : every term of W to four fields that holds E or G'; the copies that enter
mass [A|B]   : E G' x values at Azc: exact tensors with two values, invariants of the hidden groups with 5 and 6 values, projected on the 6 + 6 fields without mass (needs `points`)
far          : the same up to 20 values by charges and the right-moving rule: sizes, least number of values, lightest mass with random coefficients
solve        : Azc with E and G' on: D of the whole hidden group and F to four fields, 70 digits, integer rank of the charges, roots left
empty        : the terms that core-charm60 used for u d d E and for the half-charged doublets hold A0 A1 A2 of one copy: zero; control in the turned basis
others tau|nu : the same control on two older counts, tau and neutrino partners
half         : for each direction of E: largest u d d E, in the turned basis, up to 24 values
pairs KIND [part parts] : masses of the vector-like pairs at Azc in the turned basis, up to 24 values, without E and through the chosen E or G', as terms; KIND = 0 .. 4 (4 in six parts, in order; `pairs 2 0 1 32`: the doublets, which need it, and `pairs 2 0 1 32 18`: control)
masses       : from those terms, random coefficients of size one; kept in data/core_baryon60.json
window       : size of E against m_S: ceiling (proton), floor (doublets above 1 TeV), natural size m_S / g; forces with the masses of the point
Order: core_third.py build (5 s), points, then any; window reads the data file.  Every command takes less than a minute.
Run: PYTHONPATH=../../../src:. CORE_TMP=<scratch> python core_baryon60.py <command>
"""
import collections
import itertools
import json
import pickle
import sys
import warnings

import core_charm60 as C
import core_cut as CC
import core_third as T
import numpy as np

E, GP, A, TT = 16, 21, 3, 33                                             # numbers of the multiplets E, G', A, T
EM, GM = (1, 2), (2, 2)                                                  # chosen direction: (component, copy) of E and of G' in the turned basis
nm = lambda N, f: N.label(f)                                             # noqa: E731


def points():
    """the stored points as files, and Azc after a turn of the hidden SU(3) of A that puts A along its first axis (W, D and the rule of the copies do not change)"""
    S = C.Case()
    N, d = S.N, json.loads((C.DATA / "core_charm60.json").read_text())["points"]
    for n, p in d.items():
        X = {(N.find(S.name[a], c), k): v for a, c, k, v in p["values [multiplet, component, copy, value]"]}
        pickle.dump(X, open(T.TMP / f"charm60_{n}_12.pkl", "wb"))
        if n != "Azc":
            continue
        ix = T.index(N)
        fb, a = next(iter(ix[N.find(A, 0)])), np.zeros(3)
        for c in range(3):
            a[ix[N.find(A, c)][fb]] = X[N.find(A, c), 1]
        R = np.linalg.qr(np.c_[a, np.eye(3)])[0].T
        R *= np.sign((R @ a)[0])
        if np.linalg.det(R) < 0:
            R[2] *= -1
        key = lambda i, e: (N.w[i][0], tuple(sorted((g, str(c)) for g, c in e.items())))      # noqa: E731
        look, Z = {key(i, e): i for i, e in enumerate(ix)}, collections.defaultdict(float)
        for (i, k), v in X.items():
            if fb not in ix[i]:
                Z[i, k] += v
                continue
            for b in range(3):
                Z[look[key(i, ix[i] | {fb: b})], k] += R[b, ix[i][fb]] * v
        Z = {f: float(v) for f, v in Z.items() if abs(v) > 1e-12}
        k4 = C.MU4 * C.ETA(12)
        print("Azc: error of D and F before and after the turn", *(f"{S.solve(q, k4)[1]:.0e}" for q in (X, Z)), "| A", {nm(N, f): round(v, 3) for f, v in Z.items() if N.w[f[0]][0] == A})
        pickle.dump(Z, open(T.TMP / "turned.pkl", "wb"))


class Turned:
    """Azc in the turned basis; E[a], G[b]: component a, b of E, G' by the index of its hidden SU(3)"""

    def __init__(self):
        self.S = S = C.Case()
        self.N, self.Z = S.N, pickle.load(open(T.TMP / "turned.pkl", "rb"))
        ix, N = T.index(S.N), S.N
        self.fa, self.fb = next(iter(ix[N.find(E, 0)])), next(iter(ix[N.find(GP, 0)]))
        self.E, self.G = (sorted((N.find(m, c) for c in range(3)), key=lambda i: ix[i][f]) for m, f in ((E, self.fa), (GP, self.fb)))
        t = np.zeros((3, 3))
        for (i, k), v in self.Z.items():
            if N.w[i][0] == TT:
                t[k, ix[i][self.fa]] = v
        self.t = np.abs(t).argmax(1)                                      # T@k points along this axis
        self.lean = max(abs(t[k, a]) for k in range(3) for a in range(3) if a != self.t[k])
        self.clean = {f: v for f, v in self.Z.items() if not (N.w[f[0]][0] == TT and ix[f[0]][self.fa] != self.t[f[1]])}
        self.rows = [(a, i) for i in range(3) for a in range(3) if a != self.t[(i + 2) % 3]]      # no mass with A T
        self.cols = [(b, k) for k in range(3) for b in (1, 2)]
        self.f = lambda m, c, k: (N.w[(self.E if m == E else self.G)[c]][1], k)


def terms():
    N = T.Neutral()
    c, cop = collections.Counter(), set()
    for t, x in T.tensors(N):
        n = [N.w[i][0] for i, _ in t]
        if E in n or GP in n:
            c[tuple(sorted(T.NAMES[q] for q in n))] += 1
            if E in n:
                d = {N.w[i][0]: k for i, k in t}
                cop.add((d[A], d[E], d[GP], d[TT]))
                assert abs(abs(x) - 1) < 1e-9
    print("terms of W to four fields with E or G':", dict(c))
    print("copies (A, E, G', T):", sorted(cop))
    print("fields: ", {T.NAMES[m]: (N.ms[m]["cl"], N.ms[m]["lab"]) for m in (A, E, GP, TT)})


def mass(pt="Azc"):
    S = C.Case()
    N, X = S.N, S.point(pt)
    e, g = [[N.find(m, c) for c in range(3)] for m in (E, GP)]
    ex = np.zeros((9, 9))
    for t, c in T.tensors(N):
        d = {N.w[f[0]][0]: f for f in t}
        if E in d and GP in d:
            ex[3 * (d[E][0] - e[0]) + d[E][1], 3 * (d[GP][0] - g[0]) + d[GP][1]] += c * X.get(d[A], 0.) * X.get(d[TT], 0.)
    u, s, v = np.linalg.svd(ex)
    PE, PG, tot = u[:, 3:], v[3:].T, {}
    print(pt, "E G' with two values, exact: masses", s.round(3), "-> 6 + 6 fields without mass")
    for deg in range(2, 7):
        for a, i, b, j in itertools.product(range(3), repeat=4):
            q = (N.w[e[a]][1], i), (N.w[g[b]][1], j)
            m = S.monomials(X, q, deg, 1e-5)
            for k, (r, _) in (S.invariants(X, q, m, True) if m else {}).items():
                for z, w in enumerate(r):
                    tot.setdefault((deg, k, z), np.zeros((9, 9)))[3 * a + i, 3 * b + j] = w * S.sg[q[0][0]] * S.sg[q[1][0]]
    for (deg, k, z), M in tot.items():
        if np.abs(M).max() < 1e-10:
            continue
        cop = sorted({(int(a % 3), int(b % 3)) for a, b in zip(*np.nonzero(np.abs(M) > 1e-10), strict=True)})
        sub = np.outer(np.isin(np.arange(9) % 3, [c[0] for c in cop]), np.isin(np.arange(9) % 3, [c[1] for c in cop]))
        o = f"control: parallel to the exact tensor {abs((M * ex).sum()) / np.linalg.norm(M) / np.linalg.norm(ex * sub):.9f}" if deg == 2 else ""
        print("  values", deg, [f"{T.NAMES[a]}@{c}" for a, c in k], "invariant", z, "copies of E, G'", cop, f"| largest {np.abs(M).max():.1e} | on the fields without mass", [float(f"{x:.2g}") for x in np.linalg.svd(PE.T @ M @ PG)[1]], o)


def far(top=20):
    Q, rng = Turned(), np.random.default_rng(0)
    L = T.least(Q.N, [f for f, v in Q.clean.items() if abs(v) > .01], 14)
    print("T@k along axis", Q.t.tolist(), f"; components of T left out here: {Q.lean:.3f} at most")
    low = np.array([[str(L(Q.f(E, *r), Q.f(GP, *c))) for c in Q.cols] for r in Q.rows])
    print("rows E_a@i", Q.rows, "columns G'_b@k", Q.cols, "\nleast number of values, up to 14\n", low)
    for x in (8., 12., 16.):
        W, M, n = T.Weigh(Q.N, Q.clean, int(top), g=(4 * np.pi / x)**.5), np.zeros((6, 6)), np.zeros((6, 6), int)
        for (u, r), (w, c) in itertools.product(enumerate(Q.rows), enumerate(Q.cols)):
            z = W(Q.f(E, *r), Q.f(GP, *c))
            M[u, w], n[u, w] = (T.scale(z, x), z[0]) if z else (0, 0)
        s = np.array([np.linalg.svd(M * np.exp(rng.normal(size=(6, 6)) * .7) * np.exp(2j * np.pi * rng.random((6, 6))))[1] for _ in range(400)])
        print(f"1/alpha {x:.0f}: largest term by charges (GeV)\n", np.array([[f"{m:.0e}" for m in r] for r in M]), "\n values", n.tolist(), "\n six masses with random coefficients of size one, median", [f"{v:.0e}" for v in np.median(s, 0)], "| lightest, 5 to 95 %", [f"{v:.0e}" for v in np.percentile(s[:, 5], (5, 95))], flush=True)


def solve():
    Q = Turned()
    S, N, k4 = Q.S, Q.N, C.MU4 * C.ETA(12)
    P = np.round(24 * N.P).astype(int)
    G = np.round(24 * np.array([r for r, _ in T.lines(N)])).astype(int)
    old = S.refine

    def run(e, g, x):
        X, U, V = dict(Q.Z), [(i, e[1]) for i in Q.E], [(i, g[1]) for i in Q.G]
        for f in U + V:
            X[f] = 0.
        X[Q.E[e[0]], e[1]] = X[Q.G[g[0]], g[1]] = x
        Y, e0, e1, mv = S.solve(X, k4, lambda Y: [sum(Y[f]**2 for f in q) / x - x for q in (U, V)])
        on = [f for f, v in Y.items() if abs(v) > 1e-12]
        still = [r for r in G if not (P[[i for i, _ in on]] @ r).any()]
        print(f"E{e[0]}@{e[1]} G'{g[0]}@{g[1]} of size {x:.1e} = {x * 1.94e17:.0e} GeV: error {e0:.0e} -> {e1:.0e}, others moved {mv:.0e}; sum of squares in 70 digits, step by step", old(Y, steps=4)[0],
              f"| |E| {sum(Y[f]**2 for f in U)**.5:.3e} |G'| {sum(Y[f]**2 for f in V)**.5:.3e} | integer rank of the charges {(r := CC.rank(P[[i for i, _ in on]]))} of 22, hidden roots that no value feels {2 * len(still)} of 34 -> forces left at least 8 + {22 - r} + {2 * len(still)} = {30 - r + 2 * len(still)}", flush=True)
        return Y
    X = Q.Z
    print("Azc itself: integer rank", CC.rank(P[[i for i, v in X]]))
    for x in (.3, .01, 2e-7, 5e-8):
        Y = run(EM, GM, x)
    print("  generators that leave the point of size 0.3 whole (18 hidden commuting, 34 roots), by singular values:", T.unbroken(N, run(EM, GM, .3))[0])
    print("control, a pair of copies that the rule by hand excludes:")
    run((0, 2), (1, 2), .1)
    pickle.dump(Y, open(T.TMP / "on.pkl", "wb"))


def empty():
    """number of values in the terms of up to 12 values: Azc as stored, and turned; a gauge-invariant term that is not zero must show up in both"""
    Q = Turned()
    N, a = Q.N, Q.S.a
    A_, B_ = next((A_, B_) for nm_, y, _, A_, B_ in T.kinds(N.s, N.r, np.zeros(len(N.s["P"]), int)) if (nm_, y) == ("(1,2)", 0.))
    for name, X in (("as stored", Q.S.point("Azc")), ("turned", Q.Z)):
        W, d, u = T.Weigh(N, X, 12, g=1.02333, least_=1e-9), collections.Counter(), collections.Counter()
        for i, j, k, l in itertools.product(A_, B_, range(3), range(3)):
            if (i, k) != (j, l) and (z := W((i, k), (j, l))):
                d[z[0]] += 1
        for x, i, k, l in itertools.product(a["d"], range(3), range(3), range(3)):
            if z := W((a["u"][0], i), (a["d"][0], k), (x, l), (N.w[Q.E[1]][1], 0)):
                u[z[0]] += 1
        print(name, "| mass terms of the doublets of charge +-1/2 by number of values", dict(d), "| u d d E", dict(u), flush=True)


def others(what="tau"):
    """the same control on two older counts at Azc: tau (up to 20 values) and the neutral partners of the leptons (up to 14), as stored and turned; what E and G' add is of second order"""
    from core_neutral import point60
    Q = Turned()
    S, N, a = Q.S, Q.N, Q.S.a
    X = S.point("Azc")
    vh = np.linalg.svd(S.quad(X, a["Hu"], a["L"]))[2][5:]
    light = [(int(a["L"][i // 3]), i % 3) for i in range(9) if np.abs(vh[:, i]).max() > .3]
    for name, V in (("as stored", X), ("turned", Q.Z)) if what == "tau" else ():
        W = T.Weigh(N, V, 14, g=1.02333, least_=1e-9)
        t = [z for p, q in itertools.combinations(light, 2) for c in range(3) if (z := W(p, q, (a["e"][0], c)))]
        print(name, "| lepton terms, up to 14 values: numbers", dict(sorted(collections.Counter(z[0] for z in t).items())), "largest", max((f"{(C.MU4 * C.ETA(12))**z[0] * z[1]:.0e}" for z in t), key=float, default=None), flush=True)
    if what == "tau":
        return
    _, _, r = point60("Azc")
    _, s, w = np.linalg.svd(r["y"] @ r["flat"], full_matrices=False)
    part = sorted({i for k in range(4) if s[k] > 1e-6 for i in np.flatnonzero(np.abs(r["flat"] @ w[k]) > .1)})
    f = lambda i: (N.w[i // 3][1], i % 3)                                # noqa: E731
    flat = [i for i in range(3 * len(N.w)) if np.linalg.norm(r["flat"][i]) > .07 and abs(N.P[i // 3] @ T.baryon(N, list(X))[1]) < .01]
    ix = T.index(N)
    print("partners", [N.label((i // 3, i % 3)) for i in part], "feel the turned group:", any(Q.fb in ix[i // 3] for i in part))
    for name, V in (("as stored", X), ("turned", Q.Z)):
        W = T.Weigh(N, V, 10, g=1.02333, least_=1e-9)
        n = [z for i in part for j in flat if (z := W(f(i), f(j)))]
        print(name, "| neutrino partner with a field without mass, up to 10 values", dict(sorted(collections.Counter(z[0] for z in n).items())), flush=True)


def half(top=24):
    Q, out = Turned(), {}
    N, a = Q.N, Q.S.a
    W = T.Weigh(N, Q.Z, int(top), g=1.02333, least_=1e-9)
    d = [(i, k) for i in a["d"] for k in range(3)]
    for r in Q.rows:
        z = [z for i, (p, q) in itertools.product(range(3), itertools.combinations_with_replacement(d, 2)) if (z := W((a["u"][0], i), p, q, Q.f(E, *r)))]
        out[str(r)] = max(z, key=lambda z: T.scale(z, 12.), default=None)
        print(f"E{r[0]}@{r[1]}: largest u d d E (values, product) {out[str(r)]}; numbers of values {dict(collections.Counter(x[0] for x in z))}", flush=True)
    keep("u d d E, by direction of E", out)


def pairs(kind="0", part="0", parts="1", top=24, tag=""):
    Q, kind = Turned(), int(kind)
    N, P = Q.N, Q.S.P
    nm_, y, _, A_, B_ = T.kinds(N.s, N.r, np.zeros(len(P), int))[kind]
    b = np.round(P @ T.baryon(N, [f for f, v in Q.Z.items() if abs(v) > .01])[1], 3)
    W = T.Weigh(N, Q.Z, int(top), g=1.02333, least_=1e-9)
    V18 = T.Weigh(N, Q.Z, 18, g=1.02333, least_=1e-9)                     # control: masses without E from terms of up to 18 values only
    U, V = ([(int(i), k) for i in f for k in range(3)] for f in (A_, B_))
    e, g = Q.f(E, *EM), Q.f(GP, *GM)

    def one(p, q):
        """(number of values, product, 0 without E, +1 with E, -1 with G')"""
        s = round(float(b[p[0]] + b[q[0]]), 2)
        if p == q or s not in (0., 1., -1.):
            return None
        z = (W if s or not tag else V18)(p, q, *{0.: (), -1.: (e,), 1.: (g,)}[s])
        return z and (*z, int(-s))
    rows = {u: [one(p, q) for q in V] for u, p in enumerate(U) if u % int(parts) == int(part)}
    pickle.dump(rows, open(T.TMP / f"rows_{kind}_{part}.pkl", "wb"))
    if int(part) + 1 < int(parts):
        return
    for z in range(int(parts) - 1):
        rows |= pickle.load(open(T.TMP / f"rows_{kind}_{z}.pkl", "rb"))
    M = [rows[u] for u in range(len(U))]
    twin = (nm_, y) == ("(1,2)", 0.)                                      # A_ and B_ are the same fields: antisymmetric
    if twin:
        at = [V.index(u) for u in U]
        M = [[r[a] for a in at] for r in M]
    print(nm_, "6Y", y, "baryon number", dict(collections.Counter(float(b[i]) for i, _ in U)), "one entry of two" if twin else "", "| least number of values in each row", [min((z[0] for z in r if z), default=None) for r in M])
    pickle.dump((f"{nm_} {y:g}", M, twin), open(T.TMP / f"matrix_{kind}{tag}.pkl", "wb"))


GRID = (8., 12., 16., 20., 24., 28., 32., 36.)


def masses():
    """median masses with random coefficients of size one, from the matrices of `pairs`"""
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import maximum_bipartite_matching
    for kind in ("0", "1", "2", "3", "4", "218"):
        name, M, twin = pickle.load(open(T.TMP / f"matrix_{kind}.pkl", "rb"))
        n0 = int((maximum_bipartite_matching(csr_matrix([[int(z is not None and z[2] == 0) for z in r] for r in M])) >= 0).sum())
        rng, out, n = np.random.default_rng(int(kind)), {}, len(M)
        print(name, "| control: terms without E up to 18 values" if kind == "218" else "", f"| {n} fields, {n0} with a mass that needs neither E nor G'")
        for x in GRID:
            m0, m1 = (np.array([[0. if z is None or (z[2] != 0) != w else T.scale((z[0] + w, z[1]), x) for z in r] for r in M]) for w in (0, 1))
            s, t = [], []
            for _ in range(60):
                c = np.exp(rng.normal(size=m0.shape) * .7) * np.exp(2j * np.pi * rng.random(m0.shape))
                c = np.triu(c, 1) - np.triu(c, 1).T if twin else c
                u, v, w = np.linalg.svd(m0 * c)
                s.append(v[:n0])
                if n0 < n:                                                   # fields left without mass, joined by E or G' at first order; the noise of m0 stays out
                    t.append(np.linalg.svd(u[:, n0:].conj().T @ (m1 * c) @ w[n0:].conj().T)[1])
            out[f"{x:.0f}"] = {"without E": np.median(s, 0)[::2 if twin else 1].tolist(), "for one unit (1.94e17 GeV) of E": np.median(t, 0)[::2 if twin else 1].tolist() if t else []}
            if x in (12., 16., 20.):
                print(f"  1/alpha {x:.0f}: masses (GeV) without E", [f"{v:.0e}" for v in out[f"{x:.0f}"]["without E"]], "| through E, for E = 1e10 GeV", [f"{v / 1.94e7:.0e}" for v in out[f"{x:.0f}"]["for one unit (1.94e17 GeV) of E"]], flush=True)

        keep(f"masses {name}" + (" control" if kind == "218" else ""), out)


def keep(k, v):
    p = C.DATA / "core_baryon60.json"
    d = json.loads(p.read_text()) if p.exists() else {}
    d[k] = v
    p.write_text(json.dumps(d, indent=0, default=float) + "\n")


def window():
    """E against m_S: ceiling from the proton (u d d E with Q d L), size asked for the doublets of charge +-1/2 above 1 TeV, natural size m_S / g; then the three forces with the masses of the point"""
    from a2cubed_5_proton import LIMIT
    from core_check70 import A0, LOW, MZ, PAIR, SM, SUSY
    from scipy.optimize import linprog
    d = json.loads((C.DATA / "core_baryon60.json").read_text())
    ud = d["u d d E, by direction of E"][str(EM)]
    m = {k[7:]: v for k, v in d.items() if k.startswith("masses") and not k.endswith("control")}
    c18 = next(v for k, v in d.items() if k.endswith("control"))
    name = {"(3,1) 1": "triplet of half charge", "(3,1) -2": "d", "(1,2) 0": "doublet of half charges", "(1,2) 3": "Higgs or L", "(1,1) 3": "single of charge 1/2"}
    print("LIMIT", LIMIT, "GeV^-2; u d d E", ud)
    for x in (8, 12, 16, 20, 28):
        g = (4 * np.pi / x)**.5
        w = lambda n, v=1.: g * (.317 * g)**n * v                        # noqa: E731
        lo = [1e3 * 1.94e17 / q[f"{x}"]["for one unit (1.94e17 GeV) of E"][2] for q in (m["(1,2) 0"], c18)]
        for ms in (1e10, 1e11, 1e12, 1e13):
            up = LIMIT * ms**2 / (w(0) * w(*ud) * .317 * g) * 1.94e17
            print(f"1/alpha {x}, m_S {ms:.0e}: E below {up:.0e} (proton) | above {lo[0]:.0e} (terms to 32 values) or {lo[1]:.0e} (without E, only terms to 18) for doublets above 1 TeV | m_S / g = {ms / g:.0e} GeV")
    print("forces: least miss of 1/alpha at M_Z (accepted 0.5) for masses exactly those of the point | within a factor 10 both ways | free down to m_S")
    for ms in (1e10, 3e10, 1e11, 3e11, 1e12, 1e13):
        o = []
        for x in range(8, 37):
            g, l = (4 * np.pi / x)**.5, []
            a, b = [int(max(z for z in GRID if z <= x)), int(min(z for z in GRID if z >= x))]
            t = 0 if a == b else (x - a) / (b - a)
            E_ = ms / g
            for k, v in m.items():
                p, q = ([*v[f"{z}"]["without E"], *(E_ / 1.94e17 * r for r in v[f"{z}"]["for one unit (1.94e17 GeV) of E"])] for z in (a, b))
                q = np.exp((1 - t) * np.log(np.maximum(p, 1e-3)) + t * np.log(np.maximum(q, 1e-3)))
                l += [(name[k], z) for z in (q[:-1] if k == "(1,2) 3" else q)]      # one Higgs pair is light
            up = 5.27e17 * g
            r = A0 - x * np.array([5 / 3, 1, 1]) - (SM * np.log(ms / MZ) + LOW * np.log(ms / 3e3) + SUSY * np.log(up / ms)) / 2 / np.pi
            S, M = np.array([PAIR[k] for k, _ in l], float), np.array([z for _, z in l])
            r = r - (2 / 3 * S * np.log(ms / np.clip(M, 1e3, ms))[:, None]).sum(0) / 2 / np.pi      # below m_S only the fermions
            row = [x, np.abs(r - (S * np.log(up / np.clip(M, ms, up))[:, None]).sum(0) / 2 / np.pi).max()]
            for f, h in ((10., 10.), (3., 1e99)):
                bo = [np.log(up / np.clip(z, ms, up)) / 2 / np.pi for z in (f * M, M / h)]
                z = linprog(np.r_[np.zeros(len(M)), 1], A_ub=np.c_[np.vstack([S.T, -S.T]), -np.ones(6)], b_ub=np.r_[r, -r], bounds=[*zip(*bo, strict=True), (0, None)])
                row.append(z.fun)
            o.append([*row, (r - (S * np.log(up / np.clip(M, ms, up))[:, None]).sum(0) / 2 / np.pi).round(1).tolist()])
        print(f"m_S {ms:.0e}, E = m_S / g:", *(f"{t} {min(o, key=lambda q: q[i])[i]:.2f} (1/alpha {min(o, key=lambda q: q[i])[0]})" for i, t in ((1, "exact"), (2, "factor 10"), (3, "free"))), "| 1/alpha that pass when free", [q[0] for q in o if q[3] < .5], "| differences at the best exact one (Y, weak, colour)", min(o, key=lambda q: q[1])[4], flush=True)


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    globals()[sys.argv[1]](*sys.argv[2:])

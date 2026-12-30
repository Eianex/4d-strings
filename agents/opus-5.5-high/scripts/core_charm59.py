# ruff: noqa: E501, E741
r"""CORE-73: second family and vacuum of M59 = N(D6^4) - A2, shift (16, 28, 40, 17)   (report core-charm59.md, R12140 to R12151)

build DIR     hypercharge and symmetries of order 2 and 3 of M59 (needs sixth_lattices_scan.cpp compiled as DIR/scan)
masses DIR    exact coefficients of the up, down and lepton terms with one value; least number of values of the rest; fractional coloured pairs
program DIR   by charges only: D = 0, no F equation with a term alone (W to four fields), light H_u = 286, extra pairs massive, charm: feasible or not
frames DIR    why there is no vacuum: hidden SU(3) x SU(2) turned to a convenient frame, three cases, the programme of charges in each
vacuum DIR    D = 0 of the whole group with F = 0 to three and to four fields, for every protecting symmetry of M59; controls
up DIR        up masses at points with D = cubic F = 0 for every mixture of the two H_u
pattern DIR   forces left by the turn, its square and its cube: is the lepton a fourth colour?
forces DIR    the stored point of 65 values: masses of the fractional coloured pairs, miss of the forces with 1/alpha from 3 to 26
Size of one more value: |lambda| / (2 pi) * g sqrt(X) / (2 pi).  Run: PYTHONPATH=../../../src:. CORE_DATA=<stored data> python core_charm59.py <command> DIR
"""
import itertools
import json
import sys
import time
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path

import core_filter70 as F
import numpy as np
from core_charm56 import ETA, G0
from few_values_ilp import Few
from scipy.optimize import Bounds, LinearConstraint, least_squares, milp
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

N59 = 59
KAP = 1.9913907427627535                                                # |lambda| / 2 pi of the four-field terms used here (command masses)
B1, B2, PSI, PSJ, PHI = (295, 297, 299), (296, 298, 300), (66, 67, 68), (101, 102, 103), (4, 5, 6)      # two 3bar of SU(3) (one doublet of SU(2)), 3bar, 3bar, 3


def build(D):
    """core_filter70.build for this string alone, then its symmetries"""
    s = json.load(open(F.HERE / "core_direct.json"))["D6^4-D6"]["one"]["readings"]
    json.dump({"D6^4-D6": {"one": {"readings": [r for r in s if r["small"] == [16, 28, 40, 17]]}}}, open(D / "core_direct.json", "w"))
    F.HERE = D
    F.build(D)
    json.dump([{}] * N59 + json.load(open(D / "readings.json"))[:1], open(D / "readings.json", "w"))
    M = F.get(json.load(open(D / "readings.json"))[N59])
    R = F.Rule(M)
    for n in (2, 3):
        J = F.search(M, n, R)
        np.save(D / f"sym{N59}_{n}.npy", np.array([c for c, _ in J], np.int8))
        np.save(D / f"sym{N59}_{n}_names.npy", np.array([F.name(s, n) for _, s in J]))
        print("order", n, dict(Counter(F.name(s, n) for _, s in J)))


class String:
    """M59, its good baryon parities (the eight sets of 85 even neutral fields) and W of the neutral fields to four fields"""

    def __init__(self, D):
        from core_forces import Group
        self.D, self.M = D, F.get(json.load(open(D / "readings.json"))[N59])
        M = self.M
        self.E, self.N, self.G = F.exact(M), [int(i) for i in M.at["N"]], Group(M)
        self.sym = {n: (np.load(D / f"sym{N59}_{n}.npy").astype(int), np.load(D / f"sym{N59}_{n}_names.npy")) for n in (2, 3)}
        c, n = self.sym[2]
        self.sets = {}
        for x in c[n == "baryon parity"]:
            on = tuple(i for i in self.N if not x[i])
            if len(on) == 85:
                self.sets.setdefault(on, x)
        self.k, self.c = next((k, x) for k, x in sorted(self.sets.items()) if 142 in k and 131 in k)
        self.T = F.terms(M, self.N, 4)
        self.back = [{j: i for i, js in e.items() for j in js} for e in self.steps()]
        self.W = {n: self.signs(self.T.coupled((), n, top=n)[n]) for n in (3, 4)}
        self.hd = (263, 265, 271, 273, 314)

    def steps(self):
        G = self.G
        for a in G.simple:
            m = G.E[tuple(np.round(np.asarray(a) * 720).astype(int).tolist())]
            e = {i: [int(j) for j in np.flatnonzero(m[:, i])] for i in range(len(self.M.P))}
            if any(e[i] for i in self.N):
                yield e

    def signs(self, W):
        """{monomial: sign fixed by the hidden forces}, one free sign per invariant set to +1"""
        at, eq = {m: i for i, m in enumerate(W)}, []
        for e in self.back:
            rows = defaultdict(Counter)
            for m, n in at.items():
                for x in set(m):
                    if x in e:
                        r = list(m)
                        q = r.count(x)
                        r.remove(x)
                        rows[tuple(sorted([*r, e[x]]))][n] += q
            eq += list(rows.values())
        I, J = [a for r in eq for a in list(r)[:-1]], [b for r in eq for b in list(r)[1:]]
        nc, lab = connected_components(coo_matrix((np.ones(len(I)), (I, J)), shape=(len(W),) * 2), directed=False)
        out = np.zeros(len(W))
        for q in range(nc):
            k = np.flatnonzero(lab == q)
            p = {int(x): i for i, x in enumerate(k)}
            A = [r for r in eq if next(iter(r)) in p]
            B = np.zeros((max(len(A), 1), len(k)))
            for i, r in enumerate(A):
                for x, w in r.items():
                    B[i, p[x]] = w
            _, s, v = np.linalg.svd(B)
            v = v[int((s > 1e-9).sum()):]
            assert len(v) == 1                                           # one invariant per component
            out[k] = v[0] / v[0][np.argmax(np.abs(v[0]))]
        return dict(zip(W, out, strict=True))

    def flat(self, *f, top=4, T=None):
        d = (T or self.T).coupled(f, top=top)
        return [m for n in sorted(d) for m in d[n]]

    def solve(self, on, deg=4, seed=0, off=None, fix=()):
        """D = 0 of the whole group and F = 0 of W to `deg` fields for the fields neutral under the symmetry: (violation, z); fix: {field: X}"""
        M, G = self.M, self.G
        off = np.zeros(len(M.P), bool) if off is None else off
        on = np.array(sorted(on))
        n, p = len(on), {int(x): i for i, x in enumerate(on)}
        dF = defaultdict(list)
        for d in range(3, deg + 1):
            for m, x in self.W[d].items():
                for f in set(m):
                    r = list(m)
                    r.remove(f)
                    if not off[f] and set(r) <= p.keys():
                        dF[f].append(([p[a] for a in r], x * m.count(f) * (KAP * ETA)**(d - 3)))
        P, fx = list(dF.values()), [(p[f], x) for f, x in dict(fix).items()]
        T = np.array([q for m in G.E.values() if (q := m[np.ix_(on, on)]).any()]).reshape(-1, n, n)
        H, want = G.U @ M.P[on].T, -G.U @ G.anom / 12

        def res(y):
            z = y[:n] + 1j * y[n:]
            f, d = np.array([sum(x * np.prod(z[i]) for i, x in q) for q in P], complex), (T @ z) @ z.conj()
            return np.r_[H @ np.abs(z)**2 - want, d.real, d.imag, f.real, f.imag, [abs(z[i])**2 - x for i, x in fx]]

        def jac(y):
            z = y[:n] + 1j * y[n:]
            a, b = np.einsum("tij,i->tj", T, z.conj()), T @ z
            A, B, K, L = a + b, 1j * (a - b), np.zeros((len(P), n), complex), np.zeros((len(fx), 2 * n))
            for r, q in enumerate(P):
                for i, x in q:
                    for s in range(len(i)):
                        K[r, i[s]] += x * np.prod(z[[*i[:s], *i[s + 1:]]])
            for r, (i, _) in enumerate(fx):
                L[r, i], L[r, n + i] = 2 * z[i].real, 2 * z[i].imag
            return np.vstack([np.c_[2 * H * z.real, 2 * H * z.imag], np.c_[A.real, B.real], np.c_[A.imag, B.imag], np.c_[K.real, -K.imag], np.c_[K.imag, K.real], L])
        full = np.zeros(len(M.P), complex)
        try:
            q = least_squares(res, jac=jac, x0=np.random.default_rng(seed).normal(size=2 * n), xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=600)
        except np.linalg.LinAlgError:
            return 99., full
        full[on] = q.x[:n] + 1j * q.x[n:]
        return 2 * q.cost, full


class Charges(Few):
    """the programme of few_values_ilp with an adjustable largest size"""

    def __init__(self, S, c, cap, deg=4, off=()):
        from core_forces import charges
        super().__init__(S.M, S.E, c != 0, (), deg=deg, floor=1e-3, xmax=cap, off=off, clash=False)
        self.cap, self.directions = cap, lambda x: charges(S.M, np.array(x))

    def alone(self, ms):
        """these monomials may not leave one of them alone"""
        for m in ms:
            d = Counter(self.mono(x) for x in ms if x != m)
            d[self.mono(m)] -= 1
            self.add(dict(d), 0, np.inf)

    def solve(self, cost=None, limit=60, xcost=0., gap=1e-6):
        n, r = self.n, [(a, k, v) for a, d in enumerate(self.rows) for k, v in d.items()]
        K = coo_matrix(([t[2] for t in r], ([t[0] for t in r], [t[1] for t in r])), shape=(len(self.rows), self.nv)).tocsr()
        c, ub, w = np.zeros(self.nv), np.ones(self.nv), np.ones(self.nv)
        for k, v in (cost or dict.fromkeys(range(n), 1.)).items():
            c[k] = v
        ub[n:2 * n], w[n:2 * n] = self.cap, 0
        z = milp(c, constraints=LinearConstraint(K, self.lo, self.hi), integrality=w, bounds=Bounds(np.zeros(self.nv), ub), options={"time_limit": limit, "mip_rel_gap": gap})
        return z.status, z.mip_dual_bound, None if z.x is None else {self.C[i]: float(z.x[n + i]) for i in range(n) if z.x[i] > .5}


@lru_cache(None)
def string(D):
    return String(D)


def masses(D):
    from core_charm56 import Exact
    from m33_orders import least
    S = string(D)
    M, k, a, W = S.M, list(S.k), S.M.at, Exact(S.M)
    T, s = F.terms(M, k, 5), F.Sym(M, [S.c], [2])
    print(s.verdict(), s.kind)
    r4 = [m for m in S.W[4] if set(m) <= set(k)]
    print("W of the 85 even neutral fields: three fields", sum(set(m) <= set(k) for m in S.W[3]), "; four", len(r4), "with |lambda| / 2 pi", {round(abs(W(*m)), 5) for m in r4})
    for nm, A, B, H in (("up", a["Q+"], a["u"], (286, 291)), ("down", a["Q-"], s.kind["d"], S.hd), ("lepton", s.kind["L"], a["e"], S.hd)):
        for t in itertools.product(A, B, H):
            t = [int(i) for i in t]
            c = T.coupled(t)
            n = min(c, default=None)
            if n is not None and (n < 3 or nm == "up"):
                print("  ", nm, *t, "values", n, "terms", len(c[n]), [(m, round(abs(W(*t, *m)), 4)) if n < 2 else m for m in c[n][:3]])
    for h in (286, 291):
        for q, off in (("all", ()), ("142 off", (142,)), ("142, 44, 79 off", (142, 44, 79))):
            print("H_u", h, q, "least number of values, rows Q, columns u:", [[least(S.E, [int(i), int(j), h], [x for x in k if x not in off], top=14) for j in a["u"]] for i in a["Q+"]], flush=True)
    for h in (286, 291):
        print("H_u", h, "with H_d:", {d: least(S.E, [h, d], k, top=12) for d in S.hd})
    for i, j in ((239, (36, 71)), (242, (36, 71)), (227, (15, 16)), (230, (15, 16)), (233, (17, 18)), (236, (17, 18))):
        print("coloured pair", i, {x: least(S.E, [i, x], k, top=20) for x in j}, flush=True)


def wanted(S, W, five):
    f = S.flat
    T = F.terms(S.M, list(S.k), 5)
    for h in S.hd:
        W.alone(f(286, h, T=T))
    W.need([(44,), (79,)])
    W.need(f(291, 314, T=T))
    for i in (239, 242):
        W.need(f(i, 36, T=T) + f(i, 71, T=T))
    if five:
        W.add({W.at[142]: 1}, 0, 0)
        W.need([m for q in (179, 185) for u in (53, 88) for m in f(q, u, 286, top=5, T=T) if len(m) == 5])
    else:
        W.need([(142,)])


def program(D):
    S, t0 = string(D), time.time()
    for cap, five in ((6., False), (6., True), (8., False), (8., True)):
        W = Charges(S, S.c, cap)
        wanted(S, W, five)
        z = W.least(limit=60, steps=60)
        print("largest size", cap, "| charm with", "five values, 142 off" if five else "142", "| status", z.get("status"), "values", z["X"] and len(z["X"]), "least proved", z.get("proved"), {i: round(x, 2) for i, x in sorted((z["X"] or {}).items())}, round(time.time() - t0), "s", flush=True)


CASES = {"1. two directions of B parallel to psi, not zero: B = 295 only": (*B1[1:], *B2, *PSI[1:], *PSJ[1:]), "1 again, with phi turned: 6 = 0 (F of 283), 5 = 0": (*B1[1:], *B2, *PSI[1:], *PSJ[1:], 5, 6),
         "2. B = 0, phi turned to 4": (*B1, *B2, 5, 6), "3. psi = psi' = 0, phi turned to 4": (*PSI, *PSJ, 5, 6)}


def charge(S, k, off):
    """a hidden charge q with q >= 0 for every field that may be on, while D = 0 asks for a total of -1: {fields: q} of the rest, or None"""
    from scipy.optimize import linprog
    P, A = S.M.P, -S.M.P.sum(0) / 12
    s = np.linalg.svd(P, full_matrices=False)
    on = [i for i in k if i not in off]
    n, r = len(on), len(B := s[2][s[1] > 1e-6])
    z = linprog(np.r_[np.zeros(r), np.ones(n)], A_eq=np.vstack([np.c_[P[on] @ B.T, -np.eye(n)], np.r_[B @ A, np.zeros(n)]]), b_eq=np.r_[np.zeros(n), -1.], bounds=[(None, None)] * r + [(0, None)] * n)
    if z.status:
        return None
    q = P @ (z.x[:r] @ B)
    assert q[on].min() > -1e-6
    return {"positive": sum(q[on] > 1e-6), "negative, all of them off": {i: round(float(q[i]), 3) for i in k if q[i] < -1e-6}}


def frames(D):
    S = string(D)
    for nm, off in CASES.items():
        print(nm, "| charge that forbids D = 0:", charge(S, S.k, (*off, 301, 302)))
    for n, (_, c) in enumerate(sorted(S.sets.items())):
        out = {}
        for nm, off in CASES.items():
            for deg in (3, 4):
                W = Charges(S, c, 200., deg, (*off, 301, 302))
                if nm[0] == "1":
                    W.add({W.at[295]: 1}, 1, np.inf)
                out[nm, deg] = W.solve({0: 0.})[0]
        W = Charges(S, c, 200., 4)
        print("set", n, "| no frame:", W.solve({0: 0.})[0], "|", {f"{a} (W to {d})": x for (a, d), x in out.items()}, "(0 there is one, 2 none)", flush=True)


def vacuum(D):
    S, t0 = string(D), time.time()
    M = S.M
    for k in (S.k,):
        off = S.c != 0
        for s in range(3):
            e, z = S.solve(k, 3, s, off)
            b = max(abs(z[p[i]] * z[q[j]] - z[p[j]] * z[q[i]]) for p in (PSI, PSJ) for q in (B1, B2) for i, j in ((0, 1), (0, 2), (1, 2)))
            print("three fields, seed", s, f"{e:.0e}", "forces left", S.G.left(z)[0], {i: round(abs(z[i])**2, 2) for i in (28, 128, 142, 44, 79, 301, 302)}, "largest psi x B", round(b, 2))
        print("four fields, 12 seeds:", sorted({round(S.solve(k, 4, s, off)[0], 3) for s in range(12)}), flush=True)
        for x in (1., .3, .1, .01):
            r = [S.solve(k, 3, s, off, {142: x}) for s in range(4)]
            print("three fields, X142 fixed at", x, f"{min(e for e, _ in r):.1e}", {i: round(abs(min(r, key=lambda t: t[0])[1][i])**2, 3) for i in (142, 44, 79, 128)}, flush=True)
    print("control: no symmetry, all 143 neutral fields, four fields:", [f"{S.solve(S.N, 4, s)[0]:.0e}" for s in range(3)], round(time.time() - t0), "s", flush=True)
    for nm, N in (("baryon parity", 2), ("lepton parity", 2), ("matter parity", 2), ("baryon and lepton triality", 3)):
        c, names = S.sym[N]
        sets, t = {}, Counter()
        for x in c[names == nm]:
            sets.setdefault(tuple(i for i in S.N if not x[i]), x)
        for on, x in sets.items():
            why = F.open_(M, x != 0)[1]
            if why == "passes":
                why = "no F = 0 to four fields" if min(S.solve(on, 4, s, x != 0)[0] for s in range(3)) > 1e-20 else "D and F to four fields"
                if why[0] == "n":
                    why = "no D = 0 for the whole group" if min(S.G.solve(np.array(on), tries=1, seed=s)[0] for s in range(3)) > 1e-20 else "no F = 0 to three fields" if min(S.solve(on, 3, s, x != 0)[0] for s in range(3)) > 1e-20 else why
            t[len(on), why] += 1
        print(nm, "symmetries", int((names == nm).sum()), "different sets", len(sets), dict(t), round(time.time() - t0), "s", flush=True)


def up(D):
    """up masses at the cubic points: M = [[0, 0, a], [x, 0, y], [0, x, z]] with a the part 291 of the light Higgs (first order) and b the part 286"""
    S = string(D)
    for s in range(3):
        e, z = S.solve(S.k, 3, s, S.c != 0)
        out = []
        for t in (1., .3, .1, .03, .01, .003, .001):                     # share of 286
            a, b = (1 - t * t)**.5, t * KAP * ETA
            m = np.array([[0, 0, a], [b * z[142], 0, b * z[44]], [0, b * z[142], b * z[79]]])
            v = np.linalg.svd(m, compute_uv=False)
            out.append((t, f"charm/top {v[1] / v[0]:.4f} up/charm {v[2] / v[1]:.4f}"))
        print("seed", s, f"{e:.0e}", "X142, X44, X79", [round(abs(z[i])**2, 4) for i in (142, 44, 79)], out)


def pattern(D):
    import core_direct as C
    from nosusy_z3_class import algebra
    S = string(D)
    M = S.M
    x, _ = C.chirals(M.L, M.V)
    for n in (1, 2, 3):
        g = C.gauge(M.L, n * x)
        al = algebra(g)
        home = lambda v, al=al: [a for a, s in al if np.linalg.matrix_rank(np.vstack([s, v]), tol=1e-6) == np.linalg.matrix_rank(s, tol=1e-6)]      # noqa: E731
        print("turn applied", n, "times:", "+".join(sorted(a for a, _ in al)), "| colour in", home(M.c), "| weak force in", home(M.w), "| 2 Y^2 inside each part", [round(2 * float(y @ y), 3) for _, s in al for y in [M.Y @ np.linalg.pinv(s) @ s] if y @ y > 1e-6])
    g, a = C.gauge(M.L, 2 * x), M.at
    print("a force of the squared turn takes some quark Q to a lepton L:", any((np.abs(g - M.P[q] + M.P[l]).max(1) < 1e-6).any() for q in a["Q-"] for l in a["L-"]), "; k_Y", round(2 * float(M.Y @ M.Y), 4))


def forces(D):
    from core_m56 import forces as miss
    S = string(D)
    P = json.load(open(F.HERE / "core_filter70.json"))["point of 59 with 65 values"]
    X = {int(i): a * a + b * b for i, a, b in P}
    for x0 in (20., 12.):
        L = F.pairs_at(S.M, X, 291, x=x0, deep=24)
        print("masses with 1/alpha =", x0, {f"{u} {y:g}": [(n, m and f"{m:.0e}") for n, m in v] for u, y, _, v in L if u == "(3,1)"})
        for ms in (1e7, 1e8, 1e9, 1e10):
            r = {float(x): round(miss(L, 5 / 3, ms, float(x)), 2) for x in np.arange(3, 26.5, .5)}
            b = min(r, key=lambda q: (r[q], -q))
            print(f"   m_S {ms:.0e}: miss at 1/alpha = 12: {r[12.]}, best {r[b]} at {b}", flush=True)
    for X0 in (1., 2., 6.):
        print("coloured fractional pairs with every even field at X =", X0, [(n, f"{1.94e17 * G0 * X0**.5 * (.317 * G0 * X0**.5)**(n - 1):.0e}") for n in (10, 11, 13, 14)], "GeV, coefficient 1")


if __name__ == "__main__":
    globals()[sys.argv[1]](Path(sys.argv[2]))

# ruff: noqa: E501, E741
r"""CORE-80: can the plane of M56 turned by 1/3 start to open?  (report core-grow.md, R12320 to R12339)

count    : every three-field coupling of the 32 fields U3 that move that plane.  Sectors add to 0 mod 6 and only sectors 0 to 3 have left-handed fields, so only U1 U2 U3 and U3 T3 T3 exist.
           The turn done three times leaves the plane still and has twice the supersymmetry: every |coupling| is the gauge coupling g.  gamma / g^2 = (number of pairs) - (a, a + 2 rho of the unbroken group), roots of square 2.
exact    : the same list from the stored selection rules, and |coefficient| with the exact program of the string
tip      : threshold for the sign of m^2, from the dependence of ln Z on the dilaton; range of scales; one-loop running of ln Z with the couplings of `count`
paths    : flat directions made of the 32 fields: least mean m^2 (linear programme over ALL of them), with our forces whole or not; can they pay the Fayet-Iliopoulos term alone?
far      : potential along the direction to its end, if only the dilaton breaks supersymmetry and W does not depend on the direction (symbolic)
place    : the 27 values of core-m56: terms of W up to five fields that feel field 25
Run: PYTHONPATH=../../../src:. CORE_DATA=<folder with the stored data> python core_grow.py count | exact | tip | paths | far | place
"""
import itertools
import json
import os
import sys
from pathlib import Path

import numpy as np

MS = 8.6e17
SCALES = (1e6, 1e7, 1e8, 1e9, 1e10, 1e11, 1e12)
key = lambda v: tuple(np.round(720 * v).astype(int).tolist())   # noqa: E731


class Plane:
    def __init__(self):
        from core_hidden56 import m56
        M = self.M = m56()
        self.P, self.K, self.g = M.P, M.K, M.g
        U = [np.flatnonzero((M.K == 0) & (np.round(M.h[:, j]) == 1)) for j in range(3)]
        T = np.flatnonzero(M.K == 3)
        self.F = U[2]
        by = {}
        for i in (*U[1], *T):
            by.setdefault((int(M.K[i]), key(M.P[i])), []).append(int(i))
        self.pairs = {}
        for a in self.F:
            q = M.P[a]
            u = [(int(i), j) for i in U[0] for j in by.get((0, key(-q - M.P[i])), [])]
            t = [(int(i), j) for i in T for j in by.get((3, key(-q - M.P[i])), []) if i < j]
            assert len(u) == int((np.round(M.P[U[0]] @ q, 5) == -1).sum()) and 2 * len(t) == int((np.round(M.P[T] @ q, 5) == -1).sum())   # nobody without a partner
            self.pairs[int(a)] = (u, t)
        self.cas = np.array([2 + (np.round(M.g @ M.P[a], 5) == -1).sum() for a in self.F])
        self.n = np.array([sum(map(len, self.pairs[a])) for a in self.F])
        self.gam = self.n - self.cas
        self.ours = np.vstack([M.c, M.w, M.Y])
        self.whole = np.abs(M.P[self.F] @ self.ours.T).max(1) < 1e-5
        self.A = M.P.sum(0)

    def name(self, a):
        q = [f"{n}{tuple(np.round(s @ self.P[a]).astype(int).tolist())}" for i, (n, s) in enumerate(self.M.al) if np.abs(s @ self.P[a]).max() > .1]
        return f"Y {self.P[a] @ self.M.Y + 0:.2f} " + " ".join(q)


def count():
    S = Plane()
    print("order of the simple factors:", [n for n, _ in S.M.al], "colour", S.M.ic, "weak", S.M.iw)
    seen = {}
    for x, a in enumerate(S.F):
        seen.setdefault((round(float(S.P[a] @ S.M.Y), 3) + 0., len(S.pairs[a][0]), len(S.pairs[a][1]), int(S.cas[x]), round(float(S.A @ S.P[a])), bool(S.whole[x])), []).append(int(a))
    print("fields | Y | U1 U2 pairs, T3 T3 pairs | T/2 in g^2 | 2 C | gamma/g^2 | charge under the anomalous force | neutral for us")
    for (y, u, t, c, q, w), f in sorted(seen.items(), key=lambda z: z[1]):
        print(f"  {f} | {y} | {u}, {t} | {u + t} | {c} | {u + t - c:+d} | {q:+d} | {w} | {S.name(f[0])}")
    for a in (4, 25, 27, 46):
        print("  couplings of", a, ":", *S.pairs[a])


def exact():
    from core_charm56 import Exact
    from guarded_build_sets import Fields
    from m33_orders import Terms
    S = Plane()
    T = Terms(Fields(S.M, np.zeros(len(S.P), bool)), list(range(len(S.P))), 2)
    E, v = Exact(S.M), []
    for a in S.F:
        r = {tuple(sorted(m)) for m in T.coupled((int(a),)).get(2, [])}
        assert r == {tuple(sorted(m)) for t in S.pairs[a] for m in t}, a
        v += [abs(E(int(a), *m)) for m in r]
    print("32 fields: the stored rules, all 310 fields, give the same", len(v), "couplings; |coefficient| from", min(v), "to", max(v), "in units of g")


def limit(mu):
    return 16 * np.pi**2 / 12 / np.log(MS / mu)


def others(S):
    """three-field couplings among twisted fields only (T1 T2 T3 and T2 T2 T2, stored selection rules); their sizes are not computed"""
    from guarded_build_sets import Fields
    from m33_orders import Terms
    T = Terms(Fields(S.M, np.zeros(len(S.P), bool)), [int(i) for i in np.flatnonzero((S.K == 1) | (S.K == 2))], 2)
    out = {tuple(sorted((int(a), *m))) for a in np.flatnonzero(S.K >= 2) for m in T.coupled((int(a),)).get(2, [])}
    return np.array(sorted(t for t in out if len(set(t)) == 3))


def lnz(S, x, mus, more=None, size=0.):
    """ln Z of all fields at the scales mus, one loop, couplings of `count`, holomorphic couplings fixed, 1/alpha = x at the string scale.  SO(8) and its octets left out (they get strong; they meet no other field here).
    more, size: other couplings and their common size in units of g, a control."""
    from scipy.integrate import solve_ivp
    M, P, n = S.M, S.P, len(S.P)
    tri = np.array([(a, *m) for a in S.F for t in S.pairs[a] for m in t])
    own = len(tri)
    if more is not None:
        tri = np.vstack([tri, more])
    f = np.r_[np.ones(own), np.full(len(tri) - own, size**2)]
    G, simple = [], []
    for name, s in M.al:
        simple.append(s)
        if name == "D4":
            continue
        pr = np.linalg.pinv(s) @ s
        r = M.g[np.abs(M.g @ pr - M.g).max(1) < 1e-5]
        w = P @ pr
        c2 = (w * w).sum(1) + (np.round(P @ r.T, 5) == -1).sum(1)                # (a, a + 2 rho): right for weights of square < 2, all of ours
        G.append((c2, 3 * {1: 2, 2: 3}[len(s)] - (w * w).sum() / len(s) / 2))
    s = np.vstack(simple)
    ab = np.linalg.svd(np.eye(P.shape[1]) - np.linalg.pinv(s) @ s)
    B = P @ ab[0][:, ab[1] > .5]
    N = B.T @ B / 2

    def rhs(L, z):                                                                 # L = ln(MS / mu)
        y2 = f * np.exp(-z[tri].sum(1)) * 4 * np.pi / x
        g = np.bincount(tri.ravel(), np.repeat(y2, 3), n)
        for c2, b in G:
            g -= c2 / (x / 4 / np.pi - b * L / 8 / np.pi**2)
        g -= ((B @ np.linalg.inv(x / 4 / np.pi * np.eye(len(N)) + N * L / 8 / np.pi**2)) * B).sum(1)
        return g / 8 / np.pi**2
    L = np.log(MS / np.array(mus))[::-1]
    r = solve_ivp(rhs, (0, L[-1]), np.zeros(n), t_eval=L, rtol=1e-10, atol=1e-12)
    assert r.success, r.message
    return r.y[:, ::-1], rhs(0, np.zeros(n)) * 8 * np.pi**2 * x / 4 / np.pi


def masses(S, x, mus, *more):
    """m^2 / gravitino^2 = 1 - 3 x^2 d^2 ln Z / dx^2: only the dilaton breaks supersymmetry, zero energy"""
    e = .02 * x
    z = [lnz(S, x + k * e, mus, *more)[0] for k in (-1, 0, 1)]
    return 1 - 3 * x**2 * (z[0] - 2 * z[1] + z[2]) / e**2


def lp(S, idx, obj):
    """largest mean of obj over the flat directions made of the fields F[idx]: weights n >= 0, sum n = 1, sum n (charge) = 0"""
    from scipy.optimize import linprog
    s = linprog(-obj[idx], A_eq=np.vstack([S.P[S.F[idx]].T, np.ones(len(idx))]), b_eq=np.r_[np.zeros(S.P.shape[1]), 1], bounds=(0, None), method="highs")
    assert s.status == 0
    return -s.fun, {int(S.F[i]): round(float(v), 3) for i, v in zip(idx, s.x, strict=True) if v > 1e-7}


def tip():
    import sympy as sp
    S = Plane()
    s, g, L = sp.symbols("s gamma L", positive=True)                                # g^2 = 2 / s, ln Z = 2 gamma g^2 L / 16 pi^2
    z = 4 * g * L / (16 * sp.pi**2 * s)
    assert sp.simplify(3 * s**2 * sp.diff(z, s, 2) - 12 * g * (2 / s) * L / (16 * sp.pi**2)) == 0
    print("m^2 / gravitino^2 = 1 - 12 (gamma g^2) ln(M_s / mu) / 16 pi^2: least gamma g^2 that turns the sign")
    print("   ", {f"{m:.0e}": round(limit(m), 3) for m in SCALES}, "| starting at 4e17 or 2e18, for 1e8:", round(limit(1e8 * MS / 4e17), 3), round(limit(1e8 * MS / 2e18), 3))
    small = [i for i, a in enumerate(S.F) if S.cas[i] < 8]
    assert np.abs(lnz(S, 20., (1e8,))[1][S.F[small]] - S.gam[small]).max() < 1e-6   # the running starts with the numbers of `count`
    for x in (15., 17.5, 20., 25.):
        m = masses(S, x, SCALES)[S.F]
        print(f"1/alpha = {x}, g^2 = {4 * np.pi / x:.3f}: scale where m^2 < 0 (leading log | running); mean m^2 of the worst flat direction")
        for f in (25, 46, 48, 58, 60):
            i = list(S.F).index(f)
            ll = [f"{u:.0e}" for u in SCALES if S.gam[i] * 4 * np.pi / x > limit(u)]
            print(f"     field {f}: {max(ll, key=float, default='never')} | {max((f'{u:.0e}' for u, v in zip(SCALES, m[i], strict=True) if v < 0), key=float, default='never')}   m^2 at 1e6, 1e8, 1e10: {m[i][[0, 2, 4]].round(2)}")
        for n, idx in (("any", small), ("our forces whole", [i for i in small if S.whole[i]])):
            print(f"     {n:16}:", {f"{u:.0e}": round(-lp(S, np.array(idx), -m[:, k])[0], 2) for k, u in enumerate(SCALES)})
    more = others(S)
    print("control: the", len(more), "couplings among twisted fields only, all with one size (in g); 1/alpha = 17.5, at 1e6, 1e8, 1e10")
    for size in (0, .5, 1):
        m = masses(S, 17.5, SCALES[:5:2], more, size)[S.F]
        print(f"     size {size}: field 25 {m[list(S.F).index(25)].round(2)}, field 46 {m[list(S.F).index(46)].round(2)}; worst flat direction:", *(f"{n} {[round(-lp(S, np.array(idx), -m[:, k])[0], 2) for k in range(3)]}" for n, idx in (("any", small), ("| our forces whole", [i for i in small if S.whole[i]]))))


def paths():
    from scipy.optimize import linprog
    S = Plane()
    every, ours = np.arange(len(S.F)), np.flatnonzero(S.whole)
    print("largest mean gamma/g^2 over every flat direction of the 32 fields:", lp(S, every, S.gam.astype(float)))
    print("   with colour, weak force and hypercharge whole: from", -lp(S, ours, -S.gam.astype(float))[0], "to", lp(S, ours, S.gam.astype(float)))
    print("   fields that enter some flat direction, our forces whole:", [int(S.F[i]) for i in ours if lp(S, ours, np.eye(len(S.F))[i])[0] > 1e-6], "; any:", [int(S.F[i]) for i in every if lp(S, every, np.eye(len(S.F))[i])[0] > 1e-6])
    at, trio = {}, []
    for i in every:
        at.setdefault(key(S.P[S.F[i]]), []).append(i)
    for i, j in itertools.combinations(every, 2):
        for k in at.get(key(-S.P[S.F[i]] - S.P[S.F[j]]), []):
            if k > j:
                trio.append((i, j, k))
                print("   trio", S.F[[i, j, k]], "gamma/g^2", S.gam[[i, j, k]], "sum", S.gam[[i, j, k]].sum(), "| our forces whole", bool(S.whole[[i, j, k]].all()))
    apart = lambda a, b: np.abs(S.P[S.F[list(a)]] @ S.P[S.F[list(b)]].T).max() < 1e-5   # noqa: E731
    for c in (2, 3):
        sets = [t for t in itertools.combinations(trio, c) if all(apart(a, b) for a, b in itertools.combinations(t, 2))]
        print("  ", len(sets), "sets of", c, "commuting trios; sums of gamma/g^2:", sorted({tuple(sorted(int(S.gam[list(a)].sum()) for a in t)) for t in sets}), "; first:", [S.F[list(a)].tolist() for a in sets[0]] if sets else None)
    N = np.flatnonzero(np.abs(S.P @ S.ours.T).max(1) < 1e-5)
    for n, f in (("the 32", S.F), ("all neutral fields of every sector", N)):
        r = linprog(np.ones(len(f)), A_eq=S.P[f].T, b_eq=-S.A / 100, bounds=(0, None), method="highs")
        print("   can", n, "pay the Fayet-Iliopoulos term?", {0: "yes, by charges", 2: "no"}[r.status])
    for q in (-32, 16, 40):
        m2 = .718**2 * q / (2 * 192 * np.pi**2)
        print(f"   tree mass of a field of anomalous charge {q:+d} at the symmetric point, 1/alpha = 17.5: {'-' if q < 0 else '+'}({np.sqrt(abs(m2)) * 2.4e18:.1e} GeV)^2")


def far():
    import sympy as sp
    x = sp.symbols("x", positive=True)                                             # x = sum |phi|^2 in Planck units, K = -ln(1 - x)
    K = -sp.log(1 - x)
    first, metric = sp.diff(K, x), sp.diff(K, x) + x * sp.diff(K, x, 2)              # radial direction of a U(1, n) coset
    V = sp.simplify(sp.exp(K) * (3 + x * first**2 / metric - 3))
    assert sp.simplify(V - x / (1 - x)) == 0
    print("V / gravitino^2 =", sp.factor(V), "; slope", sp.factor(sp.diff(V, x)), "> 0 up to the end x = 1: no size is preferred there and the way out costs energy")


def place():
    from guarded_build_sets import Fields
    from m33_orders import Terms
    S = Plane()
    p = Path(__file__).resolve().parents[1] / "data" / "core_m56.json"
    d = json.loads((p if p.exists() else Path(os.environ["CORE_DATA"]) / "core_m56.json").read_text())["sizes chosen at 1e9 GeV, F to 4 fields"]
    on = sorted(map(int, d["X"]))
    print("values on:", on, "| of the plane:", [i for i in on if i in S.F])
    T = Terms(Fields(S.M, np.zeros(len(S.P), bool)), on, 4)
    print("terms made of 25 and the values alone:", T.coupled((25,), lo=2))
    for f in (4, 25, 27):
        r = {k: {n: len(t) for n, t in m.items() if n <= 3} for k in range(len(S.P)) if k not in on and k != f and (m := T.coupled((f, k), lo=1, top=3))}
        neutral = {k: v for k, v in r.items() if np.abs(S.P[k] @ S.ours.T).max() < 1e-5}
        print(f"   field {f}: fields k off with a term {f} k (values), {{values: terms}}: {neutral}")
    W = Terms(Fields(S.M, np.zeros(len(S.P), bool)), sorted({*on, 2, 3, 25, 26, 28}), 4)
    print("equation of field 294, values of the set and of the trios, up to four of them:", W.coupled((294,)), "| size X of 309:", d["X"]["309"], "| 294: sector", S.K[294], S.name(294))


if __name__ == "__main__":
    globals()[sys.argv[1]]()

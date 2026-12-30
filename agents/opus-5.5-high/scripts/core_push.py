# ruff: noqa: E501, E741
r"""core-push: does broken supersymmetry push the pair 289, 297 of M56 inwards or outwards?  (report core-push.md, R12500 to R12519)

rule    : the sign rule, derived twice (from ln Z and from the one-loop equations of the soft masses); N = 4 as a check of the unit; the neutral pair does not feel D terms
nine    : all three-field couplings of M56 against exact conservation of the left charge, the right charge and the three plane charges; the nine of the pair and the two zero rules of core-point56
sign    : mean mass squared of the pair at the symmetric point, all couplings exact, one-loop running, ranges of 1/alpha and scale; where it turns; where the pair would rest
place   : the same at the 28-value point: each loop is cut at the masses of the particles in it
pattern : other masses at the string scale: dilaton angle and three plane angles
trios   : the open sign of core-grow (R12326) with the exact couplings
The first call reads the string (about 40 s) and stores what is needed in CORE_TMP; the rest takes seconds.
Run: PYTHONPATH=../../../src:. CORE_DATA=<folder with the stored data> CORE_TMP=<scratch> python core_push.py rule | nine | sign | place | pattern | trios
"""
import os
import pickle
import sys
from functools import lru_cache
from pathlib import Path
from types import SimpleNamespace

import numpy as np

PAIR, MS, MP = (289, 297), 8.6e17, 2.4e18
XS = (15., 17.5, 20., 25.)


@lru_cache(None)
def data():
    p = Path(os.environ.get("CORE_TMP", "/tmp")) / "core_push.pkl"
    if p.exists():
        return SimpleNamespace(**pickle.loads(p.read_bytes()))
    from core_charm56 import ETA
    from core_stop import start
    C, W, o, _, on, x, _ = start()
    M, n = C.M, len(C.M.P)
    T, z = C.terms(np.zeros(n, bool), list(range(n)), 2), dict(zip(on, x.tolist(), strict=True))
    cub = {tuple(sorted((a, *m))) for a in range(n) for m in T.coupled((a,)).get(2, [])}
    T, q, H4 = C.terms(o, on, 2), M.P @ np.vstack([M.c, M.w, M.Y]).T, {}                  # H4: mass terms with two values
    for a in range(n):
        for b in range(a, n):
            if o[a] == o[b] and np.abs(q[a] + q[b]).max() < 1e-5:
                for m in T.coupled((a, b), lo=2, top=2).get(2, []):
                    H4[a, b, tuple(m)] = W(a, b, *m) * ETA
    d = dict(P=M.P, K=M.K, k=M.k, h=M.h, g=M.g, al=[(a, np.array(s)) for a, s in M.al], o=o, on=on, z=z, H4=H4, copies=C.c.n, cubic={t: W(*t) for t in sorted(cub)}, name=[C[i] for i in range(n)])
    p.write_bytes(pickle.dumps(d))
    return SimpleNamespace(**d)


def rule():
    import sympy as sp
    x, G, L, n, c = sp.symbols("x Gamma L n c", positive=True)                             # x = 1 / alpha, G = gamma / g^2 = n - c, g^2 = 4 pi / x
    a = 1 - 3 * x**2 * sp.diff(2 * G * 4 * sp.pi / x * L / (16 * sp.pi**2), x, 2)
    g2 = 4 * sp.pi / x
    b = 1 - L * (2 * n * g2 * (3 * 1 + 3) - 4 * c * g2 * 3) / (16 * sp.pi**2)                # pairs: 2 y^2 (sum of three m^2 + A^2); force: 8 C g^2 M^2 with c = 2 C; m^2 = 1, A^2 = M^2 = 3
    assert sp.simplify(a - 1 + 12 * G * g2 * L / (16 * sp.pi**2)) == 0 and sp.simplify(b - a.subs(G, n - c)) == 0
    print("m^2 / gravitino^2 = 1 - 12 (pairs - force) g^2 L / 16 pi^2, two derivations agree")
    for N in (2, 3, 5):                                                                    # unit: in the N = 4 theory gamma = 0.  W couples (1, 2, 3) with exponentials of size 1; a neutral partner gives |root . direction|^2, sum 2, in two orders
        e = np.eye(N)
        R = np.array([e[i] - e[j] for i in range(N) for j in range(N) if i != j])
        w = np.round(R @ R[0])
        pairs, force = int((w == -1).sum()) + 2 * 2, 2 + int(-w[w < 0].sum())
        assert pairs == force == 2 * N
        print(f"   N = 4 theory with SU({N}): pairs {pairs}, force {force}, gamma 0: a coupling of size 1 is g")
    D = data()
    print("total charge of the pair, largest component:", f"{np.abs(D.P[list(PAIR)].sum(0)).max():.0e}", "| under the anomalous force:", [round(float(D.P.sum(0) @ D.P[f])) for f in PAIR], "so every D term cancels in the mean")


def nine():
    D = data()
    V, n = np.c_[D.P, D.k, D.h], len(D.P)
    key = lambda v: tuple(np.round(720 * v).astype(int).tolist())   # noqa: E731
    at = {key(v): i for i, v in enumerate(V)}
    print("fields", n, "| different (left charge, right charge, plane charge):", len(at), "| left charge squared", sorted(set(np.round((D.P**2).sum(1), 6))), "| right squared", sorted(set(np.round((D.k**2).sum(1) + (D.h**2).sum(1), 6))), "| sum of plane charges", sorted(set(np.round(D.h.sum(1), 6))))
    goal = np.r_[np.zeros(V.shape[1] - 3), 1, 1, 1]
    law = {tuple(sorted((i, j, at[q]))) for i in range(n) for j in range(i, n) if (q := key(goal - V[i] - V[j])) in at}
    print("three-field couplings:", len(D.cubic), "| the same list as exact conservation:", law == set(D.cubic), "| sizes of the exact program:", sorted({round(abs(v), 12) for v in D.cubic.values()}), "| by sectors:", {s: sum(tuple(sorted(int(D.K[i]) for i in t)) == s for t in law) for s in sorted({tuple(sorted(int(D.K[i]) for i in t)) for t in law})})
    for f in PAIR:
        print("field", f, D.name[f], "sector", D.K[f], "plane charges", D.h[f].round(2).tolist())
        for t in sorted(law):
            if f in t:
                p = [i for i in t if D.copies[i] == 2]
                print("  ", t, "sectors", [int(D.K[i]) for i in t], "| one of the nine" if min(D.K[i] for i in t) else "| known (core-grow)", "| size", round(abs(D.cubic[t]), 12), "g | picture changes", round(D.h[list(t)].sum() - 3), "| fields with a second copy", len(p), "| state at the 28 values:", ["on" if i in D.on else "odd" if D.o[i] else "off" for i in t])


@lru_cache(None)
def plane():
    """input of core_grow.lnz with every coupling of the string"""
    D, pairs = data(), {}
    for a, b, c in D.cubic:
        pairs.setdefault(a, ([], []))[0].append((b, c))
    return SimpleNamespace(M=SimpleNamespace(al=D.al, g=D.g), P=D.P, K=D.K, F=sorted(pairs), pairs=pairs)


def counts():
    D = data()
    n = np.bincount(np.array(list(D.cubic)).ravel(), minlength=len(D.P))
    return n, 2 + (np.round(D.P @ D.g.T, 5) == -1).sum(1)


def mean(x, mus, start=MS):
    import core_grow
    from core_grow import masses
    core_grow.MS = start
    m = masses(plane(), x, mus)
    return m[list(PAIR)], m[list(PAIR)].mean(0)


def sign():
    n, c = counts()
    print("pairs, force, gamma / g^2:", {f: (int(n[f]), int(c[f]), int(n[f] - c[f])) for f in PAIR})
    mus = np.array([1e6, 1e8, 1e10, 1e12, 1e13, 1e14, 1e15, 1e16, 1e17])
    G = (n - c)[list(PAIR)].mean()
    fine = np.geomspace(1e6, 5e17, 400)
    for x in XS:
        g2 = 4 * np.pi / x
        one = 1 - 12 * G * g2 * np.log(MS / mus) / 16 / np.pi**2
        e, m = mean(x, mus)
        f = mean(x, fine)[1]
        V = f * (fine / np.sqrt(g2))**2                                                    # energy of the pair of common size v at the scale mu = g v
        i = np.flatnonzero((V[1:-1] < V[:-2]) & (V[1:-1] < V[2:])) + 1
        print(f"1/alpha {x}: mean m^2 at", {f"{u:.0e}": round(float(v), 2) for u, v in zip(mus, m, strict=True)}, "| first order", one.round(2).tolist())
        print("     289 and 297 at 1e8:", e[:, 1].round(2).tolist(), "| the sign turns at", f"{fine[np.flatnonzero(f < 0).max()]:.1e} GeV (first order {MS * np.exp(-16 * np.pi**2 / 12 / G / g2):.1e})", "| resting size v:", [f"{fine[k] / np.sqrt(g2):.1e} GeV, X = {(fine[k] / np.sqrt(g2) * 4 * np.pi / MP)**2 / g2:.1e}" for k in i], "| energy above it positive up to", f"{fine[-1]:.0e}", bool((V[i[-1]:] >= V[i[-1]]).all()) if len(i) else None)

    print("string scale 4e17, 2e18, 1/alpha 17.5: mean m^2 at 1e8, 1e16 GeV", [mean(17.5, np.array([1e8, 1e16]), M)[1].round(2).tolist() for M in (4e17, 2e18)])


def loops(x, X, low, longer=True, MS=MS, only=None):
    """effective logarithm of every coupling and of the forces for the pair, with the masses given by the values; X: sizes that replace the stored ones"""
    D = data()
    g2 = 4 * np.pi / x
    z = {i: v * np.sqrt(X[i] / abs(v)**2) if i in X else v for i, v in D.z.items() if only is None or i in only}
    unit, n = g2 * MP / 4 / np.pi, len(D.P)                                                # coupling 1 = g; |field| = M_P g sqrt X / 4 pi
    H = np.zeros((n, n), complex)
    for t, v in D.cubic.items():
        for a in range(3):
            b, c = t[(a + 1) % 3], t[(a + 2) % 3]
            if t[a] in z:
                H[b, c] += v * z[t[a]]
                H[c, b] += v * z[t[a]]
    if longer:
        for (a, b, m), v in D.H4.items():
            y = v * np.prod([z[i] for i in m])
            H[a, b] += y
            H[b, a] += y * (a != b)
    e, U = np.linalg.eigh(H.conj().T @ H)
    mass, U = unit * np.sqrt(np.maximum(e, 0)), abs(U)**2
    log = lambda m: np.log(MS / np.clip(m, low, MS))   # noqa: E731
    size = {i: abs(v)**2 * unit**2 for i, v in z.items()}
    N = sum(s * np.outer(D.P[i], D.P[i]) for i, s in size.items())
    w, B = np.linalg.eigh(N)
    out = {}
    for f in PAIR:
        pr = {}
        for t in D.cubic:
            if f in t:
                a, b = (i for i in t if i != f)
                pr[a, b] = float(U[a] @ log(np.maximum.outer(mass, mass)) @ U[b])
        r = [s for s in D.g if round(float(s @ D.P[f])) == -1]
        fo = float((D.P[f] @ B)**2 @ log(np.sqrt(np.maximum(w, 0)))) + sum(float(log(np.sqrt(sum(s for i, s in size.items() if abs(round(float(D.P[i] @ q))) == 1) / 2))) for q in r)
        out[f] = pr, fo
    return out, mass


def place():
    D = data()
    X = {i: abs(v)**2 for i, v in D.z.items()}
    s = X[297] - X[289]
    for lab, t, lon in (("the 28-value point", X[289], True), ("the same, mass terms with one value only", X[289], False), ("the pair at 3 times its size", 8.76, True), ("the pair nearly closed", 1e-3, True)):
        for x in (15., 19., 25.):
            r, mass = loops(x, {289: t, 297: s + t}, 1e8, lon)
            g2 = 4 * np.pi / x
            m = {f: 1 - 12 * g2 / 16 / np.pi**2 * (sum(p.values()) - fo) for f, (p, fo) in r.items()}
            up = {f: 1 - 12 * g2 / 16 / np.pi**2 * sum(p.values()) for f, (p, fo) in r.items()}
            print(f"{lab}, 1/alpha {x:g}: m^2 289 {m[289]:+.2f}, 297 {m[297]:+.2f}, mean {np.mean(list(m.values())):+.2f} | without the help of the forces {np.mean(list(up.values())):+.2f}")
            if x == 19.:
                for f, (p, fo) in r.items():
                    print("    ", f, "logarithm of each coupling", {k: round(v, 1) for k, v in p.items()}, "forces", round(fo, 1))
    k = 12 * 4 * np.pi / 19 / 16 / np.pi**2 / 2
    for lab, t, low, M in (("string scale 4e17", X[289], 1e8, 4e17), ("string scale 2e18", X[289], 1e8, 2e18), ("289 off, massless loops down to 1e8", 0., 1e8, MS), ("289 off, massless loops down to 1e6", 0., 1e6, MS)):
        r, _ = loops(19., {289: t, 297: s + t}, low, True, M)
        print(f"{lab}: mean m^2 {1 - k * sum(sum(p.values()) - fo for p, fo in r.values()):+.2f}")
    r, _ = loops(19., {}, 1e8)
    m = 1 - k * sum(sum(p.values()) - fo for p, fo in r.values())
    print("to turn the sign at the 28-value point every one of the 14 logarithms would have to grow by", round(m / k / 14, 1))
    for x in (15., 19., 25.):
        r, _ = loops(x, {}, 1e8, False, only=PAIR)
        print(f"masses from the pair alone, 1/alpha {x:g}: mean m^2 {1 - 12 * 4 * np.pi / x / 16 / np.pi**2 / 2 * sum(sum(p.values()) - fo for p, fo in r.values()):+.2f}")
        t = np.geomspace(1e-14, 10, 61)
        m = []
        for u in t:
            r, _ = loops(x, {289: u, 297: s + u}, 1e8)
            m.append(1 - 12 * 4 * np.pi / x / 16 / np.pi**2 / 2 * sum(sum(p.values()) - fo for p, fo in r.values()))
        m = np.array(m)
        assert (np.diff(np.sign(m)) != 0).sum() <= 1
        print("   closing the pair with the other values kept, X289 where the mean turns:", f"{t[np.flatnonzero(m < 0).max()]:.0e}" if (m < 0).any() else "never", "; least mean for X289 from 1e-3 to 10:", round(float(m[t > 1e-3].min()), 2))
    print("sum of |field|^2 of the 28 values in Planck units, 1/alpha 19:", round(sum(X.values()) * 4 * np.pi / 19 / 16 / np.pi**2, 2), "| logarithm with no masses at all, to 1e8 GeV:", round(np.log(MS / 1e8), 1))


def pattern():
    import sympy as sp
    D = data()
    for f in PAIR:
        assert np.abs(D.h[f] - [.5, .5, 0]).max() < 1e-6
    s, B, c = sp.symbols("s B c", real=True)                                               # s = share of planes 1 and 2, c = cos^2 of the dilaton angle, B = loop number of the dilaton case
    m = 1 - 3 * c * s / 2 - (1 - c) * B
    print("mean m^2 / gravitino^2 =", m, "| equal planes:", sp.factor(m.subs(s, sp.Rational(2, 3))), "| only plane 3:", sp.expand(m.subs(s, 0)), "| only planes 1, 2 turns at c =", sp.solve(m.subs(s, 1), c))
    b = {}
    for x in (15., 19., 25.):
        r, _ = loops(x, {}, 1e8)
        b[x] = np.mean([12 * 4 * np.pi / x / 16 / np.pi**2 * (sum(p.values()) - fo) for p, fo in r.values()]), 1 - mean(x, np.array([1e8]))[1][0]
    print("B at the 28-value point and at the symmetric point (1e8 GeV):", {k: tuple(round(float(v), 2) for v in y) for k, y in b.items()})
    for lab, i in (("28-value point", 0), ("symmetric point", 1)):
        for q in (0, 2 / 3, 1):
            print(f"  {lab}, 1/alpha 19, share of planes 1 and 2 = {q:.2f}: m^2 for cos^2 = 0, 1/4, 1/2, 3/4, 1:", [round(float(m.subs({s: q, B: b[19.][i], c: k / 4})), 2) for k in range(5)])
    sec = {}
    for i in range(len(D.P)):
        sec.setdefault((int(D.K[i]), tuple(D.h[i].round(2).tolist())), []).append(i)
    print("plane charges by sector:", {k: len(v) for k, v in sorted(sec.items())})


def trios():
    from core_grow import SCALES, lp, masses
    D, S = data(), plane()
    F = np.flatnonzero((D.K == 0) & (np.round(D.h[:, 2]) == 1))
    cas = counts()[1][F]
    T, idx = SimpleNamespace(P=D.P, F=F), np.flatnonzero(cas < 8)
    for x in XS:
        m = masses(S, x, SCALES)[F]
        print(f"1/alpha {x}: least mean m^2 over all flat directions of the 32 unturned fields, any force broken:", {f"{u:.0e}": round(-lp(T, idx, -m[:, k])[0], 2) for k, u in enumerate(SCALES)}, "| field 25 alone at 1e8:", round(float(m[list(F).index(25), 2]), 2))


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])

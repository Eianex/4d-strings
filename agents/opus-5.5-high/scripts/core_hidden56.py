# ruff: noqa: E501, E741
r"""CORE-65: what fixes the strength of all forces, and the scale of supersymmetry, in M56  (report core-hidden56.md, R11980 to R11999)

matter : hidden groups of M56, their matter, one-loop b with everything massless, and the anomalies with every U(1)
keep   : every set of hidden groups kept whole: D = 0 by charges, index of the matter that never gets a mass, visible pairs that never do; no parity (upper bound for all) and the 192 good parities
sets   : the 12 stored sets of values with SO(8) whole and W to four fields: terms of W made of the values alone (exact), discrete R symmetries that act on every field by a phase
octet  : least number of values in the octet masses with every allowed field on; largest term of every octet mass in the 12 sets, the reduction P = (det M)^(1/6) of the SO(8) condensate and the exact test 'never at any order'
race   : why no second group of M56 can balance SO(8); scale : gravitino mass and constant needed for x = 1/alpha from 20 to 30
joint  : x at which the three forces meet when the superpartner mass is the one that the SO(8) gives at the same x
together : the 12 sets with their own mass orders, their own octet masses, scalars at the gravitino mass of the SO(8), three choices for gauginos and higgsinos: least miss of the forces and the x where it happens
flat   : one field S with K = -ln(S + S*): mean mass squared of S at any minimum with zero energy, any W (symbolic)
Run: PYTHONPATH=../../../src:. CORE_DATA=<folder with the stored data> python core_hidden56.py <command>
"""
import itertools
import sys
from collections import Counter

import numpy as np
from core_forces import charges, load

COX = {"A1": 2, "A2": 3, "D4": 6}


def m56():
    from one_heavy_children_screen import build
    from sixth_lattices_tests import model
    D = load("m43_shift.json")
    p, r = D["parent"], next(r for r in D["daughters"] if r["content"] == 51)
    M0 = model("d4", p | {"y": np.array(p["y"]), "V": tuple(p["V"])})
    return build(M0.L, tuple(p["V"]), np.array(r["l"]), r["k"], M0.c, M0.w, np.array(r["Y"]))


def hidden(M):
    return [(i, n, s) for i, (n, s) in enumerate(M.al) if i not in (M.ic, M.iw)]


def index(P, s):
    """T of the listed components: a pair N + Nbar of SU(N), two doublets, one 8 of SO(8) count 1."""
    return float(((P @ np.linalg.pinv(s) @ s)**2).sum() / len(s)) / 2 if len(P) else 0.


def multiplets(M, i):
    """one row for each multiplet of the factor i: (highest-weight component)"""
    q = np.round(M.P @ M.al[i][1].T).astype(int)
    return np.flatnonzero((q >= 0).all(1) & (q != 0).any(1)), q


def matter():
    M = m56()
    A = M.P.sum(0)
    rest = lambda i: np.eye(M.P.shape[1]) - np.linalg.pinv(M.al[i][1]) @ M.al[i][1]        # noqa: E731
    print("massless chiral components", len(M.P), "; A.A", round(float(A @ A), 4))
    for i, n, s in [*hidden(M), (M.ic, "colour", M.c), (M.iw, "weak", M.w)]:
        T = index(M.P, s)
        c = 3 * {"colour": 3, "weak": 2}.get(n, COX.get(n))
        t = ((M.P @ np.linalg.pinv(s) @ s)**2).sum(1) / len(s)                             # index of every component
        a = (t[:, None] * (M.P @ rest(i))).sum(0)                                         # sum of 2T times charge
        k = float(a @ A / (A @ A))
        print(f"{n}:{i}", "level", round(2 / float(s[0] @ s[0]), 2), "T", round(T, 2), "b = 3C - T", round(c - T, 2), "; mixed anomaly / A =", round(k, 5), "residue", round(float(np.abs(a - k * A).max()), 9))
        if n in COX:
            hw, q = multiplets(M, i)
            tot = Counter()
            for f in hw:
                w = [f"{m}:{j} {tuple(int(x) for x in np.round(ss @ M.P[f]))}" for j, m, ss in hidden(M) if j != i and np.abs(ss @ M.P[f]).max() > .1]
                if any("-" in x for x in w) or round(M.P[f] @ M.w[0]) < 0:
                    continue                                                              # one line for each multiplet of the whole group
                tot[tuple(int(x) for x in q[f]), "weak doublet" if round(M.P[f] @ M.w[0]) else "-", round(float(M.P[f] @ M.Y), 3) + 0., f"class g^{round(M.K[f]) % 6}", *w] += 1
            for k, v in sorted(tot.items(), key=str):
                print("     ", v, "x", *k)


class All:
    """Even() with no parity"""

    def __new__(cls, M, whole):
        from sixth_susy_parity import Even
        return Even(M, np.zeros(len(M.P), bool), whole)


def unpaired(v, M, i, odd):
    """T left without mass by the best pairing of the fields charged under the factor i (as hidden_scale_groups.unpaired, whole charge kept)"""
    import networkx as nx
    s = M.al[i][1]
    F = np.flatnonzero(np.abs(M.P @ s.T).max(1) > .5)
    W, G = np.round(M.P[F] @ s.T).astype(int), nx.Graph()
    sm = np.vstack([M.c, M.w, M.Y[None]])
    G.add_nodes_from(range(len(F)))
    for a, b in itertools.combinations(range(len(F)), 2):
        if (W[a] == -W[b]).all() and odd[F[a]] == odd[F[b]] and np.abs(sm @ (M.P[F[a]] + M.P[F[b]])).max() < 1e-4 and v.ok(M.P[F[a]] + M.P[F[b]]):
            G.add_edge(a, b)
    m = nx.max_weight_matching(G, maxcardinality=True)
    left = [F[a] for a in set(range(len(F))) - {x for e in m for x in e}]
    return index(M.P[F], s), index(M.P[left], s) if left else 0.


def keep():
    from sixth_susy_parity import Even, pairs, parities
    M = m56()
    H = hidden(M)
    N, seen, no = M.at["N"], {}, np.zeros(len(M.P), bool)

    def look(o, K):
        names = [f"{n}:{i}" for i, n, _ in K]
        v = Even(M, o, names)
        if not len(v.p) or not v.solvable():
            return None
        v.prepare()
        on = np.array([i for k in v.i for i in v.kinds[k]])
        return v, tuple((f"{n}:{i}", round(3 * COX[n] - unpaired(v, M, i, o)[1], 1)) for i, n, _ in K), len(charges(M, on))
    print("no parity, every hidden set kept whole: best b of each group, extra U(1)s left on ordinary matter, visible pairs never massive")
    for r in range(1, len(H) + 1):
        for K in itertools.combinations(H, r):
            q = look(no, K)
            print("    ", [f"{n}:{i}" for i, n, _ in K], "no D = 0" if q is None else (q[1], q[2], float(sum(x[3] for x in pairs(q[0], no)))), flush=True)
    _, X, Z = parities(M)
    for z in Z:
        o = (X @ z % 2).astype(bool)
        if o[M.at["d"]].all() and o[M.at["~d"]].all():
            seen.setdefault((o[N].tobytes(), o[np.abs(M.P @ M.al[3][1].T).max(1) > .5].tobytes()), o)
    print("matter parities with the three extra d pairs odd, different on the neutral and SU(3) fields:", len(seen))
    for K in ([H[2]], [H[2], H[3]]):
        c, t = Counter(), 0
        for o in seen.values():
            q = look(o, K)
            c["no D = 0" if q is None else q[1:]] += 1
            if q and not q[2] and q[1][0][1] == 9 and t < 40:
                t += 1
                c["visible pairs never massive", float(sum(x[3] for x in pairs(q[0], o)))] += 1
        print("    ", [f"{n}:{i}" for i, n, _ in K], *c.items(), sep="\n         ", flush=True)


def relations(P):
    """integer basis of { n : sum n_i p_i = 0 }  (p in twelfths of 72ths, exact)"""
    from sympy import Matrix, ilcm
    A = np.round(72 * P).astype(int)
    A = A[:, np.abs(A).max(0) > 0]
    K = Matrix(A.T.tolist()).nullspace()
    if not K:
        return np.zeros((0, len(P)), int)
    B = np.array([[int(x * ilcm(*[y.q for y in v])) for x in v] for v in K], dtype=object)
    # saturate: all integer points of the rational span, by the Smith-like trick of two Hermite forms
    from sympy.matrices.normalforms import smith_normal_decomp
    from sympy.polys.domains import ZZ
    D, _, V = smith_normal_decomp(Matrix(B.tolist()), domain=ZZ)
    Vi = V.inv()
    B = np.array(Vi[:len(K), :].tolist()).astype(int)
    assert not (B @ A).any(), D
    return B


def cone(P):
    """a combination n >= 0, not zero, with sum n p = 0: only then can the fields alone make a term of W; returns the fields that can take part"""
    from scipy.optimize import linprog
    U = np.linalg.svd(P, full_matrices=False)
    U = U[2][U[1] > 1e-7]
    r = linprog(-np.ones(len(P)), A_eq=(P @ U.T).T, b_eq=np.zeros(len(U)), bounds=[(0, 1)] * len(P))
    assert r.status == 0
    return np.flatnonzero(r.x > 1e-9)


def octets(M):
    """per 8 of SO(8): (component with the highest weight, component with the opposite weight)"""
    i = next(i for i, n, _ in hidden(M) if n == "D4")
    hw, q = multiplets(M, i)
    out = []
    for f in hw:
        x = M.P[f] - np.linalg.pinv(M.al[i][1]) @ M.al[i][1] @ M.P[f] * 2                 # weight reversed, the rest kept
        j = np.flatnonzero((np.abs(M.P - x).max(1) < 1e-5) & (np.abs(M.k - M.k[f]).max(1) < 1e-5) & (np.abs(M.h - M.h[f]).max(1) < 1e-5))
        assert len(j) == 1
        out.append((int(f), int(j[0])))
    return out


G0 = (4 * np.pi / 25)**.5


def sizes(X, g=G0):
    """|v| in units of the generic mass scale 1.94e17 g GeV (convention of guarded_build_sets.spectrum); a mass is g x product, in units of 1.94e17 g GeV"""
    return {f: .317 * g * x**.5 for f, x in X.items()}


def sets():
    from guarded_build_sets import Fields
    from sixth_shifts_rclass import BETA
    from sixth_susy_parity import parities
    M = m56()
    F8, X = octets(M), parities(M)[1]
    rho = np.round(M.k @ BETA + M.h[:, 1]).astype(int)
    A = M.P.sum(0)
    q8 = sum(M.P[f] + M.P[j] for f, j in F8)
    print("octets", F8, "classes", [int(M.K[f]) for f, _ in F8], "; sum of the charges of the pairs of the three octets / A =", round(float(q8 @ A / (A @ A)), 5), "residue", float(np.abs(q8 - A * (q8 @ A) / (A @ A)).max()))
    for n, q in enumerate(q for q in load("core_forces_51.json")["sets"] if q["deg"] == 4 and q["X"]):
        on = sorted(map(int, q["X"]))
        o = (X @ np.array(q["z"]) % 2).astype(bool)
        S = Fields(M, o)
        Xs = {f: q["X"][str(f)] for f in on}
        R, w = relations(M.P[on]), cone(M.P[on])
        ch = (R @ rho[on]) % 3
        # congruences that any term made of the values alone obeys, on the whole lattice of neutral products (exact, all orders): whole H, and charge 1 under the order-3 symmetry
        H = np.round(6 * R @ M.h[on]).astype(int)
        c = np.stack(np.meshgrid(*[np.arange(18)] * len(R), indexing="ij"), -1).reshape(-1, len(R)) if len(R) < 5 else np.zeros((0, len(R)), int)
        may = bool((((c @ H) % 6 == 0).all(1) & ((c @ R @ rho[on]) % 3 == 1)).any()) if len(R) < 5 else None
        low = largest(S, (), [on[i] for i in w], sizes(Xs), top=24, limit=300) if len(w) else None
        print("set", n, "values", len(on), "free", q["free"], "; fields that can stand in a term made of the values alone", len(w), "; congruences allow one", may, "; largest one up to 24 fields: size, fields", (float(f"{low[0]:.1e}"), low[1]) if low else low, "; order-3 R symmetry whole:", not ch.any(), flush=True)


def largest(S, F, on, sz, top=30, limit=60):
    """largest term (product of sizes, monomial) in front of F, integer programme with the exact rule of m33_orders.least; None: no term up to top values"""
    from m33_orders import PLANE, R
    from scipy.optimize import Bounds, LinearConstraint, milp
    w, X = S.w, S.X / 72
    v, B = X[list(F)].sum(0), X[on]
    U = np.linalg.svd(X[:, :w], full_matrices=False)
    U = U[2][U[1] > 1e-6]
    r = np.concatenate([R[p] for p in PLANE])
    pl, o = np.zeros((3, len(r))), 0
    for a, p in enumerate(PLANE):
        pl[a, o:o + len(p)] = -1
        o += len(p)
    A = np.vstack([np.c_[U @ B[:, :w].T, np.zeros((len(U), len(r)))], np.c_[B[:, w:w + 8].T, r.T], np.c_[B[:, w + 8:].T, pl]])
    b = np.r_[-U @ v[:w], -v[w:w + 8], 1 - v[w + 8:]]
    c = np.r_[[-np.log(sz[f]) for f in on], np.zeros(len(r))]
    n = np.r_[np.ones(len(on)), np.zeros(len(r))]
    z = milp(c, constraints=[LinearConstraint(A, b - 1e-5, b + 1e-5), LinearConstraint(n[None], max(0, 3 - len(F)), top)], integrality=np.ones(len(c)), bounds=Bounds(0, top), options={"time_limit": limit})
    if z.x is None:
        return None if z.status == 2 else "time"
    k = np.round(z.x[:len(on)]).astype(int)
    return float(np.exp(-c[:len(on)] @ k)), {on[i]: int(m) for i, m in enumerate(k) if m}


def in_cone(P, q):
    from scipy.optimize import linprog
    U = np.linalg.svd(np.vstack([P, q]), full_matrices=False)
    U = U[2][U[1] > 1e-7]
    return linprog(np.zeros(len(P)), A_eq=(P @ U.T).T, b_eq=-U @ q).status == 0


def octet():
    from guarded_build_sets import Fields
    from m33_orders import least
    from sixth_susy_parity import parities
    M = m56()
    F8, X = octets(M), parities(M)[1]
    s8 = M.al[next(i for i, n, _ in hidden(M) if n == "D4")][1]
    N = [int(i) for i in M.at["N"] if np.abs(s8 @ M.P[i]).max() < 1e-6]
    Q = [q for q in load("core_forces_51.json")["sets"] if q["deg"] == 4 and q["X"]]
    pick = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]
    for tag, o in [("no parity", np.zeros(len(M.P), bool)), *[(f"parity of set {n}", (X @ np.array(q["z"]) % 2).astype(bool)) for n, q in enumerate(Q[:1])]]:
        on = [i for i in N if not o[i]]
        print(tag, "singlets of SO(8) that may be on", len(on), "; least number of values in M_ab:", {p: least(Fields(M, o), (F8[p[0]][0], F8[p[1]][1]), on, top=12, limit=120) for p in pick}, flush=True)
    for n, q in enumerate(Q):
        o, on = (X @ np.array(q["z"]) % 2).astype(bool), sorted(map(int, q["X"]))
        S, sz = Fields(M, o), sizes({f: q["X"][str(f)] for f in on})
        never = [p for p in pick if not in_cone(M.P[on], M.P[F8[p[0]][0]] + M.P[F8[p[1]][1]])]
        t = {p: largest(S, (F8[p[0]][0], F8[p[1]][1]), on, sz) for p in pick if p not in never}
        # mass / M_s:  g x product x 1.94e17 g GeV over 5.27e17 g GeV
        m = {p: G0 * v[0] * 1.94 / 5.27 for p, v in t.items() if v and v != "time"}
        g = lambda a, b: m.get((min(a, b), max(a, b)), 0.)                                 # noqa: E731, B023
        det = max(abs(g(0, 0) * g(1, 1) * g(2, 2)), g(0, 0) * g(1, 2)**2, g(1, 1) * g(0, 2)**2, g(2, 2) * g(0, 1)**2, 2 * g(0, 1) * g(1, 2) * g(0, 2))
        rank = 3 if det else 2 * any(g(a, b) for a, b in pick[3:]) or sum(bool(g(a, a)) for a in range(3))
        print("set", n, "never, at any order:", never, "; values in the largest term and mass / M_s:", {p: (sum(v[1].values()), float(f"{m[p]:.1e}")) if p in m else v for p, v in t.items()}, "; octets with a mass", rank, "; P =", f"{det**(1 / 6):.1e}" if det else "-", flush=True)


def m32(x, C, P=1., fixed=True):
    """gravitino mass in GeV of W = P C0 (C/2) exp(-2 pi x / C): at the minimum that a constant makes (fixed), or on the slope without it"""
    from hidden_condense_min import single
    return P * single(x, 1, C)[1] / (1 if fixed else 4 * np.pi * x / C)


def scale():
    from hidden_condense_min import single
    print("group left, C;  x = 1/alpha;  gravitino on the slope (no constant), gravitino at the minimum made by a constant, |W0| in M_P^3, all for P = 1")
    for g, C in (("SO(8), three heavy octets", 6), ("SO(7)", 5), ("SO(6)", 4), ("SO(5), or SU(3)", 3), ("SU(2)", 2)):
        for x in (10, 15, 20, 25, 30):
            print("    ", g, C, x, f"{m32(x, C, fixed=False):.1e}", f"{m32(x, C):.1e}", f"{abs(single(x, 1, C)[0]):.1e}")
    for m in (3e3, 1e6, 1e9, 1e10):
        from scipy.optimize import brentq
        f = lambda P, k: round(brentq(lambda x: np.log(m32(x, 6, P, k) / m), 1, 80), 1)                    # noqa: E731, B023
        print("SO(8): x that gives a gravitino of", f"{m:.0e} GeV: slope, minimum; P = 1:", f(1., False), f(1., True), "; P = 0.01:", f(.01, False), f(.01, True), "; P = 1e-4:", f(1e-4, False), f(1e-4, True))


def race():
    """slow SO(8) with three octets of mass m (all equal, string units), fast group C1.  Balance: P2 / P1 = needed(x).  P2 = m^(1/2).  Octet pair value |8 8| = condensate / m = exp(-2 pi x / 6) / m^(1/2) (string units, order one)"""
    from dilaton_target import needed
    for C1 in (3, 2):
        for x in (6, 10, 15, 20, 25, 30):
            n = needed(x, (C1, 1), (6, 1))
            print("fast group C", C1, "x", x, f": P2/P1 needed {n:.1e}; with P1 = 1 common octet mass {n**2:.1e} M_s against the strong scale {np.exp(-2 * np.pi * x / 18) * n**(1 / 3):.1e}; octet value {np.exp(-np.pi * x / 3) / n:.2g} M_s^2;"
                  f" least P2 with the octets above the strong scale {np.exp(-np.pi * x / 15):.1e}")


def joint(slack=.5):
    """necessary condition only: one loop, no thresholds, every extra pair free between m_S and the string scale, error at most 0.5 in every 1/alpha"""
    import forces_filter_rule as Q
    from sixth_susy_parity import species
    M, bare = m56(), Q.bare
    c = {(a, y): min(len(I), len(J)) - ((a, y) == ("(1,2)", 3.)) for a, y, I, J in species(M)}
    P = M.P[(np.abs(M.P @ M.c.T) < .1).all(1) & (np.abs(M.P @ M.Y) < 1e-3)]
    c["(1,2)", 0.] = int((np.round(P @ M.w[0]) == 1).sum()) / 2
    c = {k: v for k, v in c.items() if v}
    V, n = [Q.index(*q) for q in c], list(c.values())
    print("extra pairs", {f"{a} {y:g}": v for (a, y), v in c.items()})
    xs = np.arange(6, 40.1, .5)
    for tag, light in (("every superpartner at m_S", 0), ("gauginos and higgsinos at 3 TeV, scalars at m_S", 3e3)):
        Q.bare = lambda x, ms, light=light: bare(x, ms) - (np.log(ms / light) / 2 / np.pi * np.array([2 / 3, 2, 2]) if light else 0)
        ok = lambda x, ms: bool(Q.feasible(V, n, 2 * M.Y @ M.Y, ms, slack, np.array([x]))[0, 0])                       # noqa: E731
        print(tag)
        print("    m_S: range of x where the forces can meet", {f"{ms:.0e}": (f"{min(a):g} to {max(a):g}" if (a := [x for x in xs if ok(x, ms)]) else None) for ms in (3e3, 1e5, 1e7, 1e8, 1e9, 1e10, 1e11, 1e12)}, flush=True)
        for C, P_, r in itertools.product((6, 5, 3), (1., 4e-3, 3e-4), (.01, 1., 100.)):
            if C < 6 and P_ < 1:
                continue
            for fix in (False, True):
                g = [(x, r * m32(x, C, P_, fix)) for x in xs]
                a = [(x, m) for x, m in g if 3e3 <= m <= 1e14 and ok(x, m)]
                print("    C", C, "P", P_, "m_S / gravitino", r, "minimum" if fix else "slope", f"x {a[0][0]:g} to {a[-1][0]:g}, m_S {a[0][1]:.0e} to {a[-1][1]:.0e}" if a else "never", flush=True)
    Q.bare = bare


# (C, P) of the condensate in each set, from `octet`: two sets keep one octet without mass (C = 5, value of that octet taken as one string unit)
OCTET = [(6, 4.4e-3), (6, 4.4e-3), (6, 3.7e-3), (6, 3.7e-3), (6, 4.3e-3), (5, 2.8e-4**.4), (6, 3.3e-3), (6, 4.4e-3), (6, 4.5e-4), (6, 3.7e-3), (5, 2.5e-4**.4), (6, 3.3e-4)]


def together():
    import guarded_build_window as GW
    from sixth_susy_parity import parities
    M = m56()
    X, old = parities(M)[1], GW.bare
    kY = float(2 * M.Y @ M.Y)
    xs = np.arange(12, 28.1, .5)
    for n, q in enumerate(q for q in load("core_forces_51.json")["sets"] if q["deg"] == 4 and q["X"]):
        o, on = (X @ np.array(q["z"]) % 2).astype(bool), sorted(map(int, q["X"]))
        N = GW.order_list(M, o, on, light=GW.partner(M, int(next(iter(q["tops"])))), top_=4)
        C, P = OCTET[n]
        for fix in (False, True):
            r = {}
            for tag, light in (("gauginos 3 TeV", lambda m: 3e3), ("gauginos at a hundredth of m_S", lambda m: m / 100), ("one mass", lambda m: m)):
                GW.bare = lambda x, ms, light=light: old(x, ms) - np.log(ms / light(ms)) / 2 / np.pi * np.array([2 / 3, 2, 2])
                b = min((*GW.window(N, kY, m, grid=[x]), float(f"{m:.1e}")) for x in xs if 3e3 < (m := m32(x, C, P, fix)) < 1e13)
                r[tag] = f"miss {b[0]} at x {b[1]:g}, m_S {b[2]:.0e}"
            GW.bare = old
            print("set", n, "C", C, "P", f"{P:.1e}", "minimum" if fix else "slope", r, flush=True)


def flat():
    """V = e^K (K^SS |D W|^2 - 3 |W|^2), K = -ln(S + S*) at S = r/2 real part; w0, w1, w2, w3 = W and its derivatives there"""
    import sympy as sp
    s, t = sp.symbols("s t")                                                                # S and S* as independent variables
    r = sp.symbols("r", positive=True)
    w, u = sp.symbols("w0:4"), sp.symbols("u0:4")                                          # W at r/2 and its conjugate
    f = lambda a, z: sum(a[k] * (z - r / 2)**k / sp.factorial(k) for k in range(4))        # noqa: E731
    W, U = f(w, s), f(u, t)
    V = ((s + t) * sp.diff(W, s) - W) * ((s + t) * sp.diff(U, t) - U) / (s + t) - 3 * W * U / (s + t)
    at = lambda z: sp.simplify(z.subs({s: r / 2, t: r / 2}))                               # noqa: E731
    v0, v1, v2, v11 = at(V), at(sp.diff(V, s)), at(sp.diff(V, t)), at(sp.diff(V, s, t))
    # V = 0:  |r w1 - w0|^2 = 3 |w0|^2 ;  put r w1 - w0 = F, conjugate G, F G = 3 w0 u0
    F = sp.symbols("F")
    sub = {w[1]: (F + w[0]) / r, u[1]: (3 * w[0] * u[0] / F + u[0]) / r}
    assert sp.simplify(v0.subs(sub)) == 0
    a = sp.solve(sp.simplify(v1.subs(sub)), w[2])[0]
    b = sp.solve(sp.simplify(v2.subs(sub)), u[2])[0]
    m = sp.simplify(v11.subs(sub).subs({w[2]: a, u[2]: b}) * r**2 / (w[0] * u[0] / r))      # canonical mean mass^2 over m_3/2^2 = |W|^2 / r
    print("at V = 0, V' = 0: mean of the two masses squared of S / gravitino mass squared =", m)


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])

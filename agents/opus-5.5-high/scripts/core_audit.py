# ruff: noqa: E501, E741
r"""CORE-57: audit of the third step of the law, 4 = 2 + (8 - 6)  (report core-audit.md, R11820 to R11839)

  hands      hand of the antiparticle in D = 4, 6, 8, 10 from the weights of Spin(D - 2); phases of a half turn in three planes
  still      still directions of groups of right operations that keep one supercharge of each kind (automorphisms of the octonions)
  eight      D = 8: the part of the anomaly of quark doublets that one B field cannot cancel
  force      anomalies of an extra force X, equal or different for the three families
  strings    classes 2, 6, 29 and 30 (one line, daughters of M50, no supersymmetry): three families; forces left with every neutral field on, and with D = 0
  second     the same strings by the second route of core_m53.py (whole numbers, vacuum phases fixed by the anomalies)
  m50, m50F  M50 without lines, four weak forces joined: a zero of D for the whole group; the same with F = 0 for a cubic W (random allowed coefficients); forces left there
The lines and the readings are in data/core_audit.json (written once from core_m50.json with `core_m53.left_over`).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python core_audit.py all
"""
import itertools
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np

NOISE = float(sys.argv[2]) if len(sys.argv) > 2 else .3
DATA = Path(__file__).parent.parent / "data" / "core_audit.json"


def hands():
    print("== hands")
    for D in (4, 6, 8, 10):
        n = (D - 2) // 2
        s = {h: {x for x in itertools.product((1, -1), repeat=n) if np.prod(x) == h} for h in (1, -1)}
        print("D", D, ": the antiparticle has the", "same" if {tuple(-i for i in x) for x in s[1]} == s[1] else "other", "hand")
    for name, v in (("half turn", (1 / 2, 1 / 2, 1 / 2)), ("third", (1 / 3, 1 / 3, -2 / 3)), ("sixths", (1 / 6, 1 / 6, -1 / 3)), ("one plane still", (1 / 2, -1 / 2, 0))):
        ph = {h: sorted(round(float(np.dot(x, v) / 2 % 1), 4) for x in itertools.product((1, -1), repeat=3) if np.prod(x) == h) for h in (1, -1)}
        print(name, v, "phases of the four states of each hand", ph, "; hands differ:", ph[1] != ph[-1], "; keeps a supercharge:", 0 in ph[1] or 0 in ph[-1])


def still():
    print("== still: dimension of what a group of automorphisms of the octonions leaves still")
    lines = [((i, (i + 1) % 7, (i + 3) % 7)) for i in range(7)]            # e_i e_(i+1) = e_(i+3)
    c = np.zeros((8, 8, 8))
    c[0] = np.eye(8)
    for i in range(8):
        c[i, 0, i] = 1
    for i in range(7):
        c[i + 1, i + 1, 0] = -1
    for l in lines:
        for a, b, d in (l, l[1:] + l[:1], l[2:] + l[:2]):
            c[a + 1, b + 1, d + 1], c[b + 1, a + 1, d + 1] = 1, -1

    def auto(g):
        return np.abs(np.einsum("ai,bj,ijk->abk", g, g, c) - np.einsum("abj,jk->abk", c, g)).max() < 1e-12
    signs = [np.diag((1, *s)).astype(float) for s in itertools.product((1, -1), repeat=7) if s != (1,) * 7]
    signs = [g for g in signs if auto(g)]
    seven, three = np.zeros((8, 8)), np.zeros((8, 8))
    seven[0, 0] = three[0, 0] = 1
    for i in range(7):
        seven[i + 1, (i + 1) % 7 + 1] = 1
        three[i + 1, 2 * i % 7 + 1] = 1
    assert len(signs) == 7 and auto(seven) and auto(three)

    def fixed(G):
        return 8 - np.linalg.matrix_rank(np.vstack([g - np.eye(8) for g in G]))
    a, b = signs[:2]
    d = next(g for g in signs[2:] if not np.allclose(g, a @ b))
    for nm, G in (("nothing", [np.eye(8)]), ("one half turn", [a]), ("two commuting half turns", [a, b]), ("three commuting half turns", [a, b, d]), ("one turn of order 7", [seven]), ("one turn of order 3", [three]), ("order 7 and order 3, not commuting", [seven, three]), ("half turns and order 7, not commuting", [a, b, d, seven])):
        k = fixed(G)
        print(f"  {nm}: {k} still, D = {k + 2}")
        assert k in (1, 2, 4, 8)


def eight():
    import sympy as s
    print("== eight: degree five of the net matter N (3,2) + 2N (3bar,1), any number of colourless fields")
    a, b, w = s.symbols("a b w")
    col = (a, b, -a - b)

    def ch(L):
        return s.expand(sum(x**5 for x in L) / s.factorial(5))
    q = ch([x + y for x in col for y in (w, -w)]) + 2 * ch([-x for x in col])
    c2, c3, w2 = sum(x**2 for x in col), sum(x**3 for x in col), 2 * w**2
    print("  minus N tr C^3 tr W^2 / 12 =", s.simplify(q - c3 * w2 / 12))
    # one B field: (k3 c2 + k2 w2 + ...) * X6; X6 must contain c3 / 12 k2, and then k3 c2 c3 is left over
    print("  tr C^5 - 5/6 tr C^2 tr C^3 =", s.simplify(sum(x**5 for x in col) - s.Rational(5, 6) * c2 * c3), ": the term k3 tr C^2 tr C^3 would need net colour, and there is none")


def force():
    import sympy as s
    print("== force: X on three families, one pair of Higgs doublets, masses of u, d, e allowed; hypercharge removed so that the Higgs is neutral")
    q, l = s.symbols("q1:4"), s.symbols("l1:4")
    F = [(6, x, s.Rational(1, 6), 3, 1) for x in q] + [(3, -x, s.Rational(-2, 3), 0, 1) for x in q] + [(3, -x, s.Rational(1, 3), 0, 1) for x in q] + [(2, x, s.Rational(-1, 2), 1, 0) for x in l] + [(1, -x, 1, 0, 0) for x in l]
    A = {"weak weak X": sum(n * x for _, x, _, n, _ in F), "Y Y X": sum(n * y * y * x for n, x, y, *_ in F), "Y X X": sum(n * y * x * x for n, x, y, *_ in F), "X": sum(n * x for n, x, *_ in F), "X X X": sum(n * x**3 for n, x, *_ in F)}
    for k, v in A.items():
        print("  ", k, "=", s.factor(v))
    for nm, sub in (("equal: X = B - L", {**dict.fromkeys(q, s.Rational(1, 3)), **dict.fromkeys(l, -1)}), ("L_mu - L_tau", {**dict.fromkeys(q, 0), l[0]: 0, l[1]: 1, l[2]: -1}), ("B - 3 L_tau", {**dict.fromkeys(q, s.Rational(1, 3)), l[0]: 0, l[1]: 0, l[2]: -3}), ("B alone", {**dict.fromkeys(q, s.Rational(1, 3)), **dict.fromkeys(l, 0)})):
        print("  ", nm, {k: v.subs(sub) for k, v in A.items()})


def load():
    import core_m50 as M
    for n, r in json.load(open(DATA))["classes"].items():
        A = np.array(r["3A"])
        yield M, int(n), A, [tuple(np.array(x) / 6 for x in f) for f in r["6 frame"]]


def can_be_on(P, anom=None):
    """weights that can be on together with D = 0 for the commuting forces (linear programme; an upper bound for D = 0 of the whole group).  anom: also allow this multiple >= 0 of the anomalous direction"""
    from scipy.optimize import linprog
    n = len(P)
    b = np.zeros(16) if anom is None else anom
    z = linprog(np.r_[np.zeros(n + 1), -np.ones(n)], A_eq=np.c_[P.T, -b, np.zeros((16, n))], b_eq=np.zeros(16), A_ub=np.c_[-np.eye(n), np.zeros(n), np.eye(n)], b_ub=np.zeros(n), bounds=[(0, None)] * n + [(0, 0 if anom is None else None)] + [(0, 1)] * n)
    assert z.status == 0
    return z.x[n + 1:] > .5


def strings():
    print("== strings")
    import core_m53 as T
    for M, n, A, frames in load():
        vec, fer, sca = M.split(M.spectrum([A / 3]))
        f = M.floors(M.shifts_of([A / 3]))
        an = np.array([m for *_, m in fer]) @ np.array([p for _, _, p, _ in fer])
        print("class", n, M.names(vec), "; force bosons", len(vec) + 16, "; Weyl fermions", sum(m for *_, m in fer), "; gravitini", sum(m for k, r, p, m in fer if np.abs(p).max() < 1e-9 and k == 0), "; lowest left energy of the turned classes", round(min(f.values()), 6) + 0., "; least P^2 of a winding tachyon (small torus only)", M.tachyon_norm([A / 3]), "; anomaly", f"{M.anomaly(fer)[0]:.0e}")
        for fr in frames:
            tab = M.table(sca, *fr)
            print("  reading: k_Y", round(2 * float(fr[3] @ fr[3]), 4), "; net families", M.families(fer, *fr)[0], "; Higgs doublets", (tab[0, 0, 1, 3.] + tab[0, 0, 1, -3.]) // 2)
            N = [(k, r, p, m) for k, r, p, m in sca if np.abs(np.array(fr) @ p).max() < 1e-6 and r[1:].sum() > 0]    # chiral orientation of the parent; all even under the sign
            assert all(k % 2 == 0 for k, *_ in N)
            P = np.array([p for _, _, p, _ in N])
            for nm, s in (("every neutral field on", None), ("D = 0", np.zeros(16)), ("D = 0 up to the anomalous force, sign +", an), ("the same, sign -", -an)):
                on = np.ones(len(N), bool) if s is None else can_be_on(P, s if s.any() else None)
                L = [N[i] for i in np.flatnonzero(on)]
                x = T.left_over(vec, fer, L + [(-k % 6, -r, -p, m) for k, r, p, m in L], *fr)
                print(f"     {nm}: {len(L)} of {len(N)} fields; commuting forces left besides ours {x[1]}, on {x[2] or 'nothing known'}{'; one of them anomalous' if x[4] else ''}")


def m50(kind="D"):
    """M50 without lines, one colour and four weak forces joined (reading of core_diag.json): zero of D for the whole group, and of dW for a cubic W when kind = "F", all neutral fields; forces left there and whether they act on the net matter"""
    import core_diag as Q
    k = next(x for x in json.load(open(DATA.parent / "core_diag.json")) if x["string"][0] == "M50")
    F, col, weak, y = Q.Fields([]), np.array(k["colour"]), np.array(k["weak"]), np.array(k["6Y"]) / 6
    chi = {}
    for q, mod in F.sca.items():
        r = np.array(q[1])
        if ((r + 3)**2).sum() == (r**2).sum():                                # chiral orientation
            V = F.space(F.diag(col, weak, y, mod), mod)
            if len(V):
                chi[q] = V
    keys = list(chi)
    off = np.cumsum([0] + [len(chi[q]) for q in keys])
    sl, dim = [slice(a, b) for a, b in itertools.pairwise(off)], off[-1]
    pos = [r for r in F.roots if next(c for c in r if abs(c) > 1e-6) > 0]

    def comp(mod):
        """the 84 generators of the compact group"""
        o = []
        for r in pos:
            e = F.E(r, mod)
            o += [e + e.T, 1j * (e - e.T)]
        return np.array(o + [np.diag(mod[1] @ h) for h in np.eye(16)], complex)
    full = [np.einsum("aij,kj->aik", comp(F.sca[q]), chi[q]) for q in keys]
    G = np.zeros((84, dim, dim), complex)
    for q, t, A in zip(keys, sl, full, strict=True):
        G[:, t, t] = np.einsum("li,aik->alk", chi[q], A)
    G = G[np.abs(G).max((1, 2)) > 1e-9]
    print("== m50", kind, ": neutral complex fields", dim, "by sector", dict(Counter(k for q, t in zip(keys, sl, strict=True) for k in [q[0]] * (t.stop - t.start))))
    W = cubic(F, keys, chi, sl, dim) if kind == "F" else None

    def ev(x):
        v = x[:dim] + 1j * x[dim:]
        g = np.einsum("aij,j->ai", G, v)                                      # G hermitian: D = v* G v, dD = 2 Re (Gv)* dv
        f, J = [(g @ v.conj()).real], [2 * np.c_[g.real, g.imag]]
        if W is not None:
            w = W @ v
            f += [(3 * w @ v).real, (3 * w @ v).imag]
            d = np.c_[6 * w, 6j * w]
            J += [d.real, d.imag]
        return np.concatenate([*f, [x @ x - dim / 8] if W is None else []]), np.concatenate([*J, 2 * x[None] if W is None else np.zeros((0, 2 * dim))])
    def solve(x, use):
        """damped Newton steps on the variables `use`"""
        mu, (f, J) = 1., ev(x)
        for _ in range(400):
            h = J[:, use].T @ J[:, use]
            z = x.copy()
            z[use] += np.linalg.solve(h + mu * np.eye(len(h)), -J[:, use].T @ f)
            f2, J2 = ev(z)
            if f2 @ f2 < f @ f:
                x, f, J, mu = z, f2, J2, max(mu / 5, 1e-14)
            else:
                mu *= 4
            if f @ f < 1e-27 or mu > 1e8:
                break
        return x, f
    for seed in range(3):
        x, use = np.random.default_rng(seed).normal(size=2 * dim) / 4, np.arange(2 * dim)
        if W is not None:
            x, use = start(keys, chi, sl, dim, F, W, x)
        x, f = solve(x, use)
        if W is not None:                                                    # then every field free, from a point nearby
            x, f = solve(x + NOISE * np.random.default_rng(50 + seed).normal(size=2 * dim), np.arange(2 * dim))
        v = x[:dim] + 1j * x[dim:]
        B = np.concatenate([A @ v[t] for A, t in zip(full, sl, strict=True)], 1)
        w, u = np.linalg.eigh((B @ B.conj().T).real)                         # masses^2 of the force bosons
        L = u[:, w < 1e-9].T
        print(f"   start {seed}: violation {f @ f:.0e}; forces left {len(L)} of 84; next mass^2 {w[len(L)]:.3f}; size by sector", {s: round(sum(float((np.abs(v[t])**2).sum()) for q, t in zip(keys, sl, strict=True) if q[0] == s), 2) for s in (0, 2)})
        if f @ f < 1e-24:
            touch(F, L, comp, col[0], weak.sum(0), y, k["sign"], len(pos))


def start(keys, chi, sl, dim, F, W, x):
    """zero of dW by hand.  At each of the 27 fixed points the neutral fields are one field a (charge -2 under the only force X that the unturned fields do not feel) and a 2 x 2 block b (charge +1),
    W = sum of L(f, g, h) a_f det(b_g, b_h).  dW = 0 when b_g = n_g B with det B = 0 and M(a) n = 0, M(a)_gh = L(f, g, h) a_f: one condition on the 27 a.  Unturned fields: only those of the first plane, which have no cubic term by themselves."""
    tw = [i for i, q in enumerate(keys) if q[0]]
    un = next(i for i, q in enumerate(keys) if not q[0])
    a, b = [], []
    for i in tw:
        assert np.abs(np.abs(chi[keys[i]]).max(1) - 1).max() < 1e-9    # each neutral field here is a single weight
        p = np.array([F.sca[keys[i]][1][np.abs(r).argmax()] for r in chi[keys[i]]])
        n = np.round(12 * p).astype(int)
        a.append(sl[i].start + int(np.flatnonzero((n[:, 6] == -6) & (n[:, 14] == -6))[0]))
        b.append([sl[i].start + int(np.flatnonzero((n[:, 6] == u) & (n[:, 14] == v))[0]) for u, v in ((6, 6), (0, 0), (6, 0), (0, 6))])
    a, b = np.array(a), np.array(b)
    z = x[a] + 1j * x[a + dim]
    M = np.einsum("f,fgh->gh", z, W[np.ix_(a, b[:, 0], b[:, 1])])           # b_g along (6, 6), equation of the field (0, 0) at h
    one = W[a[0]][np.ix_(b[:, 0], b[:, 1])]                                  # change the first a until the determinant is zero
    t = np.linalg.eigvals(np.linalg.solve(one, M))
    z[0] -= t[np.abs(t).argmin()]
    n = np.linalg.svd(np.einsum("f,fgh->hg", z, W[np.ix_(a, b[:, 0], b[:, 1])]))[2][-1].conj()
    z, n = z / np.linalg.norm(z) * 2, n * 2 * 2**.5
    v = np.zeros(dim, complex)
    v[a], v[b[:, 0]] = z, n
    v[sl[un]] = (x[:dim] + 1j * x[dim:])[sl[un]] * 3
    print("   by hand: largest |dW|", f"{np.abs(3 * (W @ v) @ v).max():.0e}")
    k = np.arange(sl[un].start, sl[un].stop)
    return np.r_[v.real, v.imag], np.r_[k, k + dim]


def cubic(F, keys, chi, sl, dim):
    """cubic W with random coefficients that respect the gauge symmetry, the planes and the fixed points (as in core_diag.flat)"""
    rng, lam, W = np.random.default_rng(100), {}, np.zeros((dim,) * 3, complex)
    eq, dif = rng.normal(size=3), rng.normal(size=3)
    for i, j, l in itertools.combinations_with_replacement(range(len(keys)), 3):
        a, b, c = keys[i], keys[j], keys[l]
        if (a[0] + b[0] + c[0]) % 6 or any(x + z + w != -6 for x, z, w in zip(a[1][1:], b[1][1:], c[1][1:], strict=True)):
            continue
        f = [x[2] for x in (a, b, c) if x[2] is not None]
        if len(f) == 3 and any(sum(t) % 3 for t in zip(*f, strict=True)):
            continue
        z = np.prod([eq[t] if f[0][t] == f[1][t] else dif[t] for t in range(3)]) if len(f) == 3 else 1.
        (Ba, Pa, ca), (Bb, Pb, cb), (Bc, Pc, _) = F.sca[a], F.sca[b], F.sca[c]
        hit = np.abs(Pa[:, None, None] + Pb[None, :, None] + Pc[None, None]).max(3) < 1e-6
        if not hit.any():
            continue
        de = np.round((Bc + Ba + Bb) @ F.inv).astype(int)[None]
        T = F.eps(ca, cb) * np.exp(1j * np.pi * ((cb @ F.S16) @ Ba))[None] * F.eps((ca[:, None] + cb[None]).reshape(-1, 16), de).reshape(len(ca), len(cb))
        t = np.einsum("ab,abc,ia,jb,lc->ijl", T, hit.astype(float), chi[a], chi[b], chi[c]) * z
        if np.abs(t).max() < 1e-9:
            continue
        t = t * lam.setdefault((a[:2], b[:2], c[:2]), rng.normal())
        for p in set(itertools.permutations(range(3))):
            ix = [(i, j, l)[x] for x in p]
            W[sl[ix[0]], sl[ix[1]], sl[ix[2]]] += np.transpose(t, p) / 6
    return W


def touch(F, L, comp, c, t, y, sign, npos):
    """does the part of L that commutes with our commuting charges act on the net copies of the known matter?"""
    H = np.array([*c, t, y])
    big = [comp(m) for m in list(F.fer.values()) if len(m[1]) > 8][:3]
    P = [m[1] for m in F.fer.values() if len(m[1]) > 8][:3]
    R = np.zeros((len(L), len(L)))
    for g, p in zip(big, P, strict=True):
        X = np.einsum("la,aij->lij", L, g)
        for h in H:
            q = p @ h
            Z = ((q[:, None] - q[None]) * X).reshape(len(L), -1)
            R += (Z @ Z.conj().T).real
    w, u = np.linalg.eigh(R)
    C = u[:, w < 1e-8].T @ L
    M = np.c_[np.zeros((4, 2 * npos)), H]                                     # orthogonal to ours: along the commuting part only
    C = np.linalg.svd(M @ C.T)[2][4:] @ C
    print("      besides ours, commuting with our charges:", len(C), "generators", end="")
    if not len(C):
        print()
        return
    x, out = np.random.default_rng(5).normal(size=len(C)) @ C, {}
    for nm, a in {"Q": (0, 1, 1, 1), "u": (1, 0, 0, -4), "d": (1, 0, 0, 2), "L": (0, 0, 1, -3), "e": (0, 0, 0, 6)}.items():
        a, net = np.array(a if sign == 1 else (a[1], a[0], a[2], -a[3])), Counter()
        for m in F.fer.values():
            lab = np.round(np.c_[m[1] @ H[:3].T, 6 * m[1] @ y]).astype(int)
            for s in (1, -1):
                i = np.flatnonzero((lab == s * a).all(1))
                if len(i):
                    for z in np.linalg.eigvalsh(np.einsum("a,aij->ij", x, comp(m))[np.ix_(i, i)]):
                        net[round(s * float(z), 3) + 0.] += s
        out[nm] = {z: n for z, n in net.items() if n}
    print("; a random one on the net copies:", out)


def m50F():
    m50("F")


def second():
    print("== second route: two separate operations, whole numbers, vacuum phases left free and fixed by the anomalies")
    import core_m53 as T
    for M, n, A, _ in load():
        T.A1, T.A2 = np.round(4 * A.ravel()).astype(int), np.zeros(16, int)
        assert np.allclose(T.V6 / 12, M.V.ravel())
        T.CACHE.clear()
        U, W, good = T.fix(False)
        vec, fer, sca = M.split(M.spectrum([A / 3]))
        one = Counter()
        for k, _r, p, m in fer:
            one[k, tuple(np.round(12 * p).astype(int))] += m
        best = []
        for a, es in good:
            e = dict(zip(itertools.product(range(3), repeat=2), es, strict=True))
            L = U[0, 0, 0, 0] + U[(3, *a)]
            for (k, f, x), S in W.items():
                if k in (1, 5) or x == e[f]:
                    L = L + S
            two = Counter()
            for x in L:
                if not x[2] and x[3][0] > 0:
                    two[x[0], tuple(map(int, x[4]))] += T.mult(x)
            best.append((sum(two.values()), sum(min(one[k], two[k]) for k in one)))
        print("class", n, ": solutions without anomaly", len(good), "; first program", sum(one.values()), "fermions; (second program, found by both):", sorted(set(best)))


if __name__ == "__main__":
    a = sys.argv[1]
    for nm in ("hands", "still", "eight", "force", "strings", "second", "m50", "m50F") if a == "all" else (a,):
        globals()[nm]()

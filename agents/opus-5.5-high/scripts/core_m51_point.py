# ruff: noqa: E501, E741
r"""CORE-23, points 2 to 4: one named point P of M51 with the values 229 and 52 at zero; masses with exact three- and four-field numbers; orders by the fine rule; proton operators  (R11140-R11159).

P = D = 0 for the whole group and the neutral fields OFF at zero, so that F = 0 term by term.  No number is fitted.        python core_m51_point.py [OUT.json] [short]      (short: without part 1; the whole takes about ten minutes)
"""
import json
import sys
from collections import Counter

import numpy as np
from core_level2_orders import rep
from core_m51_model import Model, invariants, least
from core_m51_vacuum import Flat
from sympy import ZZ, Matrix
from sympy.matrices.normalforms import smith_normal_form

FOUR = [229, 52, 200, 216, 355, 344, 89, 100, 112, 324]                 # forced by F = 0 up to four fields, given 229 = 52 = 0 and the joined copies
OFF = [*FOUR, 127, 128, 235, 37, 44, 39, 40, 42]                        # the point P
C3, C3B = ((0, 1), (1, -1), (-1, 0)), ((1, 0), (-1, 1), (0, -1))
Y6 = {"Q": 1, "u": -4, "d": 2, "L": -3, "e": 6, "H": 3}


def comp(m, f, c=0, t=0, mirror=False):
    """Positions of one Standard Model component: colour index c, weak sign t; mirror: the opposite weight."""
    y = Y6[f]
    a, b = C3[c] if f == "Q" else C3B[c] if f in "ud" else (0, 0)
    w = m.g * np.array([a, b, t, round(y / 6 + (2 * a + b) / 3 + t / 2)]) * (-1 if mirror else 1)
    return [i for i, z in enumerate(m.lab) if z == tuple(int(x) for x in w)]


def cubic_table(m):
    T = {}
    for t, s in zip(m.Z.cu.tolist(), m.Z.sign, strict=True):
        for a, b, c in {(t[0], t[1], t[2]), (t[0], t[2], t[1]), (t[1], t[0], t[2]), (t[1], t[2], t[0]), (t[2], t[0], t[1]), (t[2], t[1], t[0])}:
            T.setdefault((a, b), []).append((c, float(s)))
    return T


def mass(m, T, a, b, z, four=1.):
    """Second derivatives of W3 + four x W4 at z between the lists a and b."""
    N = [i for i in m.zero if abs(z[i]) > 1e-9]
    M3, M4 = np.zeros((len(a), len(b)), complex), np.zeros((len(a), len(b)), complex)
    used = []
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            M3[i, j] = sum(s * z[c] for c, s in T.get((x, y), []))
            for p in m.products(N, 2, (x, y)):
                v = m.four((x, y, *p))
                if v is None:
                    raise ValueError(f"massless exchange {x, y, p}")
                M4[i, j] += v * z[p[0]] * z[p[1]]
                used.append((x, y, *map(int, p), round(abs(v), 3)))
    return M3, four * M4, used


def null(M):
    _, s, vh = np.linalg.svd(M)
    return vh[int((s > 1e-7 * max(1, s[:1].sum())).sum()):].conj().T


def rank(M):
    return int(np.linalg.matrix_rank(M, tol=1e-7 * max(1., np.abs(M).max(initial=0)))) if M.size else 0


def yukawa(m, T, A, B, H, KA, KB, KH, z, four):
    """Third derivatives of W3 + four x W4 between light combinations: list of matrices, one for each light doublet."""
    N = [i for i in m.zero if abs(z[i]) > 1e-9]
    X3, X4 = (np.zeros((len(A), len(B), len(H)), complex) for _ in range(2))
    at = {h: i for i, h in enumerate(H)}
    terms = []
    for i, a in enumerate(A):
        for j, b in enumerate(B):
            for c, s in T.get((a, b), []):
                if c in at:
                    X3[i, j, at[c]] += s
            for h in H:
                for (p,) in m.products(N, 1, (a, b, h)):
                    v = m.four((a, b, h, p))
                    terms.append((a, b, h, int(p), None if v is None else round(abs(v), 3)))
                    if v is not None:
                        X4[i, j, at[h]] += v * z[p]
    f = lambda X: np.einsum("abc,ai,bj,ck->ijk", X, KA, KB, KH)   # noqa: E731
    return f(X3), four * f(X4), terms


def main():
    m, out = Model(), {}
    T = cubic_table(m)
    lists = {n: m.products(m.zero, n) for n in (3, 4, 5, 6)}
    W = {t: float(s) for t, s in zip(map(tuple, m.Z.cu.tolist()), m.Z.sign, strict=True) if set(t) <= set(m.zero)} | {t: m.four(t) for t in lists[4]}
    T6, K6 = invariants(m, lists[6], m.zero)
    print("invariants of neutral fields with 3, 4, 5, 6 fields:", [len(invariants(m, lists[n], m.zero)[1]) for n in (3, 4, 5, 6)], "| W3 and W4 of the neutral fields:", {k: complex(np.round(v, 3)) for k, v in W.items()})
    # 1. what F = 0 up to four fields forces
    r = np.random.default_rng(5)
    c6 = r.normal(size=len(K6)) + 1j * r.normal(size=len(K6))
    six = {t: c for t, c in zip(T6, c6 @ K6, strict=True) if abs(c) > 1e-9}
    lam = lambda a, b: {t: c * {3: 1, 4: a, 6: b}[len(t)] for t, c in (W | (six if b else {})).items()}   # noqa: E731
    print("\n1. D = 0 for the whole group and F = 0, both copies joined, 229 = 52 = 0")
    short = "short" in sys.argv
    for tag, w, off in () if short else (("three and four fields", lam(.03, 0), [229, 52]), ("three, four and six fields (six: random invariant coefficients)", lam(.03, 1e-4), [229, 52])):
        for seed in range(2):
            z, V = Flat(m, off, w).solve(tries=5, seed=seed)
            print("  ", tag, f"| violation {V:.0e}", "| broken, left", m.Z.broken(z), "| neutral values at zero", [i for i in m.zero if abs(z[i]) < 1e-5], flush=True)
    for tag, w in () if short else (("three and four fields", lam(.03, 0)), ("three, four and six", lam(.03, 1e-4))):
        z, V = Flat(m, [229, 52, *FOUR], w, need=[[235]]).solve(tries=10)
        print("   the same with |235| >= 1,", tag, f"| violation {V:.0e}", "| broken, left", m.Z.broken(z), "|235| =", round(abs(z[235]), 3), flush=True)
    # 2. the point P
    f = Flat(m, OFF, lam(.03, 1e-4))
    z, V = f.solve(tries=10)
    on = [i for i in m.zero if i not in OFF]
    bad = [t for n in (3, 4, 5, 6) for t in lists[n] if sum(x in OFF for x in t) < 2]
    H = f.hess(z[m.zero])
    S = np.linalg.svd(H, compute_uv=False)
    print("\n2. point P: zero values", OFF, f"| violation {V:.0e}", "| broken, left", m.Z.broken(z), "| products of up to six fields in some F_x:", len(bad), "| number of non-zero values", len(on), f"sum |z|^2 {(np.abs(z)**2).sum():.1f}")
    print("   left (charges left-right) values:", {i: (rep(m.S, m.M.P[i]), round(abs(z[i]), 3)) for i in on if rep(m.S, m.M.P[i]) != "SU(6)#0"}, "and", sum(rep(m.S, m.M.P[i]) == "SU(6)#0" for i in on), "charged under SU(6) only")
    massless = null(H)
    print("   neutral states with a mass from W3 + W4:", int((S > 1e-7).sum()), "of", len(m.zero))
    print("   least number of values in F_x beyond that:")
    low = {x: least(m, [[x]], on, top=14) for x in OFF}
    for x, (n, t, s) in low.items():
        print("     F of", x, n, t and t[1], s, "| part of the massless neutral states:", round(float((np.abs(massless[m.zero.index(x)])**2).sum()), 3))
    print("     W of the values alone", least(m, [], on, top=16, low=3))
    out["P"] = {"off": OFF, "violation": V, "values": {str(i): [z[i].real, z[i].imag] for i in on}, "least F": {str(k): v[0] for k, v in low.items()}}
    # 3. masses
    print("\n3. pairs at P, exact numbers up to four fields; 'at most': one random number for every entry the fine rule allows with that many values")
    four, K, res, more = .03, {}, {}, {}
    for nm, a, b in (("Q", comp(m, "Q", 0, 1), comp(m, "Q", 0, 1, True)), ("u", comp(m, "u", 2), comp(m, "u", 2, mirror=True)), ("d", comp(m, "d", 2), comp(m, "d", 2, mirror=True)), ("e", comp(m, "e"), comp(m, "e", mirror=True)), ("H/L", comp(m, "H", t=1), comp(m, "H", t=1, mirror=True)), ("L/H", comp(m, "L", t=1), comp(m, "L", t=1, mirror=True))):
        M3, M4, used = mass(m, T, a, b, z, four)
        L = np.array([[q if (q := least(m, [[x], [y]], on, top=10, limit=20)[0]) is not None else 99 for y in b] for x in a])
        g = np.random.default_rng(1).normal(size=L.shape)
        K[nm] = null((M3 + M4).T), null(M3 + M4)
        # step by step: with n values only the pairs still light get a mass (the small mixtures with heavy ones are left out)
        KL, KR, most = *K[nm], {1: rank(M3), 2: rank(M3 + M4)}
        for n in range(3, 11):
            X = KL.T @ np.where(L == n, g, 0) @ KR
            most[n] = most[n - 1] + rank(X)
            KL, KR = KL @ null(X.T), KR @ null(X)
            more[nm, n] = KL
        res[nm] = {"fields": len(a), "mirrors": len(b), "heavy: three fields": rank(M3), "up to four fields, exact": rank(M3 + M4), "with three or more values, at most": most}
        print("  ", nm, res[nm], "| light mirrors without any mass term:", [b[j] for j in range(len(b)) if L[:, j].min() > 10], flush=True)
        if nm == "Q":
            print("      light Q combinations:", [{a[i]: round(abs(v), 2) for i, v in enumerate(k) if abs(v) > .02} for k in K[nm][0].T])
        print("      four-field mass terms (fields, |number|):", Counter(u[-1] for u in used).most_common(5))
    out["pairs"] = res
    # 4. Yukawa couplings among light states
    print("\n4. masses of the light families, exact up to four fields (rank for a generic light doublet)")
    Ku, Kd = null_h(m, T, z, four)
    yk = {}
    for nm, A, B, HH, KA, KB, KH in (("up", comp(m, "Q", 0, 1), comp(m, "u", 2), comp(m, "H", t=-1), K["Q"][0], K["u"][0], Ku), ("down", comp(m, "Q", 0, -1), comp(m, "d", 2), comp(m, "L", t=1), None, K["d"][0], Kd[1]), ("lepton", comp(m, "e"), comp(m, "L", t=-1), comp(m, "L", t=1), K["e"][0], Kd[0], Kd[1])):
        if KA is None:
            M3, M4, _ = mass(m, T, A, comp(m, "Q", 0, -1, True), z, four)
            KA = null((M3 + M4).T)
        X3, X4, terms = yukawa(m, T, A, B, HH, KA, KB, KH, z, four)
        h = np.random.default_rng(3).normal(size=X3.shape[2])
        per = [rank((X3 + X4)[:, :, k]) for k in range(X3.shape[2])]
        yk[nm] = {"light": X3.shape, "rank three fields": rank(X3 @ h), "rank up to four": rank((X3 + X4) @ h), "light doublets that couple (three fields)": rank(X3.reshape(-1, X3.shape[2])), "(up to four)": rank((X3 + X4).reshape(-1, X3.shape[2]))}
        print("  ", nm, yk[nm], per, "four-field terms:", terms[:12], len(terms), flush=True)
    out["yukawa"] = yk
    print("   after the pairs that can be heavy with n values are gone: light fields and, by number of values, the largest possible rank of the family masses (one generic light doublet of each kind)")
    for n in (4, 5, 6, 8, 10):
        for nm, A, B, HH, ka, kb, kh in (("up", comp(m, "Q", 0, 1), comp(m, "u", 2), comp(m, "H", t=1), "Q", "u", "H/L"), ("down", comp(m, "Q", 0, 1), comp(m, "d", 2), comp(m, "L", t=1), "Q", "d", "L/H"), ("lepton", comp(m, "e"), comp(m, "L", t=1), comp(m, "L", t=1), "e", "L/H", "L/H")):
            # orders do not depend on the weak component: take the other sign for the partner of the doublet
            fl = {"up": (A, B, comp(m, "H", t=-1)), "down": (A, B, comp(m, "L", t=-1)), "lepton": (A, comp(m, "L", t=-1), HH)}[nm]
            key = tuple(map(tuple, fl))
            if key not in more:
                more[key] = np.array([[[q if (q := least(m, [[a], [b], [h]], on, top=9, limit=20)[0]) is not None else 99 for h in fl[2]] for b in fl[1]] for a in fl[0]])
            O, g = more[key], np.random.default_rng(9).normal(size=more[key].shape)
            KA, KB, KH = more[ka, n], more[kb, n], more[kh, min(n, 8)]        # with more values the last doublet pair would be heavy too
            h = np.random.default_rng(3).normal(size=KH.shape[1])
            rk = {k: rank(np.einsum("abc,ai,bj,ck,k->ij", np.where(O <= k, g, 0), KA, KB, KH, h)) for k in (0, 1, 2, 4, 6, 8, 9)}
            dbl = {k: rank(np.einsum("abc,ai,bj,ck->ijk", np.where(O <= k, g, 0), KA, KB, KH).reshape(-1, KH.shape[1])) for k in (0, 1, 2, 4)}
            print("     n =", n, nm, "light doublets that can couple, by number of values", dbl)
            if n == 8 and nm == "up":
                hx = [i for i in range(KH.shape[0]) if abs(KH[i, 0]) > .02]
                show = lambda k, l: [{l[i]: round(abs(v), 2) for i, v in enumerate(c) if abs(v) > .02} for c in k.T]   # noqa: E731
                print("     the last light H_u:", show(KH, fl[2]), "sector", [int(m.M.a[fl[2][i]]) for i in hx], [rep(m.S, m.M.P[fl[2][i]]) for i in hx], "| least number of values in Q u H with it (rows Q", A, ", columns u", B, "):", O[:, :, hx].min(2).tolist())
                print("     light Q", show(KA, fl[0]), "light u", show(KB, fl[1]))
            print("     n =", n, nm, "light", (KA.shape[1], KB.shape[1], KH.shape[1]), "rank at most", rk, flush=True)
            out["yukawa"][f"{nm} n={n}"] = {"light": (KA.shape[1], KB.shape[1], KH.shape[1]), "rank at most": rk}
    # 5. proton
    print("\n5. operators of proton decay at P: least number of values, any fields; then between light states with three fields")
    q = lambda *a, **k: comp(m, *a, **k)   # noqa: E731
    ops = {"u d d": [q("u", 0), q("d", 1), q("d", 2)], "Q L d": [q("Q", 0, 1), q("L", t=-1), q("d", 0)], "L L e": [q("L", t=1), q("L", t=-1), q("e")], "L H": [q("L", t=1), q("H", t=-1)], "u u d e": [q("u", 0), q("u", 1), q("d", 2), q("e")], "Q Q Q L": [q("Q", 0, 1), q("Q", 1, 1), q("Q", 2, -1), q("L", t=-1)]}
    # Q carries colour (0, 1): colour index c of Q pairs with index 2 - c ... the opposite weight
    ops["Q L d"][2] = next(d for c in range(3) if least(m, [ops["Q L d"][0], ops["Q L d"][1], d := q("d", c)], m.zero, top=6)[2] != "none")
    pr = {k: least(m, v, on, top=10) for k, v in ops.items()}
    for k, v in pr.items():
        print("  ", k, v)
    from m30_values import integer_basis
    c, _ = integer_basis(m.M.P)
    s = smith_normal_form(Matrix(c[on].tolist()), domain=ZZ)
    fac = [abs(int(s[i, i])) for i in range(min(s.shape)) if s[i, i] != 0]
    print("   rank of all left charges", c.shape[1], "| invariant factors of the charges of the values", fac, "-> discrete charge left by the values:", "none" if set(fac) == {1} else fac)
    out["proton"] = {k: [v[0], v[2]] for k, v in pr.items()} | {"invariant factors": fac}
    A, B, C = ops["u d d"]
    N3 = {tuple(sorted(t)): float(s) for t, s in zip(m.Z.cu.tolist(), m.Z.sign, strict=True)}
    X = np.array([[[N3.get(tuple(sorted((a, b, c))), 0.) for c in C] for b in B] for a in A])
    print("   u d d with three fields: terms", int((X != 0).sum()), [(A[i], B[j], C[k]) for i, j, k in zip(*np.nonzero(X), strict=True)])
    for n in (4, 6, 8):
        Ks = [turn(m, f, c0) @ more[f, n] for f, c0 in (("u", 0), ("d", 1), ("d", 2))]
        Y = np.einsum("abc,ai,bj,ck->ijk", X, *Ks)
        print("     after the pairs heavy with", n, "values: light u, d", Ks[0].shape[1], Ks[1].shape[1], "| largest coupling between light states, units of g:", round(float(np.linalg.norm(Y)), 3))
        out["proton"][f"u d d n={n}"] = float(np.linalg.norm(Y))
    # exchange of one light scalar d between u d d and Q L d, both with three fields
    Q0, L0, D2 = comp(m, "Q", 0, 1), comp(m, "L", t=-1), comp(m, "d", 2)
    X1 = np.array([[[N3.get(tuple(sorted((a, l, d))), 0.) for d in D2] for l in L0] for a in Q0])
    X2 = np.einsum("abc,ai,bj,ck->ijk", X, turn(m, "u", 0) @ more["u", 4], turn(m, "d", 1) @ more["d", 4], more["d", 4])
    X1 = np.einsum("abc,ai,bj,ck->ijk", X1, more["Q", 4], Kd[0], more["d", 4])
    E = np.einsum("uvk,qlk->uvql", X2, X1.conj())
    lep = np.linalg.svd(E.transpose(3, 0, 1, 2).reshape(E.shape[3], -1), compute_uv=False)
    print("   u d d x Q L d through a light scalar d (masses exact up to four fields): norm", f"{np.linalg.norm(E):.1e}", "| each term alone", round(float(np.linalg.norm(X2)), 3), round(float(np.linalg.norm(X1)), 3), "| strengths by light L doublet", [f"{x:.1e}" for x in lep[:4]], "| doublets of Q L d alone", rank(X1.transpose(1, 0, 2).reshape(X1.shape[1], -1)))
    out["proton"]["exchange by doublet"] = lep[lep > 1e-7].tolist()
    for c, k in ((X2, "u d d"), (X1, "Q L d")):
        w = np.linalg.norm(c.reshape(-1, c.shape[2]) @ more["d", 4].conj().T, axis=0)
        print("     light d of", k, {D2[i]: round(float(v), 3) for i, v in enumerate(w) if v > 1e-3})
    if len(sys.argv) > 1 and sys.argv[1] != "short":
        json.dump(out, open(sys.argv[1], "w"), indent=0, default=str)


def turn(m, f, c):
    """Signed permutation that takes the components of colour index 2 of u or d to those of index c (diagonal colour generator)."""
    a, b = comp(m, f, 2), comp(m, f, c)
    R = np.zeros((len(b), len(a)))
    if c == 2:
        return np.eye(len(a))
    for mv in m.Z.move:
        for i, j, s in mv.tolist():
            if i in a and j in b:
                R[b.index(j), a.index(i)] = s
    assert (np.abs(R).sum(0) == 1).all() and (np.abs(R).sum(1) == 1).all(), "one partner each"
    return R


def null_h(m, T, z, four):
    """Light combinations: H with weak sign -1; L with weak sign -1 and +1."""
    out = []
    for f, t in (("H", -1), ("L", -1), ("L", 1)):
        a, b = comp(m, f, t=t), comp(m, f, t=t, mirror=True)
        M3, M4, _ = mass(m, T, a, b, z, four)
        out.append(null((M3 + M4).T))
    return out[0], (out[1], out[2])


if __name__ == "__main__":
    main()

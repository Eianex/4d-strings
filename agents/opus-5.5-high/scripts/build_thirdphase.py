# ruff: noqa: E501, E731, E741
"""build-thirdphase: can F = 0 with real coefficients fix a phase by thirds of a turn?  (report build-thirdphase.md)

copies NAME ..  : first-order ranks of the spares of D16, D17, D18 with and without the rule of the copies (now in build_nosusytop.Terms), in the vacua already published
                  (needs NOSUSY13 = folder with the lists of build_deep.py blocks and tables B)
planes          : E6 torus of the right side: a third of a turn of ONE plane is an exact symmetry; how it and the shifts of the fixed points act on the three copies
lines           : the twelve directions a finite group can force on a triplet of copies: which are joined to a real one
toys            : F = 0 with real coefficients: two terms (thirds, but removable or not protected) against three terms (the phase moves with the sizes)
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python agents/opus-5.5-high/scripts/build_thirdphase.py <command>
"""
import sys

import numpy as np


def copies(*names):
    import build_color as K
    import build_deep as D
    import build_nosusytop as N
    import build_tie6 as T6
    for name in names:
        e, z = {"D16": K.LIST["D16 first"], "D17": K.LIST["D17"], "D18": (("B", 16, 77, 2329, 2, 0), 5)}[name]
        K.LIST[name] = e, z
        st, T, hf, hb, plain, four, kinds = K.setting(name, every=True)
        s = np.r_[plain, four].astype(int)
        al, _ = D.point(st, st.b.X[s])
        sets = {"every neutral scalar with D = 0": s[al]}
        if name == "D17":
            sets["the 23 of build-color"] = T6.d17()[4]
        if name == "D18":
            sets |= {f"vacuum {n} of build-few2": np.array(v["scalars"]) for n, v in enumerate(T6.load("build_few2.json")["vacua"])}
        n = [0, 0]
        for i in range(len(st.f.nm)):
            for j in range(i, len(st.f.nm)):
                for q in (0, 1):
                    N.Terms.COPIES = bool(q)
                    n[q] += sum(st.f.nm[i] == st.f.nm[j] == st.b.nm[h] == "t" for h in T.mass(i, j))
        print("   t t t mass terms: rule used until now", n[0], "| with the copies", n[1])
        Q = D.reading(e[0], e[1], z)
        up = []
        for q in (0, 1):
            N.Terms.COPIES = bool(q)
            up.append({k: dict(x) for k, x in D.higgs(st, Q, D.matrix(st, s[al], T), T).items()})
        print("   ups, downs, leptons made heavy by each Higgs component, same with the copies:", up[0] == up[1], "|", *([up[1]] if up[0] == up[1] else ["BEFORE", up[0], "| AFTER", up[1]]))
        for tag, on in sets.items():
            out = {}
            for q in (0, 1):
                N.Terms.COPIES = bool(q)
                pr = D.matrix(st, on, T)
                for nm, (I, J) in kinds.items():
                    if I and J:
                        a, b = (np.concatenate([[(i, k) for k in range(st.f.m[i])] for i in L]) for L in (I, J))
                        M = np.array([[pr[i, j][k, m] if (i, j) in pr else pr[j, i][m, k] if (j, i) in pr else 0. for j, m in b] for i, k in a])
                        out.setdefault(nm, [min(len(a), len(b))]).append(int(np.linalg.matrix_rank(M, tol=1e-9)))
            print("  ", tag, "| scalars on", len(on), "| kind: (pairs, one scalar before, one scalar with the copies)", {k: tuple(v) for k, v in out.items()}, "| changed:", [k for k, v in out.items() if v[1] != v[2]] or "none", flush=True)


def planes():
    import itertools as it
    a = np.array([[1, 0], [-.5, 3**.5 / 2]]) * 2**.5                          # A2, one per plane
    A2 = np.kron(np.eye(3), a)
    w = a.T @ np.linalg.inv(a @ a.T)[0]                                      # weight of A2
    L = np.vstack([A2, np.tile(w, 3)])                                       # E6 = A2 x A2 x A2 + the glue (1, 1, 1)
    ok = lambda M, v: bool(np.abs((q := np.linalg.lstsq(M.T, v, rcond=None)[0]) - np.round(q)).max() < 1e-9)
    bases = [b for i in range(6) if abs(np.linalg.det(b := np.vstack([np.delete(A2, i, 0), L[6]])) ** 2 - 3) < 1e-6]
    Z6 = bases[0]
    G = Z6 @ Z6.T
    dual = np.linalg.inv(G) @ Z6
    c, s = np.cos(2 * np.pi / 3), np.sin(2 * np.pi / 3)
    turn = lambda k: np.kron(np.diag([1., 1, 1]), np.eye(2)) if not any(k) else np.block([[np.linalg.matrix_power(np.array([[c, -s], [s, c]]), k[i]) if i == j else np.zeros((2, 2)) for j in range(3)] for i in range(3)])
    r, t, w2 = [turn(k) for k in ((1, 0, 0), (0, 1, 0), (0, 0, 1))], turn((1, 1, 1)), turn((0, 1, 2))
    print("E6: determinant", round(np.linalg.det(G)), "even", all(round(x) % 2 == 0 for x in np.diag(G)))
    for i, x in enumerate(r):
        print(f"   a third of a turn of plane {i + 1} alone: keeps E6", all(ok(Z6, x @ v) for v in Z6), "| leaves the three classes E6*/E6 alone", all(ok(Z6, x @ v - v) for v in dual), "| commutes with both operations", np.allclose(x @ t, t @ x) and np.allclose(x @ w2, w2 @ x))
    # shifts left alone by t: y with (1 - t) y in E6; modulo E6*, which only multiplies each class by one phase
    B = Z6 @ np.linalg.inv(np.eye(6) - t).T
    T = []
    for k in it.product(range(3), repeat=6):
        y = np.array(k) @ B
        if not any(ok(dual, y - z) for z in T):
            T.append(y)
    print("   shifts that commute with t, modulo the ones that act as one phase on the three copies:", len(T), "| commuting with the second operation too: exactly", sum(ok(Z6, y - w2 @ y) for y in T), ", up to such a phase", sum(ok(dual, y - w2 @ y) for y in T))
    for i, x in enumerate(r):
        print(f"   the turn of plane {i + 1} on them: fixes", sum(ok(dual, y - x @ y) for y in T), "of", len(T), "| its square moves them alike", sum(ok(dual, y - x @ x @ y) for y in T))


def lines():
    w = np.exp(2j * np.pi / 3)
    X, Z, R = np.roll(np.eye(3), 1, 0).astype(complex), np.diag([1, w, w**2]), np.diag([1, 1, w])
    L = {f"({a},{b},{c})": np.array(v, complex) for a, b, c, v in [(1, 0, 0, (1, 0, 0)), (0, 1, 0, (0, 1, 0)), (0, 0, 1, (0, 0, 1))]} | {f"(1,w^{a},w^{b})": np.array([1, w**a, w**b]) for a in range(3) for b in range(3)}
    same = lambda u, v: abs(abs(np.vdot(u, v)) - np.linalg.norm(u) * np.linalg.norm(v)) < 1e-9
    for nm, gens in (("shifts only", (X, Z)), ("shifts and the turn of one plane", (X, Z, R))):
        left, orb = set(L), []
        while left:
            o, new = set(), {min(left)}
            while new:
                o |= new
                new = {k for a in new for g in gens for k in L if same(g @ L[a], L[k])} - o
            left -= o
            orb.append(sorted(o))
        print(nm, "| families of directions", len(orb), "| without a real member:", [o for o in orb if not any("w^1" not in k and "w^2" not in k for k in o)] or "none")


def toys():
    from scipy.optimize import fsolve
    print("two terms, a x^3 + b y^3 = 0: arg(y/x) in turns for several real a/b:")
    for r in (.3, 1., 2.7):
        print("   a/b", r, np.round(np.sort(np.angle(np.roots([1, 0, 0, r])) / 2 / np.pi), 6))
    print("the same with the next product the exact symmetries allow, a + b u^3 + c u = 0 (u = y/x): the phase moves")
    for c in (0, .05, .2, .5):
        u = [z for z in np.roots([1, 0, c, 1]) if z.imag > 1e-9]
        print("   c", c, "phase in turns", np.round(np.angle(u) / 2 / np.pi, 4))
    print("three terms, 1 + p u + q u^2 = 0: complex for a whole range of sizes, and any angle")
    for p, q in ((1, 1), (.7, 1), (1, 1.4), (3, 1)):
        z = np.roots([q, p, 1])
        print("   p, q", p, q, "phase in turns", np.round(np.angle(z) / 2 / np.pi, 4))
    # three products that share fields: signs in conflict
    A = np.array([[1., 1, 0], [0, 1, 1], [1, 0, 1]])
    print("a + b = b + c = c + a = 0: determinant", round(np.linalg.det(A)), "so all three vanish")
    f = lambda v: [1 + np.cos(v[0]) + np.cos(v[1]), np.sin(v[0]) + np.sin(v[1])]
    print("a + b + c = 0 with three equal sizes: phases in turns", np.round(fsolve(f, [2., 4.]) / 2 / np.pi, 6), "| with sizes 1, 1.2, 0.9:", np.round(fsolve(lambda v: [1 + 1.2 * np.cos(v[0]) + .9 * np.cos(v[1]), 1.2 * np.sin(v[0]) + .9 * np.sin(v[1])], [2., 4.]) / 2 / np.pi, 4))


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])

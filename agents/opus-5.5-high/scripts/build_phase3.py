# ruff: noqa: E501, E731, E741
r"""build-phase3: does the phi^3 term of the class (1/3,1/3,1/3) choose a phase between matter and antimatter?  (report build-phase3.md)

right    : the nine right-moving ground states of the turn at the E6 point: classes, forces that join the copies, triples whose momenta add to zero
energy   : minima of the energy of three triplets A, B, C with W = eps_abc A_a B_b C_c, D terms and soft terms; CP-odd invariant
quarks   : Higgs pairs and quark masses with that coupling; J
strings  : the t t t terms of D19 with the copies counted (the rule of build_nosusytop does not look at them) and the ranks at first order before and after
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python agents/opus-5.5-high/scripts/build_phase3.py <command>
"""
import collections
import itertools as it
import json
import subprocess
import sys

import numpy as np

C = collections.Counter
EPS = np.zeros((3, 3, 3))
for s in it.permutations(range(3)):
    EPS[s] = np.linalg.det(np.eye(3)[list(s)])


def right():
    from nosusy_z3_class import e6_roots, simple
    r = e6_roots()
    r = r @ np.linalg.svd(r)[2][:6].T
    S = simple(r, np.random.default_rng(3).normal(size=6))
    w = np.linalg.pinv(S).T
    marks = np.round(max((np.linalg.solve(S.T, x) for x in r), key=lambda c: c.sum())).astype(int)
    x = w[list(marks).index(3)] / 3                                       # shift of order three that leaves SU(3)^3
    keep = r[np.abs(r @ x - np.round(r @ x)) < 1e-9]
    gen = [(a, 0) for a in r]
    orb = [next(v for v in w if abs(v @ v - 4 / 3) < 1e-9)]
    for a in orb:
        for b in r:
            y = a - (a @ b) * b
            if not any(np.abs(y - u).max() < 1e-6 for u in orb):
                orb.append(y)
    gen += [(a, 1) for a in orb] + [(-a, 2) for a in orb]
    key = lambda v: tuple(np.round(3 * v @ S.T).astype(int))
    pts, todo = {key(0 * x): (0 * x, 0)}, [(0 * x, 0)]
    while todo:
        v, c = todo.pop()
        for a, k in gen:
            y = v + a
            if y @ y < 8.01 and key(y) not in pts:
                pts[key(y)] = (y, (c + k) % 3)
                todo.append(pts[key(y)])
    K = np.array([v for v, _ in pts.values()]) + x
    c = np.array([k for _, k in pts.values()])
    n = (K * K).sum(1)
    g = np.flatnonzero(np.abs(n - n.min()) < 1e-6)
    print("right roots kept by the turn", len(keep), "(SU(3)^3: 18) | ground states", len(g), "norm", round(float(n.min()), 4), "classes", dict(C(c[g].tolist())))
    print("copies of one class joined by a kept root:", all(any(np.abs(K[a] - K[b] - q).max() < 1e-6 for q in keep) == (c[a] == c[b]) for a in g for b in g if a != b))
    print("triples with total momentum zero (class of each, are the copies different):", [([int(c[g[j]]) for j in t], len(set(t)) == 3) for t in it.combinations_with_replacement(range(len(g)), 3) if np.abs(K[g[list(t)]].sum(0)).max() < 1e-6])


def energy():
    """V = |AxB|^2 + |BxC|^2 + |CxA|^2 + (g^2/2)|sum p_i |phi_i|^2 - xi|^2 + m^2 (...) + q (...)^2 - 2 T Re A.(BxC); p_i three plane vectors at 120 degrees"""
    from scipy.optimize import minimize
    p, rng = np.array([[1, 0], [-.5, 3**.5 / 2], [-.5, -3**.5 / 2]]) * 2**.5, np.random.default_rng(1)
    print("three triplets: (T, m^2, xi) | sizes | |cos| between them | CP-odd Im(G12 G23 G31) and Im det over their sizes")

    def V(z, T, m, xi):
        P = z[:9].reshape(3, 3) + 1j * z[9:].reshape(3, 3)
        n = (np.abs(P)**2).sum(1)
        F = sum((np.abs(np.cross(P[i], P[j]))**2).sum() for i, j in ((0, 1), (1, 2), (2, 0)))
        return F + ((n @ p - xi)**2).sum() / 2 + m @ n + .02 * n.sum()**2 - 2 * T * np.linalg.det(P).real
    for T, m, xi in ((3, (1, 1, 1), (0, 0)), (3, (1, 1.5, .8), (0, 0)), (3, (.5, .7, 1), (.8, .3)), (1, (-1, -1, -1), (0, 0)), (2, (-.2, -1, -.5), (.5, -1)), (4, (-1, .5, -.5), (1, .4))):
        r = min((minimize(V, rng.normal(size=18), (T, np.array(m, float), np.array(xi, float)), tol=1e-12) for _ in range(25)), key=lambda r: r.fun)
        P = r.x[:9].reshape(3, 3) + 1j * r.x[9:].reshape(3, 3)
        G = P @ P.conj().T
        n = np.sqrt(np.diag(G).real)
        d = np.linalg.det(P)
        cos = [abs(G[i, j]) / max(n[i] * n[j], 1e-9) for i, j in ((0, 1), (1, 2), (2, 0))]
        s = max(np.prod(n), 1e-9)
        print("  ", T, m, xi, "| V", round(float(r.fun), 3), "|", np.round(n, 3), "|", np.round(cos, 3), "|", f"{(G[0, 1] * G[1, 2] * G[2, 0]).imag / s**2:+.0e} {d.imag / s:+.0e}")


def quarks():
    rng = np.random.default_rng(2)
    f = rng.normal(size=3) + 1j * rng.normal(size=3)
    M = EPS @ f
    u, s, v = np.linalg.svd(M)
    hu, hd = u[:, 2].conj(), v[2].conj()
    print("three Higgs pairs with W = eps_abc Hu_a Hd_b f_c, any f: masses", np.round(s / np.linalg.norm(f), 6), "| the massless pair points along f:", round(abs(np.vdot(f, hu)) / np.linalg.norm(f), 6), round(abs(np.vdot(f, hd)) / np.linalg.norm(f), 6))
    two = np.array([[0, 1], [1, 0]]) * f[0] + np.diag(f[1:])
    print("control with two copies and a symmetric coupling: masses", np.round(np.linalg.svd(two)[1] / np.linalg.norm(f), 3))

    def J(a, b):
        A, B = a @ a.conj().T, b @ b.conj().T
        return float(np.linalg.det(A @ B - B @ A).imag / (np.trace(A).real * np.trace(B).real)**1.5)
    g = rng.normal(size=3) + 1j * rng.normal(size=3)
    for nm, x, y in (("same direction", f, f), ("two free complex directions", f, g)):
        a, b = EPS @ x, EPS @ y
        print("quarks,", nm, "| up masses", np.round(np.linalg.svd(a)[1] / np.linalg.norm(x), 6), "| J", f"{J(a, b):+.0e}")


def strings():
    from build_color import right as planes  # noqa: F401  (also puts the corrected rule of three equal classes)
    from build_nosusytop import NoSusy, Terms
    from build_planefam import W27
    d = json.loads(subprocess.check_output(["git", "show", "origin/opus-5.5-high/build-nosusytop:agents/opus-5.5-high/data/build_ten.json"]))
    st = NoSusy([np.array(x) for x in d["V1 x 18"]], [np.array(x) for x in d["V2 x 18"]], 0, [np.array(x) for x in d["d x 4"]])
    w, V1, V2 = W27[0] / 54, st.V1, st.V2

    def info(o):
        out = {}
        for i in (i for i, x in enumerate(o.nm) if x == "t"):
            p = (1 if o.s[i] else -1) * o.raw[i] / 108
            c = 3 * (p[2] - V1[2] / 18 - o.s[i] * st.d[2] / 4) @ w
            ph = 3 * (sum(p[b] @ V2[b] for b in range(3)) / 18 - sum(V1[b] @ V2[b] for b in range(3)) / 648)
            assert abs(c - round(c)) < 1e-6
            out[i] = round(c) % 3, round(ph, 3) % 3
        return out
    Terms.COPIES = False                                                    # the rule used until then: since build-thirdphase the common program has the copies
    f, b, T = st.f, st.b, Terms(st)
    F, S = info(f), info(b)
    neu = set(np.flatnonzero((np.abs(b.X[:, :5]) < 1e-6).all(1)).tolist())
    # copies: class 0 has the three together; classes 1 and 2 have one copy per field, told apart by the phase of w (compared only between two fermions with the same division label)
    n = C()
    good = {}
    for i, j in it.combinations_with_replacement(range(len(f.nm)), 2):
        for h in T.mass(i, j):
            if not (f.nm[i] == f.nm[j] == b.nm[h] == "t"):
                good.setdefault((i, j), []).append((h, None))
                continue
            k = F[i][0], F[j][0], S[h][0]
            n["classes", k] += 1
            if k[0] == 0:
                good.setdefault((i, j), []).append((h, "eps"))
                n["class 0, eps"] += 1
            elif abs(F[i][1] - F[j][1]) > .1:
                good.setdefault((i, j), []).append((h, None))
                n["copies different"] += 1
            else:
                n["same copy: zero"] += 1
    print("t t t mass terms of D19 by classes", {str(k[1]): v for k, v in n.items() if isinstance(k, tuple)}, "|", {k: v for k, v in n.items() if isinstance(k, str)})
    rng = np.random.default_rng(1)
    val = {h: rng.normal(size=int(b.m[h])) for h in neu}
    W5 = {"(6)": (0, 0, 1, 0, 0), "(6,2,2)": (1, 0, 1, 0, 0), "(2L)": (.5, .5, 0, 0, 0), "(2R)": (.5, -.5, 0, 0, 0), "(4)": (0, 0, .5, .5, .5)}
    for nm, x in W5.items():
        I, J = (np.flatnonzero((np.abs(f.X[:, :5] - g * np.array(x)) < 1e-4).all(1)) for g in (1, -1))
        a, c = (np.repeat(L, f.m[L]) for L in (I, J))
        ka, kc = (np.concatenate([np.arange(f.m[i]) for i in L]) if len(L) else L for L in (I, J))
        old, new = np.zeros((len(a), len(c))), np.zeros((len(a), len(c)))
        for y, i in enumerate(a):
            for z, j in enumerate(c):
                q = tuple(sorted((int(i), int(j))))
                if any(h in neu for h in T.mass(*q)):
                    old[y, z] = rng.normal()
                for h, e in good.get(q, []):
                    if h in neu:
                        new[y, z] += rng.normal() if e is None else EPS[ka[y], kc[z]] @ val[h] * (1 if i <= j else -1)
        print("  ", nm, "pairs", len(a), "| with one scalar, rule used until now", int(np.linalg.matrix_rank(old)), "| with the copies", int(np.linalg.matrix_rank(new, tol=1e-9)))


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])

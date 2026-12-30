# ruff: noqa: E501, E731, E741
r"""CORE-87: can three light neutrinos exist in M56 and M60 at their stored points?  Structure only, no fit  (report core-neutral.md, R12460 to R12479)

hand          the estimate m = y^2 v^2 / M by hand
allowed       M56, 28 values of core-point56: lepton number and parity against L L H H and N N, exact to every order (lattice of the charges); blocks of the 65 odd neutral fields
majorana      M56: least number of values in every mass N N, up to six, terms that vanish exactly left out; the pair that needs eight; in three parts: majorana 0, 1, 2; then ranks
dirac         M56: every term L H_u N with up to four values  (writes dirac.pkl)
light         M56: masses of the three light neutrinos (needs the two files above): exact coefficients to four fields, size 1 and drawn phase beyond; composition of the light H_u; control with the whole matrix
rest          M56: the other neutral fields: SO(8), parity
m60 NAME      M60 at a point of core_charm60.json (A, B, Azc), computed coefficients: W'' of the neutral fields, light L, their neutral partners, exact to four fields
m60mass NAME  M60: first mass terms of these partners and first L L H_u H_u, counted by charges to 12 values
Run: PYTHONPATH=../../../src:. CORE_DATA=<folder with the stored data, core_point56.json and core_charm60.json too> CORE_TMP=<scratch> python core_neutral.py <command>
Every command takes less than about a minute.  allowed .. rest need core_point56.py; m60 and m60mass need `core_third.py build` run once in the same CORE_TMP (5 s).
"""
import itertools
import json
import os
import pickle
import sys
import time
import warnings
from collections import Counter
from pathlib import Path

import numpy as np

DATA, TMP = (Path(os.environ.get(k, d)) for k, d in (("CORE_DATA", Path(__file__).resolve().parent.parent / "data"), ("CORE_TMP", "/tmp")))
V = 174.                                                                  # GeV; the whole Higgs value is given to H_u


def hand():
    for y in (1., .5, .1):
        print(f"y = {y}: M for 0.05 eV = {y * y * V * V / 5e-11:.1e} GeV")


def point56():
    """parity, fields and values of the 28-value point"""
    from core_point56 import base, fields
    C, *_, o = base()
    d = json.loads((DATA / "core_point56.json").read_text())["solution of D = F = 0, sizes0"]
    N = [int(i) for i in C.a["N"] if o[i]]
    return C, o, {int(k): v for k, v in d["X"].items()}, {int(k): complex(*z) for k, z in d["v"].items()}, N, fields


def allowed():
    C, o, X, _, N, fields = point56()
    f, L, H = C.lattice(sorted(X)), fields("L+", 1), fields("Hu-", 0)
    print("values", len(X), "| odd neutral fields", len(N), "| even", len(C.a["N"]) - len(N), "| odd L", L, "even H_u", H)
    print("L L H H allowed at some order:", Counter(f(C.goal - C.X[[a, b, c, d]].sum(0)) for a, b in itertools.combinations_with_replacement(L, 2) for c, d in itertools.combinations_with_replacement(H, 2)))
    print("L H_u N allowed at some order, number of N for each (L, H_u):", {(l, h): sum(f(C.goal - C.X[[l, h, n]].sum(0)) for n in N) for l in L for h in H})
    from scipy.sparse.csgraph import connected_components
    k, b = connected_components(np.array([[f(C.goal - C.X[i] - C.X[j]) for j in N] for i in N]))
    print("blocks of N N", [[C[N[i]] for i in np.flatnonzero(b == c)] if (b == c).sum() < 10 else int((b == c).sum()) for c in range(k)])
    from guarded_build_sets import Fields
    from m33_orders import least
    print("least direct L L H H, 12 values at most", {t: least(Fields(C.M, o), t, sorted(X), top=12) for t in itertools.product((232, 277), (232, 277, 299), (60, 100), (100, 182)) if t[0] <= t[1]})


def majorana(part="0", parts="3"):
    from core_point56 import vanishes
    C, o, X, _, N, _ = point56()
    t0, on = time.time(), sorted(X)
    f, E, W, n = C.lattice(on), C.terms(o, on, 7), {}, np.full((len(N),) * 2, 99)
    for i, a in enumerate(N):
        for j, b in enumerate(N[i:], i):
            if (i + j) % int(parts) != int(part) or not f(C.goal - C.X[a] - C.X[b]):
                continue
            for k, ms in sorted(E.coupled((a, b), top=6).items()):
                if g := [m for m in ms if not vanishes((a, b, *m), 4)]:
                    n[i, j] = n[j, i] = min(k, n[i, j])
                    W[a, b] = W.get((a, b), []) + g
                    if k >= 4:
                        break
    print("part", part, "entries with a mass", len(W), round(time.time() - t0), "s")
    if part == "0":
        eight(C, o, X, on)
    (TMP / f"majorana{part}.pkl").write_bytes(pickle.dumps((n, W)))


def eight(C, o, X, on):
    from core_point56 import vanishes
    ms = C.terms(o, on, 8).coupled((188, 210), lo=8, top=8)[8]
    m = max(ms, key=lambda m: np.prod([X[i] for i in m]))
    print("188 with 210: terms with eight values", len(ms), "| the largest", [C.c(i) for i in m], "vanishes" if vanishes((188, 210, *m), 2) else "is not seen to vanish in two orders")


def joined():
    """parts of `majorana` together: (least orders, terms)"""
    n, W = 99, {}
    for f in sorted(TMP.glob("majorana?.pkl")):
        a, b = pickle.loads(f.read_bytes())
        n, W = np.minimum(n, a), W | b
    return n, W


def ranks():
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import structural_rank
    n, _ = joined()
    print("N N, least number of values: entries", dict(sorted(Counter(n[np.triu_indices(len(n))].tolist()).items())))
    print("rank for drawn coefficients with at most 1, 2, ... 6 values:", [int(structural_rank(csr_matrix((n <= k).astype(int)))) for k in range(1, 7)], "of", len(n))


def dirac():
    from core_point56 import vanishes
    C, o, X, _, N, fields = point56()
    E, D = C.terms(o, sorted(X), 5), {}
    for t in itertools.product(fields("L+", 1), fields("Hu-", 0), N):
        if g := [m for ms in E.coupled(t, top=4).values() for m in ms if not vanishes((*t, *m), 6)]:
            D[t] = g
    for k in range(5):
        l = [(*t[:2], C[t[2]], m) for t, g in D.items() for m in g if len(m) == k]
        print("L H_u N with", k, "values:", len(l), l if k < 2 else "")
    (TMP / "dirac.pkl").write_bytes(pickle.dumps(D))


def light(x="17.5", draws="12"):
    from core_charm56 import Exact
    from core_point56 import Masses
    C, _, X, v, N, fields = point56()
    W, D, E, memo = joined()[1], pickle.loads((TMP / "dirac.pkl").read_bytes()), Exact(C.M), {}
    m = Masses(X, float(x))
    g, at, top8 = m.g, {n: i for i, n in enumerate(N)}, (46, 121, 165, 217, 257, 266, 268, 268)
    Hu, Hd, L, Hx = fields("Hu-", 0), fields("L+", 0), fields("L+", 1), fields("Hu-", 1)

    def term(f, ms, ph):
        if len(f) + len(ms) > 4:
            return ph(tuple(sorted((*f, *ms)))) * np.prod([.317 * g * X[i]**.5 for i in ms])
        k = (*f, *ms)
        if k not in memo:
            memo[k] = E(*k)
        return memo[k] * np.prod([g / (2 * np.pi) * v[i] for i in ms])
    out = {}
    for tune in ((17, 60), (292, 60), (212, 60), "60 by hand"):
        rows, H, worst = [], [], 0.
        for seed in range(int(draws)):
            r, co = np.random.default_rng(seed), {}
            ph = lambda f, co=co, r=r: co.setdefault(f, np.exp(2j * np.pi * r.random()))
            a = m.matrix((Hd, Hu), 6, ph)[0]
            if tune == "60 by hand":
                h = np.eye(4)[Hu.index(60)]
            else:
                ij, b = (Hd.index(tune[0]), Hu.index(tune[1])), a.copy()
                a[ij], b[ij] = 0, 1
                a[ij] = -np.linalg.det(a) / (np.linalg.det(b) - np.linalg.det(a))
                h = np.linalg.svd(a)[2][-1].conj()
            U = np.linalg.svd(m.matrix((L, Hx), 7, ph)[0])[0][:, 1:].conj()     # the three L that do not pair with the odd H_u
            M, Y = np.zeros((len(N),) * 2, complex), np.zeros((len(L), len(N)), complex)
            for (i, j), ms in W.items():
                M[at[i], at[j]] += sum(term((i, j), q, ph) for q in ms) * (2 if i == j else 1)
                M[at[j], at[i]] = M[at[i], at[j]]
            for i, j in itertools.product((188, 189), (210, 211)):
                M[at[i], at[j]] = M[at[j], at[i]] = term((i, j), top8, ph)
            for (l, k, n), ms in D.items():
                Y[L.index(l), at[n]] += h[Hu.index(k)] * sum(term((l, k, n), q, ph) for q in ms)
            M, y = 1.94e17 * g / .317 * M, g * U.T @ Y
            K = y @ np.linalg.solve(M, y.T)
            s = np.linalg.svd(K)[1]
            big = 1e12                                                    # control: the whole matrix with a Higgs value of 1e12 GeV, against the formula
            A = np.block([[np.zeros((3, 3)), big * y], [big * y.T, M]])
            u = np.linalg.svd(A)[1][-3:] if tune != "60 by hand" else big**2 * s
            worst = max(worst, float(np.abs(u / (big**2 * s) - 1).max()))
            six = [at[i] for i in (163, 188, 189, 210, 211, 215)]             # these feel the leftover force: no coupling to L
            own = np.setdiff1d(np.arange(len(N)), six)
            assert np.abs(M[np.ix_(six, own)]).max() == np.abs(Y[:, six]).max() == 0
            c = [f(np.linalg.svd(M[np.ix_(q, q)])[1]) for q, f in ((six, np.min), (own, np.min), (own, np.median))]
            rows.append([*(V * V * 1e9 * s), *np.linalg.svd(y)[1], *c])
            H.append(np.abs(h)**2)
        R = np.array(rows)
        q = lambda c: [float(f"{z:.1e}") for z in (c.min(), np.median(c), c.max())]
        out[str(tune)] = {k: q(c) for k, c in zip(("m3 (eV)", "m2 (eV)", "m1 (eV)", "y3", "y2", "y1", "lightest of the six N of the hidden force (GeV)", "lightest of the other 59", "median of the 59"), R.T, strict=True)}
        print("tuned entry", tune, "| share of", Hu, "in the light H_u", np.median(H, 0).round(3).tolist(), "\n  least, median, largest of", draws, "draws of the phases:", out[str(tune)], f"\n  whole matrix against the formula: {worst:.0e}", flush=True)


def rest():
    from guarded_build_sets import Fields
    from m33_orders import least
    C, o, X, _, N, _ = point56()
    h = [int(i) for i in C.a["N"] if i not in set(C.free.tolist())]
    f, F, q = C.lattice(sorted(X)), Fields(C.M, o), Counter()
    for i in h:
        q[min((n for j in h if f(C.goal - C.X[i] - C.X[j]) and (n := least(F, (i, j), sorted(X), top=10)) is not None), default=None)] += 1
    print("neutral fields that feel SO(8)", len(h), "odd", int(o[h].sum()), "| least number of values in their mass (charges)", dict(q))
    print("even neutral fields besides:", int((~o[C.free]).sum()), "; of W'' to four fields 22 massive, 13 eaten, 15 free (core-point56, R12091)")


def point60(name, x=12.):
    """a point of core_charm60.json, computed coefficients (four fields against three: k = 2.23526 g / 2 pi, 1/alpha = x): fields, values, W'' to four fields, flat directions, L H_u masses and the first derivative of them"""
    import core_third as T3
    N, inv, k4 = T3.Neutral(), {v: k for k, v in T3.NAMES.items()}, 2.23526 * (4 * np.pi / x)**.5 / 2 / np.pi
    X = {(N.find(inv[q], c), k): v for q, c, k, v in json.loads((DATA / "core_charm60.json").read_text())["points"][name]["values [multiplet, component, copy, value]"]}
    n, x = 3 * len(N.w), np.zeros(3 * len(N.w))    # x: the values
    for (i, k), v in X.items():
        x[3 * i + k] = v
    M, G, F = np.zeros((n, n)), [], np.zeros(n)
    for t, c in T3.tensors(N):
        e, c = [3 * i + k for i, k in t], c * (k4 if len(t) == 4 else 1)
        for p in range(len(e)):
            F[e[p]] += c * np.prod(x[e[:p] + e[p + 1:]])
        for p, q in itertools.permutations(range(len(e)), 2):
            M[e[p], e[q]] += c * np.prod([x[z] for k, z in enumerate(e) if k not in (p, q)])
    for r, e in T3.lines(N):
        for up in (True, False):
            d = np.zeros((len(N.w), 3))
            for i, j in e:
                p, q = (i, j) if up else (j, i)
                d[q] += T3.element(N, r, i, j) * x.reshape(-1, 3)[p]
            G.append(d.ravel())
    G += [(N.P[:, i, None] * x.reshape(-1, 3)).ravel() for i in range(N.P.shape[1])]
    orth = lambda A: (lambda s: s[0][:, s[1] > 1e-6])(np.linalg.svd(A, full_matrices=False))
    u, s, _ = np.linalg.svd(M)
    g, k = orth(np.array(G).T), int((s > 1e-5).sum())
    K = orth(u[:, k:] - g @ (g.T @ u[:, k:]))
    H, Y = np.zeros((9, 6)), np.zeros((9, 6, n))
    for l, h, a, b, c in terms60(N):
        c *= k4
        H[l, h] += c * x[a] * x[b]
        Y[l, h, a] += c * x[b]
        Y[l, h, b] += c * x[a]
    U, S, W = np.linalg.svd(H)
    return N, X, {"F": F, "mass": u[:, :k], "size": s, "gauge": g, "flat": K, "H": S, "L": U[:, 5:], "Hu": W[5], "y": np.einsum("la,lhn,h->an", U[:, 5:], Y, W[5])}


def terms60(N):
    """[(3 L + copy, 3 H_u + copy, T, Psi, coefficient)] of W: L_i T_j Psi_k,a H_a, i j k of a hidden SU(3) and a of a hidden SU(2) joined with eps; the only terms of L H_u with up to two values"""
    import core_third as T3
    from asym_planes2_tensors import C
    P, cl, a, ix = N.s["P"], N.s["cl"], T3.at(N.s, N.r), T3.index(N)
    sm = np.vstack([N.r["c"], N.r["w"]])
    pr, out = np.eye(P.shape[1]) - np.linalg.pinv(sm) @ sm, []
    for (u, i), (w, j), t, s in itertools.product(enumerate(a["L"]), enumerate(a["Hu"]), range(len(N.w)), range(len(N.w))):
        q = (P[i] + P[j]) @ pr + N.P[t]
        assert np.abs(q).max() > 1e-3 or len({cl[i], cl[j], N.cl[t]}) > 1     # no term L H_u N of three fields
        if np.abs(q + N.P[s]).max() > 1e-3 or sorted([cl[i], cl[j], N.cl[t], N.cl[s]]) != [-1, 0, 1, 2] or N.w[t][0] != 33:
            continue
        f = next(iter(ix[t]))
        sg = T3.eps((3 - ix[t][f] - ix[s][f], ix[t][f], ix[s][f])) * (1 - 2 * w)
        for c in itertools.product(range(3), repeat=4):
            e = [z for _, z in sorted(zip((int(cl[i]), int(cl[j]), int(N.cl[t]), int(N.cl[s])), c, strict=True))]
            if abs(C[tuple(e)]) > .5:
                out.append((3 * u + c[0], 3 * w + c[1], 3 * t + c[2], 3 * s + c[3], sg * C[tuple(e)]))
    return out


def name60(N, v, cut=.1):
    return {N.label((i // 3, i % 3)): round(float(z), 2) for i, z in enumerate(v) if abs(z) > cut}


def m60(name="A"):
    N, X, r = point60(name)
    y, K = r["y"], r["flat"]
    print(name, "values above 0.01:", sum(abs(v) > .01 for v in X.values()), "| largest F to four fields", f"{np.abs(r['F']).max():.0e}")
    print("neutral fields", len(y[0]), "massive", r["mass"].shape[1], "eaten", r["gauge"].shape[1], "without mass to four fields", K.shape[1])
    print("masses L H_u", r["H"].round(4).tolist(), "| light H_u", {f"H_u{i // 3}@{i % 3}": round(float(z), 2) for i, z in enumerate(r["Hu"]) if abs(z) > .01})
    u, s, w = np.linalg.svd(y @ K, full_matrices=False)
    print("coupling of the four light L and the light H_u to neutral fields: eaten (control, must be 0)", f"{np.abs(y @ r['gauge']).max():.0e}", "| massive", f"{np.abs(y @ r['mass']).max():.0e}", "| without mass", s.round(3).tolist())
    q = (4 * np.pi / 12)**.5 * s
    print("  Yukawa at 1/alpha 12:", q.round(2).tolist(), "| mass with 174 GeV:", (q * V).round(0).tolist(), "GeV | M that would give 0.05 eV:", [f"{(z * V)**2 / 5e-11:.0e}" for z in q if z > .01], "| see-saw with M = 1e11 GeV (eV):", [float(f"{(z * V)**2 / 1e11 * 1e9:.1g}") for z in q])
    for i in range(4):
        print("  light L", {f"L{q // 3}@{q % 3}": round(float(z), 2) for q, z in enumerate(r["L"] @ u[:, i]) if abs(z) > .05}, "| partner", name60(N, K @ w[i]) if s[i] > 1e-6 else None)


def m60mass(name="A"):
    import core_third as T3
    N, X, r = point60(name)
    t0, W, K = time.time(), T3.Weigh(N, X, 12), r["flat"]
    _, s, w = np.linalg.svd(r["y"] @ K, full_matrices=False)
    A = sorted({i for k in range(4) if s[k] > 1e-6 for i in np.flatnonzero(np.abs(K @ w[k]) > .1)})
    f, lab = lambda i: (N.w[i // 3][1], i % 3), lambda i: N.label((i // 3, i % 3))
    ok, b, _ = T3.baryon(N, [k for k, v in X.items() if abs(v) > .01])
    print("partners", [lab(i) for i in A], "| baryon number exact", ok, ", of the partners", {abs(round(float(N.P[i // 3] @ b), 2)) for i in A})
    print("mass between partners, up to 12 values:", {(lab(i), lab(j)): z for i, j in itertools.combinations_with_replacement(A, 2) if (z := W(f(i), f(j)))})
    R = [(z[0], f"{T3.scale(z, 12.):.0e} GeV", lab(i), lab(j), round(float(K[j] @ K[j]), 2)) for i in A for j in range(len(K)) if (z := W(f(i), f(j)))]
    for tag, l in (("a neutral field already massive", [q for q in R if q[4] < .005]), ("a field without mass (its share last)", [q for q in R if q[4] >= .005])):
        print("partner with", tag, ": orders", dict(sorted(Counter(q[0] for q in l).items())), "| lowest order, largest first", sorted(l, key=lambda q: (q[0], -float(q[1][:-4])))[:4], round(time.time() - t0), "s", flush=True)
    a = T3.at(N.s, N.r)
    c = int(np.argmax(np.abs(r["Hu"])))
    h, L = (a["Hu"][c // 3], c % 3), [(a["L"][q // 3], q % 3) for q in range(9) if np.abs(r["L"][q]).max() > .1]
    print("L L H_u H_u by charges, up to 12 values: orders", dict(Counter(z and z[0] for p, q in itertools.combinations_with_replacement(L, 2) for z in [W(p, q, h, h)])), "(None: no term)", round(time.time() - t0), "s")


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    {k: globals()[k] for k in ("hand", "allowed", "majorana", "ranks", "dirac", "light", "rest", "m60", "m60mass")}[sys.argv[1]](*sys.argv[2:])

# ruff: noqa: E501, E741
r"""M56 with field 25 on: top, charm and up on three steps (report build-stairs56.md)

links    A: every term of W to four fields that decides whether 25 can be on, with its exact coefficient; the programme again with the exact zeros taken out
wide     C: the parities with the three extra d pairs even: which pass the charge filters (one heavy up, only our forces, every extra pair with a mass)
small [NEED]   B: the 192 good parities with 25 small: its terms may be balanced by terms of five and six fields, every other lone term stays forbidden
coefficients   guard against false values: every four-field coefficient used here
free [DEG]     B again with the terms of 25 left alone: what would have to balance them
induced [TOP]  B: the products that can balance it, exact zeros left out
tied [TOP] [F|all] [COST] [EQ Y]   B: a full set where one of them is on
pairing N OFF  C: the same with the values off that make the Higgs of the top heavy, and X25 small
natural        C: the same question for the six parities with 25 on, and the least size of 25
vacuum LINE [X25]   C: point, masses, forces, proton and family matrices of the LINE-th stored set of `joint`
joint A B [DEG]   the programme of core_point56 for the parities A to B - 1 of them with 25 on: D = 0, no lone F term to DEG fields (terms that vanish exactly left out), only our forces, a mass for every extra pair, Higgs 182
Run: PYTHONPATH=../../../src:. CORE_DATA=<folder with the stored data> python build_stairs56.py <command>
"""
import itertools
import json
import os
import sys
import time
from collections import Counter
from functools import lru_cache
from pathlib import Path

import numpy as np
from core_charm56 import Case, Exact
from scipy.optimize import linprog

T0 = time.time()
TMP = Path(os.environ.get("CORE_TMP", "/tmp"))


def stored(name):
    """a file of CORE_TMP, or the copy in data/build_stairs56.json"""
    f, d = TMP / name, Path(__file__).resolve().parents[1] / "data" / "build_stairs56.json"
    if f.exists():
        return [json.loads(x) for x in open(f)] if name.endswith("l") else json.load(open(f))
    return json.load(open(d))["sets" if name.endswith("l") else "parities with the extra d even, good by charges"]


def say(*x):
    print(f"[{time.time() - T0:.0f} s]", *x, flush=True)


@lru_cache(None)
def parity(which="odd"):
    """[(z, o)] one parity for each set of even neutral fields: odd = the 192 good ones, even = those with the extra d pairs even; kept in CORE_TMP."""
    C, f = Case(), TMP / "stairs56_parities.json"
    if not f.exists():
        P = C.parities()
        ev = [q for q in P if not q[0][C.a["~d"]].any()]
        say("parities", len(P), "extra d even", len(ev))
        json.dump({"odd": [v[0][1] for v in C.classes(C.good()[1]).values()], "even": [v[0][1] for v in C.classes(ev).values()]}, open(f, "w"))
    q = {tuple(z): o for o, z in C.parities()}
    return C, [(z, q[tuple(z)]) for z in json.load(open(f))[which]]


def clean(W, X, tol=1e-9):
    """Terms of the F equations of a programme whose exact coefficient is zero: {field: [monomials]}."""
    return {k: z for k, ms in W.F.items() if (z := [m for m in ms if abs(X(k, *m)) < tol])}


def links():
    C, P = parity("odd")
    X, o = Exact(C.M), P[0][1]
    say("classes", len(P), "with the extra d even", len(parity("even")[1]))
    W = C.few(o)
    say("even neutral fields", len(W.C), "F equations", len(W.F), "terms", sum(len(m) for m in W.F.values()))
    z = clean(W, X)
    say("terms allowed by charge with coefficient zero:", sum(map(len, z.values())), z)
    for t in ((25, 295, 308), (103, 111, 164, 198), (103, 111, 165, 199), (67, 186, 302), (103, 162, 293), (26, 287, 302)):
        print("   ", [C[i] for i in t], f"|C| = {abs(X(*t)):.5f}")
    print("terms with 25:", sorted({tuple(sorted((k, *m))) for k, ms in W.F.items() for m in ms if 25 in (k, *m)}))


def programme(o=None, deg=4, small=(), on=(25,), off=(), needs=(), h=182, floor=.01, only=None, clash=True):
    """Programme of core_point56 with the parity o (None: the one of core-m56).  small: values whose terms may be balanced by any longer term of the programme."""
    import core_point56 as C56
    from core_point56 import CAP, Few, Programme, base, vanishes
    from guarded_build_sets import Fields, kinds
    from guarded_build_window import partner
    C, T, al, cl, sg, o0 = base()
    if o is not None and not (o == o0).all():
        q = C, T, al, cl, sg, o
        C56.base = lambda: q
    o = C56.base()[-1]
    if deg == 6 and o is o0:
        F = C56.fterms()
    else:
        E, F = [int(i) for i in C.free if not o[i]], {}
        for ms in C.terms(o, E, deg).coupled((), lo=3, top=deg).values():
            for m in ms:
                if not vanishes(m, 6):
                    for k in set(m):
                        r = list(m)
                        r.remove(k)
                        F.setdefault(k, []).append((tuple(r), len(r)))

    class P(Programme):
        def __init__(self):
            self.Ca, self.o, self.fields = C, o, Fields(C.M, o)
            Few.__init__(self, C.M, self.fields, o, [C.d4], deg=2, floor=floor, off=off, clash=clash)
            self.long = {k: [(m, n) for m, n in l if set(m) <= set(self.C)] for k, l in F.items()}
            for l in self.long.values():
                for m, n in l:
                    if n < 4:
                        self.alone(m, self.others(m, n, l))
            for x in needs:
                self.need(x)
            for x in on:
                self.add({self.at[x]: 1}, 1, np.inf)
            self.kinds, self.memo, self.done = [], {}, set()
            for nm, y, q, R, K in kinds(C.M, o):
                R = [a for a in R if a != partner(C.M, h)]
                if R and K and (only is None or f"{nm} {y:g}" in only):
                    self.kinds.append((nm, y, q, *((K, R) if len(R) > len(K) else (R, K)), CAP[f"{nm} {y:g}"]))

        def others(self, m, n, l):
            return [a for a, b in l if b <= n or set(m) & set(small)]

        def lone(self, on):
            s, out = set(on), []
            for k, l in self.long.items():
                a = [(m, n) for m, n in l if set(m) <= s]
                for m, n in a:
                    if not any(x != m for x in self.others(m, n, a)):
                        out.append((k, m, n))
            return out

        def alone(self, m, ms):                                        # `run` asks with degree <= n: put the longer ones back for the small values
            if set(m) & set(small):
                ms = set(ms) | {a for l in self.long.values() if any(x == m for x, _ in l) for a, _ in l if len(a) >= len(m)} if ms else ms
            super().alone(m, ms)
    return P()


def show(r, C):
    if "X" in r:
        say("   values", len(r["X"]), [C.c(i) for i in sorted(r["X"])])
    say("   ", {k: v for k, v in r.items() if k != "X"})


def small(deg="6", what="F"):
    P = programme(deg=int(deg), small=(25,), only=[] if what == "F" else None)
    say("fields", len(P.C), "F equations", len(P.long), "terms by values", {n: sum(1 for l in P.long.values() for _, k in l if k == n) for n in range(2, 6)})
    for x in (295, 308, 121, 122, 166, 167, 258, 259, 260, 261, 25):
        print("   F of", P.Ca.c(x), {n: [[P.Ca.c(i) for i in m] for m, k in P.long.get(x, []) if k == n][:8] for n in range(2, 6)}, {n: sum(k == n for _, k in P.long.get(x, [])) for n in range(2, 6)})
    show(P.run(tmax=400, limit=100), P.Ca)


def coefficients():
    """every four-field term used here: its picture-change coefficient is not zero (guard of build_steps.lam), its size against N4 = 3.1611 = |lambda| / pi, and the second program (Tree.pieces of core_ratio56)"""
    from core_point56 import base, vanishes
    C = base()[0]
    X, a, out = Exact(C.M), C.a, []
    q = X.q
    R = q.R
    T = C.terms(np.zeros(len(C.M.P), bool), a["N"], 3)
    w = [(nm, (*t, *m)) for nm, A, B, H in (("up", "Q+", "u", "Hu-"), ("down", "Q-", "d", "L+"), ("lepton", "L-", "e", "L+")) for t in itertools.product(a[A], a[B], a[H]) for ms in T.coupled(t, lo=1, top=1).values() for m in ms]
    w += [("neutral", m) for m in C.terms(np.zeros(len(C.M.P), bool), [int(i) for i in C.free], 4).coupled((), lo=4, top=4).get(4, [])]
    for nm, t in w:
        t = [int(i) for i in t]
        dh = C.M.h[t].sum(0)
        k, need = int(np.argmax(dh)), -q.s.q[t].sum(0)
        g = max([abs(q.C[k, r]) for r in range(len(R)) if np.abs(R[r] - need).max() < 1e-6], default=0.)
        out.append((nm, t, g, 2 * abs(X(*t)), vanishes(t, 6)))
    say("four-field terms", Counter(x[0] for x in out), "| least picture-change coefficient", {n: round(min(x[2] for x in out if x[0] == n), 4) for n in {x[0] for x in out}})
    say("|lambda| / pi, second program says zero", Counter((x[0], round(x[3], 3), x[4]) for x in out))
    say("Q u H 25", [x for x in out if x[0] == "up" and x[1][-1] == 25])


def free(deg="6", what="F", cost="-1"):
    """as `small`, but the terms with 25 may stand alone (balanced by a term of any length): is there a set, what must balance, and what the least terms that can do it are"""
    from core_point56 import base
    P = programme(deg=int(deg), small=(25,), only=[] if what == "F" else None)
    C, *_, o = base()
    P.rows, P.lo, P.hi, n0 = [], [], [], P.nv                              # built again without the rows of 25
    from core_point56 import Few
    long, P.y, P.nv = P.long, {}, 2 * P.n
    Few.__init__(P, C.M, P.fields, o, [C.d4], deg=2)
    P.long = {k: [(m, n) for m, n in l if 25 not in m] for k, l in long.items()}
    for l in P.long.values():
        for m, n in l:
            if n < 4:
                P.alone(m, [a for a, b in l if b <= n])
    P.add({P.at[25]: 1}, 1, np.inf)
    r = P.run(cost=float(cost), tmax=480, limit=100, say=False)
    show(r, C)
    say("rows", len(P.rows), n0)
    if "X" in r:
        import core_zeros56 as Z
        on, t, bal = sorted(r["X"]), Z.Test(), []
        T = C.terms(o, [i for i in on if i != 25], 9)
        for k, l in long.items():
            for m, _ in l:
                if 25 in m and set(m) <= set(on):
                    print("   F of", C.c(k), "has", [C.c(i) for i in m], "| others to four fields", [a for a, b in l if b < 4 and a != m and set(a) <= set(on)], "| longer terms without 25, by values", {d: len(z) for d, z in T.coupled((k,), lo=2, top=9).items() if z})
                    bal += [(k, m) for z in T.coupled((k,), lo=4, top=9).values() for m in z if t((k, *m)) == "not zero"]
        say("balance of the terms with 25, not zero:", len(bal), [(C.c(k), [C.c(i) for i in m]) for k, m in bal])
        t.keep()
        with open(TMP / "stairs56_joint.jsonl", "a") as g:
            g.write(json.dumps({"n": "good", "z": None, "what": "free " + what, "X": r["X"], "balance": bal}) + "\n")


def induced(top="8", most="40"):
    """B: which products of the 50 even neutral fields (25 left out) can balance 25 x 309 in F of 294 (or 25 x 294 in F of 309): all of them to `top` values, exact zeros marked (tests of core_zeros56)"""
    import core_zeros56 as Z
    from core_point56 import base
    C, *_, o = base()
    E, t = [int(i) for i in C.free if not o[i] and i != 25], Z.Test()
    T = C.terms(o, E, int(top))
    say("fields", len(E))
    out = {}
    for x, y in ((294, 309), (309, 294)):
        for n, ms in T.coupled((x,), lo=2, top=int(top)).items():
            ms = [m for m in ms if y not in m]                          # y on: the term must hold with 25 y in the same equation
            r = [(m, t((x, *m))) for m in ms[:int(most)]]
            out[x, n] = [m for m, z in r if z == "not zero"]
            say("F of", C.c(x), "balance of 25 x", C.c(y), "| values", n, "terms", len(ms), "tested", len(r), "not zero", len(out[x, n]), [[C.c(i) for i in m] for m in out[x, n][:3]])
    t.keep()
    json.dump({f"{a} {b}": v for (a, b), v in out.items()}, open(TMP / "stairs56_induced.json", "w"))


def tied(top="7", what="all", cost="-1", eq="309", y="294", clash="1"):
    """B: a set with 25 and y on where a product of `top` values or fewer, not zero, balances 25 x y in F of eq (309 and 294 or the reverse): D = 0, no other lone F term to six fields, only our forces, every extra pair heavy"""
    from core_point56 import Few, base
    P, L = programme(deg=6, small=(25,), only=[] if what == "F" else None, clash=clash == "1"), json.load(open(TMP / "stairs56_induced.json"))
    need = [tuple(m) for k, v in L.items() if k.split()[0] == eq and int(k.split()[1]) <= int(top) for m in v]
    C, *_, o = base()
    long, P.y, P.nv, P.rows, P.lo, P.hi = P.long, {}, 2 * P.n, [], [], []
    Few.__init__(P, C.M, P.fields, o, [C.d4], deg=2, clash=clash == "1")
    P.long = {k: [(m, n) for m, n in l if not (k == int(eq) and 25 in m)] for k, l in long.items()}
    for l in P.long.values():
        for m, n in l:
            if n < 4:
                P.alone(m, [a for a, b in l if b <= n])
    for x in (25, int(y)):
        P.add({P.at[x]: 1}, 1, np.inf)
    P.need(need)
    say("products that can balance", len(need), "kinds of pairs", len(P.kinds))
    r = P.run(cost=float(cost), tmax=420, limit=100)
    show(r, C)
    if "X" in r:
        on = set(r["X"])
        say("balance:", [[C.c(i) for i in m] for m in need if set(m) <= on])
        with open(TMP / "stairs56_joint.jsonl", "a") as g:
            g.write(json.dumps({"n": "good", "z": None, "what": "tied " + what, "X": r["X"], "balance": [m for m in need if set(m) <= on]}) + "\n")


def vacuum(line, x25="0.01", seeds="6"):
    """C: a stored set of `joint` with every pair heavy: point with D = F = 0 (W to four fields, exact), masses, forces, proton, and the matrices of Q u H, Q d H, L e H with their exact coefficients to one value; longer terms counted"""
    from core_charm56 import ETA, G0, Exact, Point
    from core_m56 import forces, proton, spectrum, string
    from core_point56 import base, vanishes
    from guarded_build_window import partner
    q = stored("stairs56_joint.jsonl")[int(line)]
    C = base()[0]
    M, r = string(51)
    good = q["z"] is None                                                # the parity of core-m56: 25 is not solved for, it follows from the others
    o = base()[-1] if good else {tuple(z): o for o, z in C.parities()}[tuple(q["z"])]
    on, E = sorted(set(map(int, q["X"])) - ({25} if good else set())), [int(i) for i in C.free if not o[i]]
    p, best = Point(C, Exact(C.M), o, on, E, E), None
    say("parity", q["n"], "|", q["what"], "| values", len(on), [C.c(i) for i in on], "| F equations", len(p.F), "rank of D", len(p.H))
    X0 = np.array([q["X"][str(i)] for i in on])

    def start(s):                                                       # near the sizes of the programme
        f = np.sqrt(X0) * np.exp(2j * np.pi * np.random.default_rng(s).random(len(on)))
        return np.r_[f.real, f.imag] if good else None
    for s in range(int(seeds)):
        e, v = p.solve(None if good else {25: float(x25)}, seed=s, start=start(s))
        x = v[:p.k]**2 + v[p.k:]**2
        say("   seed", s, f"violation {e:.0e} least X {x.min():.1e} largest {x.max():.2f}")
        if e < 1e-24 and x.min() > 1e-6 and (best is None or x.max() < best[1].max()):
            best = v, x
    if best is None:
        return
    v, x = best
    z = np.zeros(len(C.M.P), complex)
    z[on] = v[:p.k] + 1j * v[p.k:]
    D = max(np.abs(C.G.U @ (C.M.P.T @ abs(z)**2) + C.G.U @ C.G.anom / 12).max(), max(abs(z.conj() @ m @ z) for m in C.G.E.values()))
    X = dict(zip(on, x.tolist(), strict=True))
    say("D of the whole hidden group", f"{D:.0e}", "forces left", C.G.left(z)[0], "X", {C.c(k): round(a, 4) for k, a in X.items()})
    if good:
        l = {i: .317 * G0 * x**.5 for i, x in X.items()}
        w = [float(np.prod([l[i] for i in m]) / l[309]) for k, m in q["balance"] if all(i in l for i in m)]
        s25 = float(np.sqrt(np.sum(np.square(w))))
        say("factor of every value", {C.c(i): round(a, 3) for i, a in l.items()})
        say("products that fix 25", len(w), "sizes", [f"{a:.1e}" for a in w], "| 25 as a factor (coefficients of size 1, sum in quadrature)", f"{s25:.2e}", "| charm step y / g =", f"{1.58057 * ETA * s25 / .317 / G0:.2e}")
        X[25], p.ix[25] = (s25 / .317 / G0)**2, len(on)
        on, v = [*on, 25], np.r_[v[:p.k], X[25]**.5, v[p.k:], 0.]
        p.k += 1
        x25 = X[25]
    S = spectrum(M, o, X, partner(M, 182), top=6, x=19., deep=12)
    say("orders", {f"{a} {b:g} {'odd' if w else 'even'}": [e[0] for e in l] for a, b, w, l in S}, "lightest", f"{min((e[1] for *_, l in S for e in l if e[1]), default=0):.1e} GeV")
    say("miss of the forces", {m: min(round(forces(S, r["kY"], float(m), a), 2) for a in np.arange(12., 26., .5)) for m in ("1e7", "1e9", "1e11")}, "proton", proton(M, o, X, partner(M, 182), x=19., top=6, S=S))
    c, a = v[:p.k] + 1j * v[p.k:], C.a
    T = C.terms(o, on, 4)
    odd = lambda k: [int(i) for i in a[k] if o[i]]                       # noqa: E731
    even = lambda k: [int(i) for i in a[k] if not o[i]]                  # noqa: E731
    for nm, A, B, HH in (("up", odd("Q+"), odd("u"), even("Hu-")), ("down", odd("Q-"), odd("d"), even("L+")), ("lepton", odd("L-"), odd("e"), even("L+"))):
        for h in HH:
            Y = np.array([[abs(sum(p.W(i, j, h, *m) * ETA**len(m) * np.prod([c[p.ix[k]] for k in m]) for ms in T.coupled((i, j, h), top=1).values() for m in ms)) for j in B] for i in A])
            n = Counter((len(m), "zero" if vanishes((i, j, h, *m), 3) else "not zero") for i in A for j in B for l, ms in T.coupled((i, j, h), lo=2, top=4).items() for m in ms)
            print("  ", nm, "Higgs", C.c(h), "rows", A, "columns", B, "| y / g", np.round(Y, 4).tolist(), "| singular", np.round(np.linalg.svd(Y, compute_uv=False), 4).tolist(), "| longer terms", dict(n), flush=True)
    say("Higgs mass matrix: exact to two values, longer terms counted")
    Hu, Hd = even("Hu-"), even("L+")
    mu, nl = np.zeros((len(Hu), len(Hd)), complex), {}
    for i, j in np.ndindex(mu.shape):
        for ms in T.coupled((Hu[i], Hd[j]), lo=1, top=4).values():
            for m in ms:
                if len(m) < 3:
                    mu[i, j] += p.W(Hu[i], Hd[j], *m) * ETA**(len(m) - 1) * np.prod([c[p.ix[k]] for k in m])
                elif not vanishes((Hu[i], Hd[j], *m), 3):
                    nl[C.c(Hu[i]), C.c(Hd[j]), len(m)] = nl.get((C.c(Hu[i]), C.c(Hd[j]), len(m)), 0) + 1
    say("rows", [C.c(i) for i in Hu], "columns", [C.c(j) for j in Hd], np.round(abs(mu), 4).tolist(), "rank", np.linalg.matrix_rank(mu, tol=1e-9), "singular", np.round(np.linalg.svd(mu, compute_uv=False), 5).tolist(), "longer", nl)
    U, s, V = np.linalg.svd(mu)
    todo = [("nothing moved by hand", None, U[:, -1].conj(), V[-1].conj(), s)] if s[-1] < 1e-9 else []
    for i, j in np.ndindex(mu.shape):                                   # one entry moved by hand until one pair is light
        A0, A1 = mu.copy(), mu.copy()
        A0[i, j], A1[i, j] = 0, 1
        d0 = np.linalg.det(A0)
        d1 = np.linalg.det(A1) - d0
        if abs(d1) < 1e-9:
            continue
        A0[i, j] = -d0 / d1
        U, s, V = np.linalg.svd(A0)
        todo.append((f"entry {C.c(Hu[i])} {C.c(Hd[j])} from {abs(mu[i, j]):.5f}", f"to {abs(A0[i, j]):.5f}", U[:, -1].conj(), V[-1].conj(), s))
    for lab, to, hu, hd, s in todo[:1] if todo and todo[0][1] is None else todo:
        sv = {}
        for nm, A, B, HH, h in (("up", odd("Q+"), odd("u"), Hu, hu), ("down", odd("Q-"), odd("d"), Hd, hd), ("lepton", odd("L-"), odd("e"), Hd, hd)):
            Y = np.array([[sum(h[n] * p.W(x, y, H, *m) * ETA**len(m) * np.prod([c[p.ix[k]] for k in m]) for n, H in enumerate(HH) for ms in T.coupled((x, y, H), top=1).values() for m in ms) for y in B] for x in A])
            u, w, _ = np.linalg.svd(Y)
            sv[nm] = np.round(w, 5).tolist()
            if nm != "lepton":
                sv[nm, "share of the third Q in the heaviest"] = round(float(abs(u[2, 0])**2), 4)
        print("  ", lab, to or "", "| light H_u", dict(zip(Hu, np.round(abs(hu), 4).tolist(), strict=True)), "H_d", dict(zip(Hd, np.round(abs(hd), 4).tolist(), strict=True)), "| next pair", round(s[-2], 4), "|", sv, flush=True)
    say("Higgs mass, least number of values by charges, to 24", {(C.c(i), C.c(j)): (m := C.least(on, [i, j], 24)) and sum(m.values()) for i in Hu for j in Hd})
    for h in (182, 183):
        say("third step, Higgs", C.c(h), "least number of values by charges", {(i, j): C.least(on, [i, j, h], 24) for i in odd("Q+") for j in odd("u") if i != 270})
    r = lambda i, s: linprog(np.eye(len(on))[on.index(i)] * s, A_eq=p.H, b_eq=p.b, bounds=[(1e-6, None)] * len(on)) if not good else None   # noqa: E731, B023
    if not good:
        say("D = 0 alone: free sizes", len(on) - len(p.H), "range of X25", [float(q.x[on.index(25)]) if (q := r(25, s)).status == 0 else "no limit" for s in (1, -1)], "least X", {C.c(i): round(float(r(i, 1).x[on.index(i)]), 4) for i in on if r(i, 1).x[on.index(i)] > 1e-4})
        say("F equations", {C.c(k): [[C.c(i) for i in m] for ms in p.T.coupled((k,), top=3).values() for m in ms] for k in E if p.T.coupled((k,), top=3)})
    G = {C.c(k): z for k in E if (z := {d: g for d, t in T.coupled((k,), lo=4, top=4).items() if (g := sum(not vanishes((k, *m), 6) for m in t))})}
    say("F equations with terms of four values that are not zero", G)
    say("one value: y / g = 1.5806 g / 2 pi sqrt X =", round(1.58057 * ETA * float(x25)**.5, 5), "; g", round(G0, 4))


def joint(a="0", b="18", deg="4"):
    from core_point56 import base
    zs = stored("stairs56_wide.json")
    q = {tuple(z): o for o, z in base()[0].parities()}
    for n in range(int(a), min(int(b), len(zs))):
        o = q[tuple(zs[n])]
        for what, only, clash, on in (("F and forces, 25 on", [], True, (25,)), ("the same, two components of a hidden multiplet may be on", [], False, (25,)), ("the same with 25 free", [], False, ()), ("and every extra pair heavy, 25 on", None, True, (25,))):
            P = programme(o, int(deg), only=only, clash=clash, on=on)
            r = P.run(tmax=150, limit=60, say=False)
            say("parity", n, "fields", len(P.C), "extra L odd", int(o[P.Ca.a["Hu-"]].sum()), what, "|", {k: v for k, v in r.items() if k != "X"}, len(r.get("X", [])))
            if "X" in r and on:
                with open(TMP / "stairs56_joint.jsonl", "a") as g:
                    g.write(json.dumps({"n": n, "z": zs[n], "what": what, "X": r["X"]}) + "\n")
            if "none" in r["answer"] and not clash:
                break


def pairing(n="13", off="135", cost="-1", more="", small="1e-3"):
    """C, the pairing of the heavy down: the first-order masses of the Higgs 182 and 183 of one parity, and the programme with their values off"""
    from core_point56 import base
    C = base()[0]
    z = stored("stairs56_wide.json")[int(n)]
    o = {tuple(z): o for o, z in C.parities()}[tuple(z)]
    E = [int(i) for i in C.free if not o[i]]
    T, a = C.terms(o, E, 2), C.a
    for h in a["Hu-"]:
        for d in a["L+"]:
            if not o[h] and not o[d] and (m := T.coupled((int(h), int(d)), top=2)):
                print("   Higgs mass", C.c(h), C.c(d), {k: [[C.c(i) for i in x] for x in v] for k, v in m.items()})
    P = programme(o, 4, on=(25, *map(int, more.split())), off=tuple(map(int, off.split())), floor=1e-3)
    P.add({P.n + P.at[25]: 1}, 0, float(small))                         # the size that the charm asks for: X25 about 3e-4
    r = P.run(cost=float(cost), tmax=240, limit=60)
    show(r, C)
    if "X" in r:
        with open(TMP / "stairs56_joint.jsonl", "a") as g:
            g.write(json.dumps({"n": int(n), "z": z, "what": f"every extra pair heavy, 25 on, off {off}", "X": r["X"]}) + "\n")


def natural(ns="3 4 8 12 13 17"):
    """C: for each parity that allows 25 on, the values that give a first-order mass to 182 or 183 switched off (one Higgs pair of the top then has no first-order mass): is 25 allowed, and how small?"""
    from core_point56 import base
    C = base()[0]
    zs, q = stored("stairs56_wide.json"), {tuple(z): o for o, z in base()[0].parities()}
    for n in map(int, ns.split()):
        o = q[tuple(zs[n])]
        T, a = C.terms(o, [int(i) for i in C.free if not o[i]], 1), C.a
        off = tuple(sorted({m[0] for h in (182, 183) for d in a["L+"] if not o[d] for ms in T.coupled((h, int(d)), lo=1, top=1).values() for m in ms}))
        for lab, x in (("free", ()), ("off", off)):
            res = []
            for small in (1e-3, .03, .3, 6.):
                P = programme(o, 4, on=(25,), off=x, floor=1e-3, only=[])
                P.add({P.n + P.at[25]: 1}, 0, small)
                r = P.run(tmax=40, limit=30, say=False)
                res.append((small, r["answer"]))
                if "X" in r:
                    break
            say("parity", n, "values that weigh the Higgs of the top", [C.c(i) for i in off], lab, "| largest X25 allowed: answer", res)


def wide():
    from low_ky_pass import left
    from m43_shift_screen import rule
    from sixth_lattices_parity import neutral_doublets
    from sixth_susy_parity import Even, pairs
    C = Case()
    M, a, seen, out, c = C.M, C.a, {}, [], Counter()
    known = np.concatenate([a[k] for k in ("Q+", "u", "d", "~d", "L+", "e", "Hu-")])
    for o, z in C.parities():
        if not o[a["~d"]].any():
            seen.setdefault((tuple(C.free[~o[C.free]].tolist()), o[known].tobytes()), (o, z))
    say("different", len(seen), "sets of even neutral fields", len({k[0] for k in seen}))
    best = {}
    for (k, _), (o, z) in seen.items():
        r = rule(M, o)
        if r != "one":
            c["heavy up:", str(r)] += 1
            continue
        v = Even(M, o, [])
        if not len(v.p) or not v.solvable():
            c["no D = 0"] += 1
            continue
        v = v.prepare()
        q = (len(left(v)[1]) if hasattr(left(v)[1], "__len__") else int(left(v)[1]), int(sum(x[3] for x in pairs(v, o) + neutral_doublets(v, o))))
        c["forces of more by charges, pairs without mass", q] += 1
        if not any(q):
            best.setdefault(k, []).append(z)
            out.append({"z": z, "even": len(k)})
    for x in c.items():
        print("   ", *x)
    say("good", len(out), "sets", len(best), {len(k) for k in best})
    json.dump([v[0] for v in best.values()], open(TMP / "stairs56_wide.json", "w"))


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])

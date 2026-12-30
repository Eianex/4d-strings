# ruff: noqa: E501, E741
r"""CORE-71: do charges and families of step three come from the two parts of the operation ?  (report core-fourth.md, R12100 to R12119)

g = turn (1,1,2)/6 of the right side with one left shift V.  Its order-3 part alone, g^2, is a string of its own: turn (1,1,1)/3, shift 2V, the same left lattice.
Net number = left-handed fields of a kind minus their mirrors, counted with colour, weak force and Y of the string of g.

hand             : index traces of the turn; the rule N(g) = N(g^2) / 2 + D; k_Y of the usual unified patterns
scan OUT         : the 473 stored strings (vectors V and Y of core_rung.json)
named            : the ten strings with a name, M56 and daughter 110
twins            : M56 and M38: the first-order terms and their images under the two broken roots
lists DIR OUT [NAME ...] [least] : control, every three-family reading with k_Y <= 6 of the lists NAME.one.zero/.v/.s made by core_direct.py and sixth_lattices_scan.cpp (cap 6, all places)
control JSON ... : tables of the control and the short records (needs JSON with suffix .scan = output of scan)
tally OUT ...    : tables of the report
Run: PYTHONPATH=../../../src:. CORE_DATA=<folder with the stored data> python core_fourth.py <command>
"""
import itertools
import json
import os
import sys
from collections import Counter
from pathlib import Path

import numpy as np

DATA = Path(os.environ.get("CORE_DATA", Path(__file__).resolve().parent.parent / "data"))
KINDS = {"Q": (1, 0, 1, 1), "u": (0, 1, 0, -4), "d": (0, 1, 0, 2), "L": (0, 0, 1, -3), "e": (0, 0, 0, 6)}
# (colour, colour, weak, 6Y) of possible broken forces: fourth colour, u-d boson, SU(5), others
ROOTS = {"LQ": (1, 0, 0, 4), "WR": (0, 0, 0, 6), "X": (1, 0, 1, -5), "QL": (1, 0, 1, 1), "HL": (0, 0, 1, 3), "D": (1, 0, 0, -2)}


def hand():
    ang = np.array([1, 1, -2]) / 6
    for k in range(1, 6):
        z = np.exp(2j * np.pi * k * ang)
        print(f"g^{k}: hand trace of the three planes, sum e(k a) - c.c. = {(z.sum() - z.conj().sum()).imag:+.6f} i ; product of 2 sin = {np.prod(2 * np.sin(np.pi * k * ang)):+.6f}")
    from math import gcd
    n = Counter(6 // gcd(gcd(a, b), 6) for a in range(6) for b in range(6))
    print("pairs (class, inserted power) by the order of what they generate:", dict(n), "-> net number = [N of g^2] x 3/6 + (24 pairs of order 6)/6; the 3 pairs of order 2 give zero")
    # least length of Y that sees given broken roots: 2 Y^2 = k_Y
    print("k_Y inside SU(4) x SU(2)_R: 2 x [(2/3)^2 / (4/3) + 1^2 / 2] =", 2 * ((2 / 3)**2 / (4 / 3) + 1 / 2))
    print("inside SU(5): 2 x (5/6)^2 / (2 - 2/3 - 1/2) =", 2 * (5 / 6)**2 / (2 - 2 / 3 - 1 / 2))
    # SU(3)^3: Y = -1/3 (weights): Y = T8L-like + T3R + T8R-like ; from the roots (1,2,1/2) of SU(3)_L and (1,1,1) + (1,1,0 or 1) of SU(3)_R
    print("inside SU(3) x SU(3)_L x SU(3)_R: SU(3)_L part 2 x (1/2)^2 / (2 - 1/2) =", 2 * (1 / 2)**2 / 1.5, "; SU(3)_R part, simple roots with Y = 1, 0: 2 x 2/3 =", 2 * float(np.array([1, 0]) @ np.linalg.inv([[2, -1], [-1, 2]]) @ np.array([1, 0])))


def tab(P, c, w, Y):
    return np.c_[np.round(P @ c.T).astype(int), np.round(P @ w).astype(int), np.round(6 * P @ Y, 2) + 0.]


def many(x, k, f=None):
    m = (np.abs(x - np.array(k)) < .02).all(1)
    return int(m.sum() if f is None else f[m].sum())


def netn(x, k, f=None):
    o = (k[1], k[0], k[2], -k[3])
    return many(x, k, f) - many(x, o, f)


def where(F, c, w, Y):
    """Simple factors of the forces F that hold colour, weak force and pieces of Y (2 Y^2 of each piece)."""
    from nosusy_z3_class import algebra
    ap = algebra(F)
    pr = [np.linalg.pinv(s) @ s for _, s in ap]
    fac = lambda v: next(j for j, q in enumerate(pr) if np.linalg.norm(q @ v) > 1e-5)                     # noqa: E731
    jc, jw = fac(c[0]), fac(w)
    part = [round(2 * float((q @ Y) @ (q @ Y)), 4) for q in pr]
    return {"forces g2": 22 + len(F), "group g2": "+".join(sorted(n for n, _ in ap)), "colour in": ap[jc][0], "weak in": ap[jw][0], "same factor": jc == jw,
            "Y in factors": [[ap[j][0], ("c" if j == jc else "") + ("w" if j == jw else ""), q] for j, q in enumerate(part) if q > 1e-3 or j in (jc, jw)], "Y inside": round(sum(part) / (2 * float(Y @ Y)), 4)}


def one(L, i, Y, place=None):
    """place = indices of colour and weak factor, or None: every place where the net numbers are 3 of each."""
    import core_direct as D
    import core_rung as R
    from nosusy_z3_class import algebra
    x, ch = D.chirals(L, i)
    al = algebra(D.gauge(L, x))
    P, K = np.array([z[0] for z in ch]), np.array([z[1] for z in ch])
    hits = []
    for ic, iw in ([place] if place else itertools.product(range(len(al)), repeat=2)):
        if al[ic][0] != "A2" or al[iw][0] != "A1":
            continue
        c, w = al[ic][1], al[iw][1][0]
        if max(np.abs(c @ Y).max(), abs(w @ Y)) > 1e-4:
            continue
        for q in (c, c[::-1]):
            t = tab(P, q, w, Y)
            if all(netn(t, KINDS[k]) == 3 for k in "Que"):
                hits.append((ic, iw, q, w))
    assert hits
    c, w = hits[0][2:]
    # the string of g^2
    y, S, I = R.states(L, [L.lab[t][k][0] for t, k in zip(L.T, i, strict=True)])
    n2 = np.abs((S * S).sum(1) - 2) < 1e-5
    un = n2 & (I[:, 0] == 0)
    F = S[un & (I[:, 1] % 3 == 0)]                                       # forces of g^2
    # fields: planes 2V.p = 1/3, points p in L* + 2V.  sign s: which member of the triple g keeps (+1: two, -1: one)
    pl = un & (I[:, 1] % 3 == 1)
    pt = n2 & (I[:, 0] == 2)
    A = np.vstack([S[pl], S[pt]])
    G = np.random.default_rng(1).normal(size=len(y)) @ np.linalg.pinv(A, 1e-9) @ A
    tr = 3 * A.sum(0)
    if abs(3 * float(((A @ G)**3).sum()) - G @ G * (tr @ G) / 4) > 1e-5 * float(np.abs(A @ G).max()**3 * 3 * len(A)):
        raise ValueError("anomaly of g^2")
    key = lambda p: tuple(np.round(p * 5040).astype(int).tolist())        # noqa: E731
    left = {a: Counter(key(p) for p, k in zip(P, K, strict=True) if k in a) for a in ((0,), (2, 4))}
    f = np.array([left[(0,)][key(p)] for p in S[pl]] + [left[(2, 4)][key(p)] for p in S[pt]])
    xg, xp = tab(P, c, w, Y), tab(A, c, w, Y)
    rest = np.isin(K, (1, 3, 5))
    num = {}
    for k, z in KINDS.items():
        num[k] = [netn(xg, z), 3 * netn(xp, z), netn(xp, z, (f == 2).astype(int)), netn(xp, z, (f == 1).astype(int)), netn(xg[rest], z)]
    ok = bool(set(f.tolist()) <= {1, 2} and all(v[0] == 2 * v[2] + v[3] + v[4] for v in num.values()) and all(v[1] == 3 * (v[2] + v[3]) for v in num.values()))
    # total by charge, both hands: Q fields and mirrors of g^2
    both = {k: [3 * many(xp, z), 3 * many(xp, (z[1], z[0], z[2], -z[3]))] for k, z in KINDS.items()}
    r = {"k_Y": round(2 * float(Y @ Y), 5), "forces g": 22 + len(D.gauge(L, x)), "group g": "+".join(sorted(n for n, _ in al))} | where(F, c, w, Y) | {"net (g, g2, triples kept twice, once, other classes)": num, "exact": ok, "fields and mirrors g2": both}
    # broken roots of the left lattice by charge and phase in sixths
    X = tab(S[un], c, w, Y)
    b = I[un][:, 1]
    for nm, z in ROOTS.items():
        m = (np.abs(X - np.array(z)) < .02).all(1)
        r[nm] = dict(Counter(int(q) for q in b[m]))
    U, V = S[un][(np.abs(X - np.array((1, 0, 0, 4))) < .02).all(1)], S[un][(np.abs(X - np.array((0, 0, 0, 6))) < .02).all(1)]
    bu, bv = b[(np.abs(X - np.array((1, 0, 0, 4))) < .02).all(1)], b[(np.abs(X - np.array((0, 0, 0, 6))) < .02).all(1)]
    r["PS phases"] = [[int(p), int(q), z] for (p, q), z in Counter((int(bu[s]), int(bv[t])) for s, t in zip(*np.nonzero(np.abs(U @ V.T) < 1e-6), strict=True)).items()] if len(U) and len(V) else []
    return r


def named():
    """The strings with a name: forces of g^2, net numbers, broken roots of phase 1/2 that join quark and lepton."""
    from core_forces import strings
    from one_heavy_shifts import UNIT, Child, near
    d = json.loads((DATA / "m43_shift.json").read_text())
    todo = []
    for n, M, _ in strings():
        w = M.w[0] if np.ndim(M.w) > 1 else M.w
        todo.append((n, Child(M.L, tuple(M.V)), M.c, w, M.Y))
        if n == "M43":
            for q in d["daughters"]:
                if q["content"] in (51, 110):
                    todo.append(({51: "M56", 110: "daughter 110"}[q["content"]], Child(M.L, tuple(d["parent"]["V"]), np.array(q["l"]) / 3, 3, q["k"]), M.c, w, np.array(q["Y"])))
    for name, S, c, w, Y in todo:
        L, X, B, A = S.L, [], [], []
        for a in (0, 2):
            for g, j in L.star:
                if a == 0 and j:
                    continue
                for m in range(S.n):
                    s, P, n = a * S.v + m * S.d, np.zeros((1, 0)), np.zeros(1)
                    for k, (t, z) in enumerate(zip(L.types, g, strict=True)):
                        x, q = near(t, z, tuple(np.round(UNIT * s[L.off[k]:L.off[k + 1]]).astype(int).tolist()))
                        i, l = np.nonzero(n[:, None] + q[None] < 2 + 1e-6)
                        P, n = np.hstack([P[i], x[l]]), n[i] + q[l]
                    if S.n > 1:
                        q = P @ S.d - a * (S.v @ S.d)
                        ok = np.abs(q - np.round(q)) < 1e-5
                        P, n = P[ok], n[ok]
                    P = P[np.abs(n - 2) < 1e-5]
                    X.append(P)
                    B.append(np.round(6 * (P @ S.v - a * (S.v @ S.v) / 2)).astype(int) % 6)
                    A.append(np.full(len(P), a))
        X, B, A = np.vstack(X), np.concatenate(B), np.concatenate(A)
        r = where(X[(A == 0) & (B % 3 == 0)], c, w, Y)
        T = tab(X[(A == 2) | (B % 3 == 1)], c, w, Y)
        t = tab(X[A == 0], c, w, Y)
        b = B[A == 0]
        r |= {"net g2": {k: 3 * netn(T, z) for k, z in KINDS.items()}} | {k: dict(Counter(b[(np.abs(t - np.array(z)) < .02).all(1)].tolist())) for k, z in ROOTS.items()}
        print(name, "k_Y", round(2 * float(Y @ Y), 4), r, flush=True)


def twins():
    """M56 and M38: first-order terms Q u Hu, L N Hu, Q d Hd, L e Hd with the copies of every field, and the image of the top term under the two broken roots of phase 1/2."""
    from core_forces import strings
    from one_heavy_children_screen import build
    d = json.loads((DATA / "m43_shift.json").read_text())
    X = {n: M for n, M, _ in strings() if n in ("M38", "M43")}
    r, M = next(r for r in d["daughters"] if r["content"] == 51), X["M43"]
    X["M56"] = build(M.L, tuple(d["parent"]["V"]), np.array(r["l"]), r["k"], M.c, M.w, np.array(r["Y"]))
    for n in ("M56", "M38"):
        M, w = X[n], X[n].w[0]
        t = tab(M.P, M.c, w, M.Y)
        cop = Counter(tuple(np.round(p * 5040).astype(int).tolist()) for p in M.P)
        f = lambda i: ("P" if cop[tuple(np.round(M.P[i] * 5040).astype(int).tolist())] == 2 else "S") + str(int(M.K[i])) + f"#{i}"   # noqa: B023, E731
        at = lambda *z: np.flatnonzero((np.abs(t - np.array(z)) < .02).all(1))                      # noqa: B023, E731
        # upper components: Q weak +1, colour highest; u, d the colour state that closes; H weak -1
        for nm, A, B, H in (("Q u Hu", at(1, 0, 1, 1), at(-1, 0, 0, -4), at(0, 0, -1, 3)), ("L N Hu", at(0, 0, 1, -3), at(0, 0, 0, 0), at(0, 0, -1, 3)), ("Q d Hd", at(1, 0, -1, 1), at(-1, 0, 0, 2), at(0, 0, 1, -3)), ("L e Hd", at(0, 0, -1, -3), at(0, 0, 0, 6), at(0, 0, 1, -3))):
            T = M.cubic(A, B, H)
            print(n, nm, len(T), sorted({f"{f(A[i])} {f(B[j])} {f(H[k])}" for i, j, k in T})[:12])


def index(L, V):
    lab = [{l: k for k, (l, _) in enumerate(L.lab[t])} for t in L.T]
    return [q[tuple(z)] for q, z in zip(lab, V, strict=True)]


def scan(path):
    import core_direct as D
    out, Ls = [], {}
    A = json.loads((DATA / "core_rung.json").read_text())
    for r in A:
        if r["lattice"] not in Ls:
            print(r["lattice"], len(out), flush=True)
            Ls[r["lattice"]] = D.Lattice(r["lattice"])
        L, Y = Ls[r["lattice"]], np.array(r["Y"])
        out.append({"lattice": r["lattice"], "n": r["n"], "small": r["small"], "V": r["V"], "up1": r["numbers"]["up1"], "up": r["numbers"]["up"], "numbers": r["numbers"]} | one(L, index(L, r["V"]), Y))
    Path(path).write_text(json.dumps(out, separators=(",", ":")))
    print(len(out))


def lists(DIR, path, tags=()):
    import core_direct as D
    out = []
    for f in sorted(Path(DIR).glob("*.one.s")):
        tag = f.name[:-6].replace("_", " ")
        if set(tags) - {"least"} and tag not in tags:
            continue
        L, st = D.Lattice(tag), str(f)[:-2]
        basis = [D.frame(t)[1] for t in L.T]
        full = {tuple(map(int, l.split())): V for V, l in zip(json.load(open(f"{st}.zero"))["V"], open(f"{st}.v"), strict=True)}
        seen, rows = set(), [[q.split() for q in l.split("|")] for l in open(f)]
        if "least" in tags:                                             # one reading of each shift, that of least k_Y
            rows = list({tuple(z[0]): z for z in sorted((z for z in rows if int(z[4][1]) < 10), key=lambda z: -float(z[4][0]))}.values())
        for z in rows:
            v, y, k, Y = tuple(map(int, z[0])), np.array(z[9], float), 0, []
            if int(z[4][1]) >= 10:                                      # free directions left: Y not fixed
                continue
            for s in basis:
                Y.append(y[k:k + len(s)] @ s)
                k += len(s)
            Y = np.concatenate(Y)
            nums = dict(zip(("Qb", "xu", "xd", "xe", "L", "Hu", "N", "up", "up1", "down", "down1", "lep", "lep1", "frac", "loose"), map(int, z[5] + z[6] + z[7]), strict=True))
            key = (v, round(2 * float(Y @ Y), 3), *nums.values())
            if key in seen:
                continue
            seen.add(key)
            out.append({"lattice": tag, "n": 1, "small": list(v), "V": full[v], "up1": nums["up1"], "up": nums["up"], "numbers": nums} | one(L, index(L, full[v]), Y))
        print(tag, len(seen), flush=True)
        Path(path).write_text(json.dumps(out, separators=(",", ":")))


NET = "net (g, g2, triples kept twice, once, other classes)"


def kind(r):
    """Which broken force of phase 1/2 joins quark and lepton: that of SU(5), that of the fourth colour, that of flipped SU(5) (it joins Q with d and L with u), none."""
    return "SU(5)" if "3" in r["X"] else "fourth colour" if "3" in r["LQ"] else "flipped SU(5)" if "3" in r["QL"] else "none"


def control(OUT, *paths):
    """The lists made without asking k_Y = 5/3: one reading of each string, that of least k_Y; OUT = the short records."""
    A = [r for p in paths for r in json.loads(Path(p).read_text())]
    print("readings", len(A), "| rule exact in", sum(r["exact"] for r in A), "| heavy ups with SU(5) in g^2, all readings:", dict(Counter(r["up1"] for r in A if kind(r) == "SU(5)")))
    best = {}
    for r in A:
        k = (r["lattice"], str(r["small"]))
        if k not in best or r["k_Y"] < best[k]["k_Y"]:
            best[k] = r
    B = list(best.values())
    for t in ["all", *sorted({r["lattice"] for r in B})]:
        R = [r for r in B if t in ("all", r["lattice"])]
        print(t, len(R), "strings; net Q of g^2", dict(sorted(Counter(r[NET]["Q"][1] for r in R).items())))
        for k in ("SU(5)", "fourth colour", "flipped SU(5)", "none"):
            q = [r for r in R if kind(r) == k]
            print(f"   {k}: {len(q)}, with k_Y = 5/3: {sum(map(five, q))}, with one heavy up: {sum(r['up1'] == 1 for r in q)}, least k_Y {min((r['k_Y'] for r in q), default=None)}")
    short = lambda r: [r["lattice"], r["small"], r["k_Y"], r["up1"], kind(r), [r[NET][k][1] for k in KINDS], r[NET]["Q"][2:], r["Y inside"], r["group g2"]]       # noqa: E731
    stored = [short(r) for r in json.loads(Path(OUT).with_suffix(".scan").read_text())]
    Path(OUT).write_text(json.dumps({"columns": ["left lattice", "shift (tables of core_direct.py)", "k_Y", "heavy ups", "broken force of g^2 that joins quark and lepton", "net Q u d L e of g^2", "triples kept twice, once, net Q in the classes g, g^3, g^5", "share of Y in the simple factors of g^2", "forces of g^2"], "stored strings": stored, "control": [short(r) for r in B]}, separators=(",", ":")))


def five(r):
    return abs(r["k_Y"] - 5 / 3) < 1e-3


def tally(*paths):
    for path in paths:
        A = json.loads(Path(path).read_text())
        n = lambda R: f"{len(R)} readings, {len({(r['lattice'], str(r['small'])) for r in R})} strings"                    # noqa: E731
        print("=====", Path(path).name, n(A), "| rule N = 2 a + b + T, N(g^2) = 3 (a + b) exact in", sum(r["exact"] for r in A))
        cuts = {"nothing below zero": lambda r: r["n"] == 0, "k_Y = 5/3": lambda r: r["n"] == 1 and five(r), "k_Y = 5/3, one heavy up": lambda r: r["n"] == 1 and five(r) and r["up1"] == 1,
                "k_Y = 5/3, one heavy up, fractions bound": lambda r: r["n"] == 1 and five(r) and r["up1"] == 1 and not r["numbers"]["loose"], "k_Y not 5/3": lambda r: r["n"] == 1 and not five(r), "k_Y not 5/3, one heavy up": lambda r: r["n"] == 1 and not five(r) and r["up1"] == 1}
        for nm, f in cuts.items():
            R = [r for r in A if f(r)]
            if not R:
                continue
            print("---", nm, ":", n(R))
            for k in ("SU(5)", "fourth colour", "flipped SU(5)", "none"):
                q = [r for r in R if kind(r) == k]
                if q:
                    print(f"   {k}: {n(q)} | Y wholly in the simple factors of g^2: {sum(r['Y inside'] > .999 for r in q)} | net Q of g^2 {dict(sorted(Counter(r[NET]['Q'][1] for r in q).items()))} | six of Q, u and e: {sum(all(r[NET][z][1] == 6 for z in 'Que') for r in q)} | heavy ups {dict(sorted(Counter(r['up1'] for r in q).items()))}")
            print("   net Q of g^2, readings:", dict(sorted(Counter(r[NET]["Q"][1] for r in R).items())), "; strings:", dict(sorted(Counter(v for _, v in {((r["lattice"], str(r["small"])), r[NET]["Q"][1]) for r in R}).items())), "; (kept twice, once, other classes):", Counter(tuple(r[NET]["Q"][2:]) for r in R).most_common(6))
            print("   share of Y inside, below 1:", Counter(r["Y inside"] for r in R if r["Y inside"] < .999).most_common(5), "; phases of X, in sixths:", dict(Counter(z for r in R for z in r["X"])), "; fourth colour:", dict(Counter(z for r in R for z in r["LQ"])))
            c = Counter(r["lattice"] for r in R)
            print("   lattices (readings: SU(5) / fourth colour / flipped / none):", {t: "/".join(str(sum(r["lattice"] == t and kind(r) == k for r in R)) for k in ("SU(5)", "fourth colour", "flipped SU(5)", "none")) for t in c})
        ky = sorted({r["k_Y"] for r in A if r["n"] == 1})
        print("k_Y: readings by kind, first values:", {k: dict(Counter(kind(r) for r in A if r["k_Y"] == k and r["n"] == 1)) for k in ky[:12]})


if __name__ == "__main__":
    a = sys.argv[2:]
    {"hand": hand, "named": named, "twins": twins, "scan": lambda: scan(*a), "lists": lambda: lists(*a[:2], a[2:]), "control": lambda: control(*a), "tally": lambda: tally(*a)}[sys.argv[1]]()

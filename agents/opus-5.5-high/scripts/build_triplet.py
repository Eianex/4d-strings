# ruff: noqa: E501, E741, E731
r"""build-triplet: what masses do families that are a hidden SU(3) triplet get?  (report build-triplet.md, R17177 to R17196)

  first    E8 x E8 x E6 with exp(2 pi i Y) in both E8: first-order masses with ONE component of ONE Higgs switched on, from the stored 720 x 4 terms, all of strength g.
           For one Higgs component every quark meets at most one partner, so the masses are g h or 0 and no sign is needed.
  rule     hidden-SU(3) invariants of family x family x Higgs and the masses for any Higgs direction
  step     one flat direction with four equal neutral values: SU(3) -> SU(2) in both blocks; what becomes heavy, what is left, which Higgs can give which mass
  stored   the 441 stored strings, three net families: hidden representation of Q, u, d and Higgs in every first-order term (reads three.pkl of core_441_writings.py)
  numbers  the triplet texture against V_us and V_cb, and the family boson against K0 - K0bar
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python build_triplet.py first | rule | step | numbers | stored THREE.pkl [i/n]      (no search, no fit; i/n does one part of the rows, about a minute for all)
"""
import itertools
import pickle
import sys
from collections import Counter, defaultdict

import numpy as np
from core_source import A1, A2, ROOT, cubics, key, label, neutral, reading, writing

EPS = 1e-6
C3 = {(0, 1): "3", (1, -1): "3", (-1, 0): "3", (1, 0): "3b", (-1, 1): "3b", (0, -1): "3b", (0, 0): "1"}
NAME = {("3", 2, 1): "Q", ("3b", 1, -4): "u", ("3b", 1, 2): "d", ("1", 2, -3): "L", ("1", 1, 6): "e", ("1", 2, 3): "Hu", ("1", 1, 0): "N", ("3b", 2, -1): "Q*", ("3", 1, 4): "u*", ("3", 1, -2): "d*", ("1", 1, -6): "e*"}


def load():
    """fields (class, p, right numbers), names, colour and weak components, terms"""
    (_, t1, t2, b, Y), _ = reading()
    W, F = writing((1, 1, 2))
    P, X = np.array([f[1] for f in F]), np.array([np.r_[f[2], f[3]] for f in F])
    col, wk, y6 = np.round(np.stack([P @ t1, P @ t2], 1)).astype(int), np.round(P @ b).astype(int), np.round(6 * P @ Y).astype(int)
    kind = [(C3[tuple(c.tolist())], 2 if abs(w) else 1, int(y)) for c, w, y in zip(col, wk, y6, strict=True)]
    if sum(k == ("3", 2, 1) for k in kind) < sum(k == ("3b", 2, -1) for k in kind):
        kind = [({"3": "3b", "3b": "3", "1": "1"}[a], w, -y) for a, w, y in kind]
    return W, F, P, X, [NAME.get(k, "?") for k in kind], col, wk, cubics(F), (t1, t2, b, Y)


def hid(p, b):
    """index of the state in the SU(3) of block b: 1, 2, 3 (triplet), 1', 2', 3' (antitriplet) or 0"""
    c = np.round(3 * np.linalg.solve(A2 @ A2.T, A2 @ p[8 * b:8 * b + 8])).astype(int)         # coordinates in simple roots, thirds
    t = {(2, 1): "1", (-1, 1): "2", (-1, -2): "3", (0, 0): "0"}
    return t.get(tuple(c.tolist())) or t[tuple((-c).tolist())] + "'"


def first():
    W, F, P, X, name, col, wk, cu, _ = load()
    rep = lambda i: (name[i], F[i][0], label(P[i]))
    at = defaultdict(list)
    for t in cu:
        for a, b, c in itertools.permutations(t):
            at[c].append((a, b))
    for ends, h in ((("Q", "u"), "Hu"), (("Q", "d"), "L"), (("e", "L"), "L")):
        print(f"   {ends[0]} {ends[1]} with one component of a {h} switched on")
        res = defaultdict(Counter)
        for k in range(len(F)):
            if name[k] != h:
                continue
            T = [(a, b) for a, b in at[k] if (name[a], name[b]) == ends]
            # one weak component of the Higgs meets colour x 1 components of each pair of copies
            assert len({a for a, _ in T}) == len(T) == len({b for _, b in T})
            n = 3 if ends[0] == "Q" else 1
            what = Counter((rep(a), rep(b)) for a, b in T)
            res[rep(k)][len(T) / n, tuple(sorted((x[0][1:], x[1][1:], m / n) for x, m in what.items()))] += 1
        for r, c in res.items():
            print("     ", r[0], "class", r[1], r[2])
            for (n, w), m in c.items():
                print(f"          each of {m} components: {n:g} equal masses g h;", *[f"\n               {z:g} x  {ends[0]} {q[0]} {q[1]}  -  {ends[1]} {u[0]} {u[1]}" for q, u, z in w])
    # is the pattern epsilon in the hidden index
    eps, no = Counter(), Counter()
    for t in cu:
        nm = "".join(sorted(name[i] for i in t))
        for b in (0, 1):
            x = [hid(P[i], b) for i in t]
            if "0" not in x:
                (eps if len(set(x)) == 3 and len({"'" in y for y in x}) == 1 else no)[nm, b + 1] += 1
    print("   terms with three hidden triplets (names, block): all different indices", {k: v for k, v in eps.items() if k[0] in ("LQd", "HuQu", "LLe", "ddu")}, "; any other pattern", dict(no))


def rule():
    rng = np.random.default_rng(1)
    e = np.zeros((3, 3, 3))
    for p in itertools.permutations(range(3)):
        e[p] = np.linalg.det(np.eye(3)[list(p)])
    print("   level-one matter of SU(3) can only be 1, 3 or 3b (weight of 6: (10/3)/(3 + 1) = 5/6 is below 1, but a level-one force has no such primary field: highest weight squared 8/3 > 2, no weight left <= 2 of E8 type)")
    for h in (np.array([0, 0, 1.]), rng.normal(size=3) + 1j * rng.normal(size=3)):
        h = h / np.linalg.norm(h)
        print("   3 x 3 x 3, any direction of one Higgs triplet: masses / g h", np.round(np.linalg.svd(np.einsum("ijk,k", e, h))[1], 6), " | 3 x 1 x 3b, one copy of the partner:", np.round(np.linalg.svd(np.r_[[h], np.zeros((2, 3))])[1], 6), " | 3 x 3b x 1: (1, 1, 1)")
    # one Higgs spread over n copies K[k, copy], partners d[j, copy]
    for n in (2, 4):
        K = rng.normal(size=(3, n)) + 1j * rng.normal(size=(3, n))
        K /= np.linalg.norm(K)
        M = np.einsum("ijk,ka->ija", e, K).reshape(3, -1)
        s = np.linalg.svd(M)[1]**2
        k = np.sort(np.linalg.eigvalsh(K @ K.conj().T))
        print(f"   {n} copies, before any copy is made heavy: masses^2", np.round(s, 5), "= 1 - k_i:", np.round(1 - k, 5), "; largest <= sum of the other two:", s[0] <= s[1] + s[2] + EPS)


def step():
    W, F, P, X, name, col, wk, cu, (t1, t2, b, Y) = load()
    N = [i for i, n in enumerate(name) if n == "N"]
    # SU(5): colour, weak and Y inside SU(6); roots of block 2 that touch colour or weak
    f = np.vstack([np.c_[ROOT, 0 * ROOT, 0 * ROOT], np.c_[0 * ROOT, ROOT, 0 * ROOT]])
    keep = f[abs(f @ W.V - np.round(f @ W.V)) < EPS]
    five = [r for r in keep if abs(P[N] @ r).max() < EPS]
    five = [r for r in five if abs(r @ t1) + abs(r @ t2) + abs(r @ b) > EPS]
    print("   kept roots with colour or weak charge that NO neutral field feels:", len(five), "(SU(5) has 20): X, Y among them:", sum(abs(r @ t1) + abs(r @ t2) > EPS and abs(r @ b) > EPS for r in five))
    # the direction
    get = lambda lab, **q: [i for i in N if label(P[i]) == lab and all(hid(P[i], int(k[1]) - 1) == v for k, v in q.items())]
    bar = lambda lab, b: next(x for x in ("3", "3'") if get(lab, **{b: x}))          # which of the two names is the triplet depends on the orientation of the roots
    n1, n2, n3, n4 = (get(lab, **{b: bar(lab, b)}) for lab, b in (("(1,1,2; 6b,3b,1)", "b2"), ("(1,1,1; 6,3,2)", "b2"), ("(6b,3b,1; 1,1,2)", "b1"), ("(6,3,2; 1,1,1)", "b1")))
    print("   neutral components with hidden index 3:", len(n1), len(n2), len(n3), len(n4))
    sol = [t for t in itertools.product(n1, n2, n3, n4) if abs(sum(P[i] for i in t)).max() < EPS]
    print("   choices of one component each with total charge zero (D = 0 with four equal values):", len(sol), "; choices where a root joins two of them:", sum(any(key(P[i] - P[j]) in set(map(key, keep)) for i, j in itertools.combinations(t, 2)) for t in sol))
    third = Counter(sum(len(set(c) & set(t)) >= 2 for c in cu) for t in sol)
    print("   cubic terms with two or more of them (F at first order):", dict(third))
    S = neutral(W)
    goal = np.r_[np.zeros(8), -1, -1, -1]
    ok = Counter()
    for t in sol:
        z = sum(X[i] for i in t) - goal                                    # must be made up by one supercurrent, a state (root, h) of norm 3 and spin charge +-1
        ok["planes " + " ".join(str(int(np.argmin(X[i][8:])) + 1) for i in t if F[i][0] == 0), any(abs(z - x * s).max() < EPS for s in S for x in (1, -1))] += 1
    print("   the four together as a term of W: allowed by the right numbers with one supercurrent (necessary only):", dict(ok))
    t = next(t for t in sol)
    V = list(t)
    for i in V:
        print("      value on", label(P[i]), "class", F[i][0], "hidden index", hid(P[i], 0), hid(P[i], 1), "right numbers", np.round(X[i], 3).tolist())
    left = [r for r in keep if abs(P[V] @ r).max() < EPS]
    from core_families import comps
    from core_heavy import name_of
    print("   non-abelian forces left (E6 apart):", sorted(name_of(c) for c in comps(np.array(left))), "; before:", sorted(name_of(c) for c in comps(keep)), "; rank lost", np.linalg.matrix_rank(P[V], tol=1e-6))
    # masses at first order: terms with exactly one of the values
    M = np.zeros((len(F), len(F)))
    for c in cu:
        on = [i for i in c if i in V]
        if len(on) == 1:
            x, y = [i for i in c if i != on[0]]
            M[x, y] = M[y, x] = 1
    assert (M.sum(1) <= 2).all()
    heavy = {i for i in range(len(F)) if M[i].any()}
    for n in ("Q", "Q*", "d", "d*", "L", "Hu"):
        size = {"Q": 6, "Q*": 6, "d": 3, "d*": 3, "L": 2, "Hu": 2}[n]
        c = Counter((label(P[i]), hid(P[i], 0), hid(P[i], 1)) for i in heavy if name[i] == n)
        print(f"      made heavy, {n:3s}", {" ".join(k): v / size for k, v in c.items()}, "of", sum(x == n for x in name) / size)
    # eaten doublets: T N for broken roots
    rk = set(map(key, keep))
    ate = {j for j in range(len(F)) for i in V if name[j] in ("L", "Hu", "d", "d*") and abs(X[i] - X[j]).max() < EPS and key(P[j] - P[i]) in rk}
    print("      eaten by SU(6) -> SU(5):", {" ".join(k): v for k, v in Counter((name[j], label(P[j]), hid(P[j], 1)) for j in ate).items()})
    # Higgs that is a singlet of the SU(2) left, block 2 trio: index 3
    at = defaultdict(list)
    for c in cu:
        for x, y, z in itertools.permutations(c):
            at[z].append((x, y))
    up = {i for i in range(len(F)) if name[i] == "L" and wk[i] > 0}
    print("   down masses for each Hd that is neutral under the SU(2) of families (index 3 of block 2, one weak component):")
    for k in sorted(up):
        if label(P[k]) != "(1,1,1; 6,3,2)" or hid(P[k], 1).strip("'") != "3":
            continue
        T = [(x, y) for x, y in at[k] if (name[x], name[y]) == ("Q", "d")]
        copy = lambda i: (int(np.round(P[i][8:16] @ A1[0])), "plane 1" if abs(X[i][8] + 1) < EPS else "plane 2")
        print("      Hd copy (weak hidden, plane)", copy(k), "eaten" if k in ate else "free ", "; gives g h to", Counter((hid(P[x], 1), hid(P[y], 1), *copy(y), "d heavy" if y in heavy else "d light") for x, y in T))
    print("   up masses for the Hu with index 3':")
    for k in range(len(F)):
        if name[k] == "Hu" and wk[k] > 0 and label(P[k]) == "(1,1,2; 6b,3b,1)" and hid(P[k], 1).strip("'") == "3":
            print("      SU(2) of block 1:", int(np.round(P[k][:8] @ A1[0])), "eaten" if k in ate else "free ", Counter((name[x], hid(P[x], 1), label(P[x]), "heavy" if x in heavy else "light", name[y], hid(P[y], 1), label(P[y]), "heavy" if y in heavy else "light") for x, y in at[k] if {name[x], name[y]} == {"Q", "u"} and name[x] == "Q"))
    # the mass M of the mirror pair: gauge invariants 20 20 x (few neutral values)
    PN = np.array([np.round(72 * P[i]).astype(int) for i in N])
    have = {tuple(x) for x in PN.tolist()}
    q0 = [i for i in range(len(F)) if name[i] == "Q" and label(P[i]) == "(1,1,2; 20,1,1)"]
    qb = [i for i in range(len(F)) if name[i] == "Q*"]
    goals = {tuple(np.round(-72 * (P[i] + P[j])).astype(int).tolist()) for i in q0 for j in qb if abs(P[i] @ t1 + P[j] @ t1) + abs(P[i] @ t2 + P[j] @ t2) + abs(P[i] @ b + P[j] @ b) < EPS}
    uniq = np.array(sorted(have))
    two = {tuple((x + y).tolist()) for x in uniq for y in uniq}
    out = {1: 0, 2: 0, 3: 0, 4: 0}
    for g in goals:
        out[1] += g in have
        out[2] += g in two
        out[3] += any(tuple((np.array(g) - x).tolist()) in two for x in uniq)
        out[4] += any(tuple((np.array(g) - np.array(x)).tolist()) in two for x in two)
    print("   mass of the mirror pair Q(20) Q*(20): charge differences", len(goals), "; bare mass allowed by charge:", tuple([0] * P.shape[1]) in goals, "; that can be closed by n neutral values:", out)
    SS = {key(x * z) for z in S for x in (1, -1)}
    at4, res = defaultdict(list), Counter()
    for i in N:
        at4[key(P[i])].append(i)
    for i, j in itertools.product(q0, qb):
        if abs((P[i] + P[j]) @ np.array([t1, t2, b]).T).max() > EPS:
            continue
        for x in N:
            for y in at4.get(key(-P[i] - P[j] - P[x]), []):
                if x <= y:
                    res[tuple(sorted(label(P[z]) for z in (x, y))), "same SU(2) component of both 20" if key(P[i] + P[j]) != key(0 * P[i]) else "opposite", "right numbers " + str(key(X[i] + X[j] + X[x] + X[y] - goal) in SS)] += 1
    print("   mirror pair with two values, by charge and by the right numbers (one supercurrent):", *[f"\n      {v} {k}" for k, v in res.items()])
    # control of the right rule: all four-field terms Q u Hu N allowed by charge
    ctl = Counter()
    for i in [i for i in range(len(F)) if name[i] == "Q"][::6]:
        for j in [j for j in range(len(F)) if name[j] == "u"]:
            for k in [k for k in range(len(F)) if name[k] == "Hu"]:
                for y in at4.get(key(-P[i] - P[j] - P[k]), []):
                    ctl[key(X[i] + X[j] + X[k] + X[y] - goal) in SS] += 1
    print("   control, four-field terms Q u Hu N allowed by charge: right rule passed / failed", dict(ctl))
    # the two-by-two mixing and the one heavy up
    print("   one value n on index 3 and mirror mass M, Higgs on index j: the three light up quarks (g = 1, h = 1)")
    for r in (.1, 1., 10.):
        for j in (2, 0):
            print(f"      g n / M = {r:4g}, Higgs {'along the value ' if j == 2 else 'across the value'}: light masses", np.round(ups(r, np.eye(3)[j]), 4), "heavy", np.round(ups(r, np.eye(3)[j], True), 3))


def ups(r, h, heavy=False):
    """10_1..10_3, 10_X, 10b_X: W = 10_i 10_X h_i + r 10_3 10b_X + 10_X 10b_X"""
    v = np.array([0, 0, r, 1.]) / np.hypot(r, 1)
    U = np.linalg.svd(v[None])[2][1:]                                         # light directions
    Y = np.zeros((4, 4))
    Y[:3, 3] = Y[3, :3] = h
    return np.hypot(r, 1) if heavy else np.linalg.svd(U @ Y @ U.T)[1]


def numbers():
    y = {"u": 7.4e-6, "d": 1.58e-5, "s": 3.12e-4, "c": 3.60e-3, "b": 1.639e-2, "t": .9861}         # arXiv:1306.6879 table 1, at M_Z
    d, s, b = (y[k] / y["b"] for k in "dsb")
    # down: first-order antisymmetric part + one entry B along the value: |M| = [[0, a, 0], [-a, 0, c], [0, -c, B]]
    from scipy.optimize import fsolve
    f = lambda x: [np.log(abs(z)) for z in np.linalg.svd([[0, x[0], 0], [-x[0], 0, x[1]], [0, -x[1], x[2]]])[1] / np.array([b, s, d])]
    a, c, B = fsolve(f, [np.sqrt(d * s), np.sqrt(s * b), b])
    L = abs(np.linalg.svd([[0, a, 0], [-a, 0, c], [0, -c, B]])[0])                # columns b, s, d; no phase is left: all can be absorbed
    print(f"   three masses fix the three entries: a / B = {a / B:.4f}, c / B = {c / B:.4f}; left mixing from the down side: 1-2 {L[0, 1]:.4f} (sqrt(d/s) = {np.sqrt(d / s):.4f}), 2-3 {L[1, 0]:.4f} (sqrt(s/b) = {np.sqrt(s / b):.4f}), 1-3 {L[0, 0]:.4f}")
    th = np.arctan(np.sqrt(y["c"] / y["t"]))
    m = L[1, 0]
    print(f"   up: h n + n h, masses (1 + cos, 1 - cos) / 2: m_u = 0, m_c / m_t = tan^2(angle / 2) -> angle between Higgs and value {np.degrees(2 * th):.2f} degrees, left mixing {np.tan(th):.4f}")
    print(f"   V_cb between {m - np.tan(th):.4f} and {m + np.tan(th):.4f} for any phase and any turn of the up direction; measured 0.0411 +- 0.0012")
    lim = 1e-14
    print(f"   family boson of SU(2): one exchange gives (g^2 / M^2) times the operator of C5 of 0707.0636, |Re C5| < 1.0e-14 GeV^-2 -> M / g > {lim**-.5:.1e} GeV; if the phase is not small, |Im C5| < 5.2e-17 -> M / g > {(5.2e-17)**-.5:.1e} GeV")


# ---------------------------------------------------------------- stored strings
def stored(path, part="0/1"):
    from core_441 import string
    from core_families import comps
    from core_families_states import chirals, irreps, sm_labels
    from core_level2_scan import components, components_L, tables
    from sixth_susy_engine import cubics as cub
    tot, rows, forms = Counter(), defaultdict(Counter), Counter()
    up, where = Counter(), defaultdict(Counter)
    mix = np.random.default_rng(5).integers(1, 2**31, size=24)                # a momentum in 1/72 becomes one whole number; sums are kept, exact modulo 2^64
    a0, n0 = map(int, part.split("/"))
    for r in pickle.load(open(path, "rb"))[a0::n0]:
        K = [k for k in r["kinds"] if k["exact"] and k["irreps"].get((0, 1, 1, 1), 0) * k["irreps"].get((1, 0, 1, -1), 0) == 0]
        if not K:
            continue
        S = string(r["n"])
        ch = chirals(S)
        P, cu = np.array([c[1] for c in ch]), np.array(cub(ch), int).reshape(-1, 3)
        T, R = tables(ch, cu), [np.asarray(c) for c in comps(S.roots())]
        Z = np.round(72 * P).astype(np.int64) @ mix
        assert abs(72 * P - np.round(72 * P)).max() < 1e-3
        sets = [{key(x) for x in c} for c in R]
        for k in K:
            lab = sm_labels(P, *k["read"])
            q = irreps(lab)
            g = 1 if q.get((0, 1, 1, 1), 0) > q.get((1, 0, 1, -1), 0) else -1
            c = components(lab, g)
            down = [i for i, z in enumerate(lab) if z == tuple(int(a) for a in components_L(g))]
            Q = c["Q"]
            if len(Q) != 3:
                tot["more than three Q"] += 1
                continue
            own = [n for n, s in enumerate(sets) if all(key(P[i] - P[j]) in s for i, j in itertools.combinations(Q, 2))]
            lev = "x".join(map(str, k["levels"][:2]))
            real = any(l in set(c["H"]) for i in Q for j in c["u"] for l, _ in T.get((i, j), []))
            tot["check: first-order up term", "three Q one multiplet" if own else "not one multiplet", real] += 1
            if not own:
                tot["the three Q are not one hidden multiplet", lev] += 1
                rows["not one multiplet"][r["n"]] += 1
                continue
            H = R[own[0]]
            size = len(H)
            tag = {6: "SU(3)"}.get(size, f"force with {size} roots")
            if size != 6:
                tot["multiplet of " + tag, lev] += 1
                rows[tag][r["n"]] += 1
                continue
            a = H[0]
            b = next(x for x in H if abs(x @ a + 1) < EPS)
            w = lambda p: (int(round(p @ a)), int(round(p @ b)))  # noqa: B023
            tr = lambda p: C3.get(w(p), "8")  # noqa: B023
            ref = tr(P[Q[0]])
            rel = lambda p: {ref: "3", "1": "1"}.get(tr(p), "3b" if tr(p) in ("3", "3b") else "8")  # noqa: B023
            pat = []
            for x, hs in (("u", c["H"]), ("d", down)):
                t = {(rel(P[i]), rel(P[j]), rel(P[l])) for i in Q for j in c[x] for l, _ in T.get((i, j), []) if l in hs}
                pat.append(" + ".join(" ".join(z) for z in sorted(t)) or "-")
                if x == "u" and t:
                    rows["up term " + pat[0]][r["n"]] += 1
            n = Counter(rel(P[i]) for i in c["u"])
            pat.append(f"u: {dict(sorted(n.items()))}")
            other = any(len(R[o]) == 6 and o != own[0] and any(all(key(P[i] - P[j]) in sets[o] for i, j in itertools.combinations(t, 2)) for t in itertools.combinations(c["u"], 3)) for o in range(len(R)))
            # neutral values that close Q u Hu: one value, two values; for each choice, how many of the 3 quarks weigh
            neu = np.unique(Z[[i for i, z in enumerate(lab) if z == (0, 0, 0, 0)]])
            goal = -(Z[Q][:, None, None] + Z[c["u"]][None, :, None] + Z[c["H"]][None, None, :])
            two = np.unique((neu[:, None] + neu[None]).ravel())
            ans = []
            for pool in (neu, two):
                hit = np.isin(goal, pool)
                n = Counter()
                for l in range(goal.shape[2]):
                    for v in np.unique(goal[:, :, l][hit[:, :, l]]):
                        n[int((goal[:, :, l] == v).any(1).sum())] += 1
                ans.append("/".join(str(x) for x in sorted(n)) or "none")
            two_su3 = "Q and u triplets of different SU(3)" if other and not (rel(P[c["u"][0]]) != "1" and len(c["u"]) == 3) else "u not a triplet of another SU(3)"
            up[two_su3, "one value: quarks that weigh " + ans[0], "two values: " + ans[1]] += 1
            where[two_su3, ans[0], ans[1]][r["n"], lev] += 1
            hu, hd = (tuple(sorted({rel(P[i]) for i in v})) for v in (c["H"], down))
            forms["u is a triplet of ANOTHER hidden SU(3): " + ("yes" if other else "no"), "Hu " + "/".join(hu), "d " + "/".join(sorted({rel(P[i]) for i in c["d"]})), "Hd or L " + "/".join(hd)] += 1
            tot["SU(3) triplet", lev, "Q u Hu: " + pat[0], "Q d Hd: " + pat[1], pat[2]] += 1
            rows["SU(3) triplet"][r["n"]] += 1
    short = Counter()
    for k, v in tot.items():
        short[k if k[0] != "SU(3) triplet" else (k[0], k[2], k[3], "u singlets " + ("yes" if "'1'" in k[4] else "no"))] += v
    print("   short table (readings; pattern = Q, partner, Higgs with Q a 3 by definition)")
    for k, v in sorted(short.items(), key=lambda x: -x[1]):
        print("     ", v, k)
    print("   hidden type of the partners (readings)")
    for k, v in sorted(forms.items(), key=lambda x: -x[1]):
        print("     ", v, k)
    print("   up masses with one or two neutral values (by charge; for each Higgs component and each choice of values)")
    for k, v in sorted(up.items(), key=lambda x: -x[1]):
        print("     ", v, k)
    for k, v in where.items():
        print("     ", k, {f"{n} ({l})": x for (n, l), x in sorted(v.items())})
    print("   long table")
    for k, v in sorted(tot.items(), key=lambda x: -x[1]):
        if k[0] == "SU(3) triplet":
            print("     ", v, k)
    for k, v in rows.items():
        print("   strings with", k, ":", len(v), dict(v))


if __name__ == "__main__":
    name_, *args = sys.argv[1:]
    print(f"== {name_}", flush=True)
    globals()[name_](*args)

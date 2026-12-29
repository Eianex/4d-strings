# ruff: noqa: E501, E731, E741
r"""CORE-36: is 'one heavy family, two light ones' a consequence of the order-3 step?  (report core-heavy.md, R11400 to R11419)

LINE of a massless charged field: its order-3 label up to sign (core_441, core_lines).  Written without a parent: two massless fields p, q lie on one line if and only if 2 p.q is whole.
ABLE: a quark doublet Q is able to be heavy at first order if some line holds it together with a u and an up-type Higgs (label zero goes with any line).  Necessary, not sufficient.

  hand     M30: for each line, the parent force, the simple factor that holds the colour and the weak force, how the order-3 part breaks it, and the pieces of phase 1/3
  rule     which order-3 breakings of a simple factor allow a triple of pieces of phase 1/3 that adds to zero
  lists    the stored strings with three net families: 40 of the 441 rows (3909 readings), the readings with k_Y / k_2 = 5/3 joined by light fields, and the 334 of guarded-build; against blind chance
  b_tau    the same lines for d, L, e and the down-type Higgs: which first-order terms can exist, and whether they share the line of the top
  named    M30 and M43 with their stored matter parity
  window   strings of guarded-build with D = 0 recorded, with their stored parities
  why      the 441: do the three Q share a line because they are one multiplet
  light    M30: the terms with one hidden value that give mass to the light Q, with the exact coefficient of m30_quartic
Input of `lists`: THREE.pkl (core_441_writings.py three), SCAN.pkl and VAC.pkl (core_level2_scan.py, core_level2_vacuum.py).  No new scan.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python core_heavy.py hand | rule | lists DIR | b_tau DIR | named | window DIR | why DIR | light
"""
import itertools
import json
import pickle
import sys
import time
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

DATA = Path(__file__).resolve().parent.parent / "data"
whole = lambda x: np.abs(x - np.round(x)) < 1e-5


# ---------------------------------------------------------------- lines without a parent
def lines(P):
    """line 0-3 of every field, -1 for label zero; None if the fields do not show four lines"""
    T = whole(2 * P @ P.T)
    on = np.full(len(P), -2)
    on[T.all(1)] = -1
    n = 0
    for i in range(len(P)):
        if on[i] == -2:
            on[T[i] & (on != -1)] = n
            n += 1
    ok = all((T[i] == ((on == on[i]) | (on == -1))).all() for i in range(len(P)) if on[i] >= 0)
    return (on, n) if ok else (None, n)


def count(a):
    """number of fields on lines 0-3 and, last, with label zero"""
    c = [0] * 5
    for x in a:
        c[x] += 1
    return tuple(c)


def joins(x, y, h):
    """can a Q on x and a u on y (4 = label zero) add to zero with some Higgs, by lines alone"""
    if x == y == 4:
        return h[4] > 0
    if x == y:
        return h[x] > 0 or h[4] > 0
    return 4 in (x, y) and h[min(x, y)] > 0


@lru_cache(None)
def most(q, u, h):
    """largest number of Q that get a first-order mass by lines alone (matching of the groups, Hall)"""
    N = [[y for y in range(5) if u[y] and joins(x, y, h)] for x in range(5)]
    return min(sum(q[x] for x in range(5) if x not in S) + sum(u[y] for y in {y for x in S for y in N[x]}) for k in range(6) for S in itertools.combinations(range(5), k))


@lru_cache(None)
def able(n, u, h):
    """net Q on a line where some u and some Higgs exist; None if the net number is negative on some line"""
    return None if min(n) < 0 else sum(n[x] for x in range(5) if any(u[y] and joins(x, y, h) for y in range(5)))


PERM = [(*p, 4) for p in itertools.permutations(range(4))]


@lru_cache(None)
def shuffled(c):
    return tuple(Counter(tuple(c[i] for i in p) for p in PERM).items())


@lru_cache(None)
def chance(f, q, u, h):
    """distribution of min(3, f) when the names of the four lines are shuffled for u and for the Higgs, separately; exact, 576 cases"""
    out = Counter()
    for (a, x), (b, y) in itertools.product(shuffled(u), shuffled(h)):
        out[min(3, f(q, a, b))] += x * y / 576
    return out


def rank(T, na, nb, seed=3):
    """largest rank of the first-order table for one generic Higgs direction; T = [(i, j, h)]"""
    if not T:
        return 0
    rng = np.random.default_rng(seed)
    h, M = rng.normal(size=1 + max(t[2] for t in T)), np.zeros((na, nb))
    for i, j, k in T:
        M[i, j] += h[k] * rng.choice([-1, 1]) * (1 + rng.random())
    return int(np.linalg.matrix_rank(M, tol=1e-8))


# ---------------------------------------------------------------- 1. M30 by hand
def name_of(R):
    """name of one simple factor: rank and number of roots, all simply laced"""
    r, n = int(np.linalg.matrix_rank(R, tol=1e-4)), len(R)
    return next((s for s, t in ((f"SU({r + 1})", r * (r + 1)), (f"SO({2 * r})", 2 * r * (r - 1)), ("E6", 72 if r == 6 else -1), ("E7", 126 if r == 7 else -1), ("E8", 240 if r == 8 else -1)) if t == n), f"?{r},{n}")


def names(R):
    from core_families import comps
    R = np.asarray(R)
    return " x ".join(sorted(name_of(c) for c in comps(R))) if len(R) else "-"


def hand():
    from core_families import comps
    from core_lines import NAMES, Lines
    from core_pairs import load30
    s, odd = load30()
    G = Lines(float(s.V @ s.V))
    P, K = [], []
    for k, j in itertools.product(range(6), range(3)):
        p = s.left(k, j, 2.0, exact=True)
        P.append(p)
        K += [(k, j, int(b)) for b in np.round(6 * p @ s.V).astype(int) % 6]
    P, K = np.vstack(P), np.array(K)
    a = s.colour[0]
    b, w = next(r for r in s.colour if abs(r @ a + 1) < 1e-6), s.weak[0]
    col = {(0, 0): "1", (1, 0): "3", (-1, 1): "3", (0, -1): "3", (0, 1): "3b", (1, -1): "3b", (-1, 0): "3b"}
    sm = lambda p: (col.get((round(p @ a), round(p @ b)), "8"), {0: 1, 1: 2, 2: 3}[abs(round(p @ w))], round(6 * p @ s.Y))
    mine = {("3", 2, 1): "Q", ("3b", 1, -4): "u", ("3b", 1, 2): "d", ("1", 2, -3): "L or H_d", ("1", 2, 3): "H_u", ("1", 1, 6): "e", ("3b", 2, -1): "Q*", ("3", 1, 4): "u*", ("3", 1, -2): "d*", ("1", 1, -6): "e*", ("1", 1, 0): "neutral", ("8", 1, 0): "gluon", ("1", 3, 0): "W"}
    on, _ = lines(s.P)
    first = {tuple(np.round(p, 5) + 0.): tuple(t) for p, t in zip(P, K.tolist(), strict=True)}
    lab = [first[tuple(np.round(p, 5) + 0.)] for p in s.P]
    at = G.of(lab)
    print("lines by 2 p.q whole and by labels agree:", len({(int(x), y[0]) for x, y in zip(on, at, strict=True)}) == 5)
    # chiral orientation: the sign of the order-3 label of the fields that couple three equal labels
    for x, y in itertools.product(range(4), range(2)):
        t3, t2 = np.array(G.three[x]), np.array(G.two[y])
        R, F = {}, []
        for p, l in zip(P, K, strict=True):
            n3 = next((n for n in range(3) if (l % 3 == n * t3 % 3).all()), None)
            n2 = next((n for n in range(2) if l[0] % 2 == n * t2[0] % 2 and l[2] % 2 == n * t2[2] % 2), None)
            if n3 is not None and n2 is not None:
                R.setdefault(tuple(np.round(p, 5) + 0.), (p, n3, n2))
        F = np.array([r[1:] for r in R.values()])
        R = np.array([r[0] for r in R.values()])
        inside = {i for i, (m, n) in enumerate(at) if m in (-1, x) and n in (-1, y)}
        print(f"\nPARENT line {NAMES[x]}, order-2 line {y}: {names(R)}")
        idx = {tuple(np.round(r, 5) + 0.): i for i, r in enumerate(R)}
        for c in comps(R):
            i = np.array([idx[tuple(np.round(r, 5) + 0.)] for r in c])
            f, r = F[i], R[i]
            if not (f != 0).any():
                continue
            kinds = {n3: dict(Counter(mine.get(sm(p), str(sm(p))) for p, z in zip(r, f, strict=True) if z[0] == n3)) for n3 in (0, 1)}
            fs = [int(j) for j in inside if tuple(np.round(s.P[j], 5) + 0.) in {tuple(np.round(q, 5) + 0.) for q in r}]
            cub = [t for t in s.triples if set(t) <= set(fs)]
            print(f"   factor {name_of(r)}: the order-3 part leaves {names(r[f[:, 0] == 0])}, the whole g {names(r[(f == 0).all(1)])}; phase-1/3 pieces add to zero in threes: {closes(r[f[:, 0] == 1])}")
            print("      roots of phase 0:", kinds[0], "\n      roots of phase 1/3:", kinds[1])
            print("      massless fields that are its pieces:", {k: v for k, v in sorted(Counter(mine.get(sm(s.P[j]), "?") + (" odd" if odd[j] else " even") for j in fs).items()) if not k.startswith("?")}, "| terms", len(cub))


def closes(R):
    """is there a triple of these roots that adds to zero"""
    if not len(R):
        return False
    key = {tuple(np.round(r, 4) + 0.) for r in R}
    return any(tuple(np.round(-R[i] - R[j], 4) + 0.) in key for i in range(len(R)) for j in np.flatnonzero(np.abs(R @ R[i] + 1) < 1e-4))


# ---------------------------------------------------------------- 2. the rule for a simple factor
def simple(name):
    """simple roots with their marks (the lowest root closes the sum with mark 1)"""
    n = int("".join(c for c in name if c.isdigit()))
    e = np.eye(16)
    if name.startswith("SU"):
        return np.array([e[i] - e[i + 1] for i in range(n - 1)]), [1] * (n - 1)
    if name.startswith("SO"):
        k = n // 2
        return np.array([e[i] - e[i + 1] for i in range(k - 1)] + [e[k - 2] + e[k - 1]]), [1] + [2] * (k - 3) + [1, 1]
    c = 2 * np.eye(n)
    for i, j in [(0, 2), (2, 3), (3, 4), (1, 3)] + [(i, i + 1) for i in range(4, n - 1)]:
        c[i, j] = c[j, i] = -1
    return np.linalg.cholesky(c), {6: [1, 2, 2, 3, 2, 1], 7: [2, 2, 3, 4, 3, 2, 1], 8: [2, 3, 4, 6, 5, 4, 3, 2]}[n]


def roots_of(S):
    R = {tuple(np.round(r, 6)): r for r in S}
    new = list(R.values())
    while new:
        nxt = []
        for r in new:
            for s in S:
                y = r - round(float(r @ s)) * s
                if tuple(np.round(y, 6)) not in R:
                    R[tuple(np.round(y, 6))] = y
                    nxt.append(y)
        new = nxt
    return np.array(list(R.values()))


def rule():
    for nm in ("SU(3)", "SU(6)", "SU(9)", "SU(12)", "SO(8)", "SO(10)", "SO(14)", "E6", "E7", "E8"):
        S, m = simple(nm)
        R, out = roots_of(S), defaultdict(set)
        D = np.linalg.pinv(S)
        for a in itertools.product(range(4), repeat=len(S)):
            z = 3 - sum(x * y for x, y in zip(a, m, strict=True))
            if z < 0 or not any(a) or z == 3:
                continue
            f = np.round(R @ (D @ np.array(a, float))).astype(int) % 3
            marks = tuple(sorted([k for x, k in zip([z, *a], [1, *m], strict=True) for _ in range(x)]))
            if not (f != 0).any():
                continue
            split = "one node of mark 1 twice" if len(marks) == 3 and any(x == 2 for x in [z, *a]) else ""
            out[marks, split, closes(R[f == 1]), closes(R[f == 2])].add(names(R[f == 0]))
        for (mk, sp, c1, c2), g in sorted(out.items(), key=str):
            print(f"   {nm}: marks {mk} {sp:25s} phase-1/3 pieces add to zero in threes: {c1} {c2} | forces left {sorted(g)}")


# ---------------------------------------------------------------- 3. stored strings
def study(P, on, c, terms):
    """c: positions of Q, Qb, u, ub, d, H, L, e; terms(a, b, h): first-order terms as positions in the three lists"""
    o = {k: count(on[v]) if len(v) else (0,) * 5 for k, v in c.items()}
    r = {"net": tuple(x - y for x, y in zip(o["Q"], o["Qb"], strict=True)), "lines": o}
    for w, (a, b, h) in {"up": ("Q", "u", "H"), "down": ("Q-", "d", "L"), "lepton": ("e", "L-", "L")}.items():
        T, A, B, H = terms(a, b, h), P[c[a]], P[c[b]], P[c[h]]
        by = []
        if len(A) and len(B) and len(H):
            z = lambda x: np.round((x @ P.T % 1) * 72).astype(int) % 72          # the class of a momentum: its products with all the fields, mod 1
            hs = {tuple(x) for x in ((-z(H)) % 72).tolist()}
            za, zb = z(A), z(B)
            by = [(i, j, 0) for i in range(len(A)) for j in range(len(B)) if tuple(((za[i] + zb[j]) % 72).tolist()) in hs]
        M = np.zeros((len(c[a]), len(c[b])))
        for i, j, _ in by:
            M[i, j] = 1
        r[w] = {"lines": most(o[a.rstrip("-")], o[b], o[h]), "labels": int((maximum_bipartite_matching(csr_matrix(M)) >= 0).sum()) if M.size else 0, "rank": rank(T, len(c[a]), len(c[b])), "terms": T}
        x = [{int(on[c[k][t[i]]]) for i, k in enumerate((a, b, h))} - {-1} for t in T]
        assert all(len(y) < 2 for y in x)
        weak = lambda p: tuple(np.round(p - (p @ root) * root / 2, 4) + 0.)     # the two weak components of a Q count as one  # noqa: B023
        root = P[c["Q"][0]] - P[c["Q-"][0]] if w == "down" and not np.allclose(P[c["Q"][0]], P[c["Q-"][0]]) else np.zeros(P.shape[1])
        r[w]["where"] = [(next(iter(y), -1), weak(A[t[0]]), int(c[h][t[2]])) for y, t in zip(x, T, strict=True)]
        n = r["net"] if w != "lepton" else tuple(x - y for x, y in zip(o["e"], o["eb"], strict=True))
        r[w]["able"] = able(n, o[b], o[h])
    return r


def reading(P, on, ch, cu, A, B, W, g=None):
    from core_families_states import irreps, sm_labels
    from core_level2_scan import components, components_L, tables
    lab = sm_labels(P, A, B, W)
    if g is None:
        r = irreps(lab)
        g = 1 if r.get((0, 1, 1, 1), 0) > r.get((1, 0, 1, -1), 0) else -1
    k = components(lab, g)
    down = [i for i, z in enumerate(lab) if z == tuple(int(a) for a in components_L(g))]
    c = {"Q": k["Q"], "Q-": k["Q"], "Qb": k["Qb"], "u": k["u"], "ub": k["ub"], "d": k["d"], "db": k["db"], "H": k["H"], "L": down, "L-": k["L"], "e": k["e"], "eb": k["eb"]}
    t = tables(ch, cu)
    at = {n: {x: i for i, x in enumerate(v)} for n, v in c.items()}

    def terms(a, b, h):
        return [(at[a][i], at[b][j], at[h][l]) for i in c[a] for j in c[b] for l, _ in t.get((i, j), []) if l in at[h]]
    return study(P, on, c, terms), c


def table(rows, title, given=False):
    """rows: [(string, reading record)]; two weights: every reading once, every string once"""
    S = defaultdict(list)
    for n, r in rows:
        S[n].append(r)
    print(f"\n{title}: strings {len(S)}, readings {len(rows)}")
    A = lambda r: (r["lines"]["u"], r["lines"]["H"])
    clean = lambda r: not sum(r["lines"]["Qb"])
    for tag, keep, val, ran in (
            ("A. net Q on a line with u and Higgs (net number not negative on any line)", lambda r: r["up"]["able"] is not None, lambda r: r["up"]["able"], lambda r: chance(able, r["net"], *A(r))),
            ("B. no Q mirror at all: Q on a line with u and Higgs", clean, lambda r: r["up"]["able"], lambda r: chance(able, r["net"], *A(r))),
            ("C. largest number of first-order up masses the lines allow, extra pairs included, 3 = three or more", lambda r: True, lambda r: min(3, r["up"]["lines"]), lambda r: chance(most, r["lines"]["Q"], *A(r)))):
        ob, ch, obs, chs, hit = (Counter() for _ in range(5))
        for rs in S.values():
            rs = [r for r in rs if keep(r)]
            for r in rs:
                c = ran(r)
                if given:
                    z = 1 - c[0]
                    c = {k: v / z for k, v in c.items() if k} if z > 1e-9 else {}
                ob[val(r)] += 1
                obs[val(r)] += 1 / len(rs)
                for k, v in c.items():
                    ch[k] += v
                    chs[k] += v / len(rs)
            for k in {val(r) for r in rs}:
                hit[k] += 1
        n, m = sum(ob.values()), sum(obs.values())
        print(f"   {tag}: readings {n}, strings {round(m)}")
        for k in range(4):
            if n:
                print(f"      {k}: readings {ob[k]} ({ob[k] / n:.3f}), chance {ch[k] / n:.3f} | one vote per string {obs[k] / m:.3f}, chance {chs[k] / m:.3f} | strings with such a reading {hit[k]}")
    K = [r for _, r in rows if r["up"]["able"] is not None]
    two = [r for r in K if max(r["net"][:4]) < 3]
    print("   readings with the net Q on two or more lines:", len(two), "able", dict(sorted(Counter(r["up"]["able"] for r in two).items())), "chance", {k: round(sum(chance(able, r["net"], *A(r)).get(k, 0) for r in two), 1) for k in range(4)})
    print("   strings with exactly one able:", dict(Counter(str(n) for n, r in rows if r["up"]["able"] == 1).most_common(5)), "with exactly one real up mass, no Q mirror:", dict(Counter(str(n) for n, r in rows if r["up"]["rank"] == 1 and clean(r)).most_common(5)))
    print("   net Q by line, sorted, and with label zero:", dict(Counter((tuple(sorted((x for x in r["net"][:4] if x), reverse=True)), r["net"][4]) for r in K).most_common(8)))
    print("   (net Q on one line only, able):", dict(sorted(Counter((max(r["net"][:4]) == 3, r["up"]["able"]) for r in K).items())))
    print("   (masses allowed by lines, by all labels, real), 3 = three or more:", dict(sorted(Counter(tuple(min(3, r["up"][x]) for x in ("lines", "labels", "rank")) for _, r in rows).items())))
    print("   (no Q mirror; able, real):", dict(sorted(Counter((r["up"]["able"], min(3, r["up"]["rank"])) for _, r in rows if clean(r)).items())))


def stored(d):
    """all the readings: {list: [(string, record)]}; written once in DIR/heavy.pkl"""
    f = Path(d) / "heavy.pkl"
    if f.exists():
        return pickle.load(open(f, "rb"))
    from core_441 import string
    from core_families_states import chirals
    from core_lines import Lines
    from sixth_susy_engine import cubics
    three, scan = (pickle.load(open(Path(d) / x, "rb")) for x in ("three.pkl", "scan.pkl"))
    vac = {(v["n"], v["r"]): v for v in pickle.load(open(Path(d) / "vac.pkl", "rb"))}
    out, t0 = {"441": [], "5/3": []}, time.time()

    def load(n):
        from core_441_writings import Frames, key
        S = string(n)
        ch, Z = chirals(S), Frames(S)
        P, cu = np.array([c[1] for c in ch]), np.array(cubics(ch), int).reshape(-1, 3)
        on = np.array([x[0] for x in Lines(S.V2).of([Z.L[Z.at[int(c[0]), key(c[1])]] for c in ch])])
        same = (on[:, None] == on[None]) | (on[:, None] < 0) | (on[None] < 0)
        assert (same == whole(2 * P @ P.T)).all(), n                       # the rule 2 p.q against the labels, every pair of fields
        return ch, P, cu, on
    for r in three:
        K = [k for k in r["kinds"] if k["exact"]]
        if not K:
            continue
        ch, P, cu, on = load(r["n"])
        for k in K:
            q, _ = reading(P, on, ch, cu, *k["read"])
            assert sum(q["net"]) == 3
            out["441"].append((r["n"], q | {"levels": k["levels"][:2], "joined": all(k["locks"]), "population": count(on)}))
        print(r["n"], len(K), round(time.time() - t0), "s", flush=True)
    for r in scan:
        K = [o for o in r["kinds"] if o["exact"]]
        if not K:
            continue
        ch, P, cu, on = load(r["n"])
        for i, o in enumerate(K):
            A, B, W, g = o["read"]
            q, _ = reading(P, on, ch, cu, A, B, W, g)
            v = vac.get((r["n"], i), {})
            out["5/3"].append((r["n"], q | {"r": i, "D": v["D"][0] < 1e-12 if v else None, "F": v["D and F"][0] < 1e-12 if "D and F" in v else False}))
        print("5/3", r["n"], len(K), round(time.time() - t0), "s", flush=True)
    out["guarded"] = guarded()
    pickle.dump(out, open(f, "wb"))
    return out


def model(M, V=None):
    """a string of the class of M30 with its stored reading"""
    a = M.at
    on, n = lines(M.P)
    assert on is not None and n == 4
    c = {"Q": a["Q+"], "Q-": a["Q-"], "Qb": a["~Q-"], "u": a["u"], "ub": a["~u"], "d": a["d"], "db": a["~d"], "H": a["Hu-"], "L": a["L+"], "L-": a["L-"], "e": a["e"], "eb": a["~e"]}
    return study(M.P, on, c, lambda x, y, h: M.cubic(c[x], c[y], c[h])), c, on


def guarded():
    import sixth_lattices_engine  # noqa: F401
    from b_plus_l_search import load
    seen, out, t0 = set(), [], time.time()
    for o in json.loads((DATA / "guarded_build_lists.json").read_text())["rows"]:
        k = (o["list"], *o["V"], *o["c"], *o["w"])
        if k in seen:
            continue
        seen.add(k)
        q, _, _ = model(load(o))
        out.append((k, q | {"kY": o["kY"]}))
    print("guarded", len(out), round(time.time() - t0), "s", flush=True)
    return out


def lists(d):
    X = stored(d)
    A = X["441"]
    table(A, "THE 441, all levels")
    table([x for x in A if x[1]["levels"] == (1, 1)], "THE 441, levels (1, 1), k_Y = 17/3")
    table([x for x in A if x[1]["levels"] == (2, 2)], "THE 441, levels (2, 2), k_Y / k_2 = 5/3")
    table([x for x in A if x[1]["levels"] == (2, 2) and x[1]["joined"]], "   of them with light fields that join the copies")
    p = [np.array(r["population"][:4], float) for _, r in A]
    print("   three Q put at random on the four lines, by the number of fields on each: chance of one line", round(float(np.mean([(x**3).sum() / x.sum()**3 for x in p])), 3))
    B = X["5/3"]
    table(B, "EVERY ROW of the 441, k_Y / k_2 = 5/3 joined (rows, not different strings)")
    D = Counter((r["up"]["able"], *(min(3, r["up"][x]) for x in ("lines", "labels", "rank")), bool(r["D"]), bool(r["F"])) for _, r in B)
    print("   (able; masses by lines, by labels, real; D = 0, F = 0 at cubic order): readings", dict(sorted(D.items(), key=str)))
    for n, r in B:
        if r["up"]["rank"] and r["D"]:
            print("      row", n, "reading", r["r"], "Q", r["lines"]["Q"], "mirrors", r["lines"]["Qb"], "u", r["lines"]["u"], "Higgs", r["lines"]["H"], {w: [r[w][x] for x in ("lines", "labels", "rank")] for w in ("up", "down", "lepton")})
    C = X["guarded"]
    table(C, "GUARDED-BUILD, chosen beforehand for a first-order up mass", given=True)
    for tag, f in (("k_Y = 5/3", lambda r: abs(r["kY"] - 5 / 3) < 1e-3),):
        table([x for x in C if f(x[1])], "   of them " + tag, given=True)
    for nm, V in (("M43", (18, 0, 52, 34, 51, 2)), ("M44", (17, 0, 43, 23, 72, 3))):
        for k, r in C:
            if k[1:7] == V:
                print("  ", nm, k, "net Q", r["net"], {w: [r[w][x] for x in ("able", "lines", "labels", "rank")] for w in ("up", "down", "lepton")}, {n: r["lines"][n] for n in ("Q", "Qb", "u", "ub", "H")})


# ---------------------------------------------------------------- 4. bottom and tau
def b_tau(d):
    X = stored(d)
    for tag, R in (("THE 441, all levels", X["441"]), ("GUARDED-BUILD", X["guarded"]), ("    of them k_Y = 5/3", [x for x in X["guarded"] if abs(x[1]["kY"] - 5 / 3) < 1e-3])):
        R = [r for _, r in R if r["up"]["rank"]]
        c, e = Counter(), 0.
        for r in R:
            T, D, L = ({x[0] for x in r[w]["where"]} - {-1} for w in ("up", "down", "lepton"))
            c["bottom term"] += r["down"]["rank"] > 0
            c["tau term"] += r["lepton"]["rank"] > 0
            c["both"] += r["down"]["rank"] > 0 and r["lepton"]["rank"] > 0
            c["neither"] += not r["down"]["rank"] and not r["lepton"]["rank"]
            c["bottom and tau with one H_d"] += bool({x[2] for x in r["down"]["where"]} & {x[2] for x in r["lepton"]["where"]})
            if D and T:
                c["bottom: lines known"] += 1
                c["bottom: one line with the top"] += bool(T & D)
                c["bottom: chance"] += share(T, D)
            if L and T:
                c["tau: lines known"] += 1
                c["tau: one line with the top"] += bool(T & L)
                c["tau: chance"] += share(T, L)
            if T:
                c["top: lines known"] += 1
                c["H_d of some line of the top"] += any(r["lines"]["L"][x] for x in T)
                e += np.mean([any(r["lines"]["L"][p[x]] for x in T) for p in PERM])
        print(tag, "| readings with a first-order up mass:", len(R), {k: round(float(v), 1) for k, v in c.items()}, "chance of an H_d there", round(float(e), 1))


def share(T, D):
    """chance that a set of |D| lines drawn at random meets T"""
    n = [set(x) for x in itertools.combinations(range(4), len(D))]
    return sum(bool(x & T) for x in n) / len(n)


# ---------------------------------------------------------------- 5. candidates with their stored parity; the light families of M30
def named():
    from core_pairs import load30, load43
    s, odd = load30()
    c30 = {k: s.comp(*a) for k, a in {"Q": (("3", 2, 1), (1, 0), 1), "Q-": (("3", 2, 1), (1, 0), -1), "Qb": (("3b", 2, -1), (-1, 0), -1), "u": (("3b", 1, -4), (-1, 0), 0), "ub": (("3", 1, 4), (1, 0), 0), "d": (("3b", 1, 2), (-1, 0), 0), "db": (("3", 1, -2), (1, 0), 0),
                                        "L": (("1", 2, -3), (0, 0), 1), "L-": (("1", 2, -3), (0, 0), -1), "H": (("1", 2, 3), (0, 0), -1), "e": (("1", 1, 6), (0, 0), 0), "eb": (("1", 1, -6), (0, 0), 0)}.items()}
    c30["Qb"] = c30["Qb"] or s.comp(("3b", 2, -1), (0, 1), 1)
    S = load43()
    a = S.M.at
    c43 = {"Q": a["Q+"], "Q-": a["Q-"], "Qb": a["~Q-"], "u": a["u"], "ub": a["~u"], "d": a["d"], "db": a["~d"], "H": a["Hu-"], "L": a["L+"], "L-": a["L-"], "e": a["e"], "eb": a["~e"]}
    for nm, P, c, od, tri in (("M30", s.P, c30, odd, s.triples), ("M43", S.M.P, c43, S.odd, S.cub)):
        on, _ = lines(P)
        even = ("H", "L")                                                    # the Higgs side; L stands for H_d here
        c = {k: [int(i) for i in v if od[i] == (k not in even)] for k, v in c.items()}
        t = defaultdict(set)
        for x in tri:
            for i, j, l in itertools.permutations(map(int, x)):
                t[i, j].add(l)

        def terms(x, y, h, c=c, t=t):
            at = {n: {i: z for z, i in enumerate(c[n])} for n in (x, y, h)}
            return [(at[x][i], at[y][j], at[h][l]) for i in c[x] for j in c[y] for l in t[i, j] if l in at[h]]
        r = study(P, on, c, terms)
        print(nm, "families side odd, Higgs side even; net Q by line", r["net"], {k: v for k, v in r["lines"].items() if k in ("Q", "Qb", "u", "ub", "d", "e", "H", "L", "L-")})
        for w in ("up", "down", "lepton"):
            print("   ", w, {k: r[w][k] for k in ("able", "lines", "labels", "rank")}, "lines and Higgs of the real terms", sorted({(x[0], x[2]) for x in r[w]["where"]}))


def window(d):
    """The strings of guarded-build with a recorded D = 0 count, k_Y = 5/3 first: the count of `lists`, and the same with each stored matter parity (families odd, Higgs even)"""
    import sixth_lattices_engine  # noqa: F401
    from b_plus_l_search import load
    from sixth_susy_parity import parities
    G = json.loads((DATA / "guarded_build_results.json").read_text())
    rows = {tuple(o["V"]): o for o in json.loads((DATA / "guarded_build_lists.json").read_text())["rows"]}
    X, tot = {k[1:-4]: r for k, r in stored(d)["guarded"]}, Counter()
    for w in G["window, first pass"] + G["window"] + G["window, every other string without a U(1) left"]:
        V, c = tuple(w["V"]), w["counts"]
        if V not in rows:
            print("  ", V, "not in the stored rows")
            continue
        r = X.get(V)
        o = rows[V]
        res = Counter()
        for p in w["passes"] if isinstance(w["passes"], list) else []:
            if not isinstance(p, dict) or "z" not in p:
                continue
            M = load(o)
            odd = (parities(M)[1] @ np.array(p["z"]) % 2).astype(bool)
            a, (on, _) = M.at, lines(M.P)
            f = {k: [int(i) for i in a[n] if odd[i] == (k not in "HL")] for k, n in {"Q": "Q+", "Qb": "~Q-", "u": "u", "H": "Hu-"}.items()}
            n = tuple(x - y for x, y in zip(count(on[f["Q"]]), count(on[f["Qb"]]) if f["Qb"] else (0,) * 5, strict=True))
            t = M.cubic(np.array(f["Q"]), np.array(f["u"]), np.array(f["H"]))
            res[tuple(sorted(x for x in n if x)), able(n, count(on[f["u"]]), count(on[f["H"]])) if f["H"] else 0, rank(t, len(f["Q"]), len(f["u"]))] += 1
        print("  ", V, "k_Y", round(o["kY"], 3), {k: c.get(k) for k in ("D = 0", "no U(1) left")}, "| without parity: net Q", r["net"] if r else None, "able", r["up"]["able"] if r else None, "| with the stored parities (net Q by line, able, real):", dict(res))
        tot[abs(o["kY"] - 5 / 3) < 1e-3, bool(c.get("no U(1) left")), tuple(sorted({k[1] for k in res}, key=str))] += 1
    print("   (k_Y = 5/3, D = 0 without extra U(1) recorded, numbers able over the stored parities): strings", dict(tot))


def why(d):
    """Readings of the 441 with exactly three Q and no mirror: are the three one multiplet of an unbroken force, or copies of the equal planes?  Members of one multiplet differ by charges of forces, so they share the line."""
    from core_441 import string
    from core_families_states import chirals, irreps, sm_labels
    from core_level2_scan import components
    out = Counter()
    for r in pickle.load(open(Path(d) / "three.pkl", "rb")):
        K = [k for k in r["kinds"] if k["exact"] and k["irreps"].get((0, 1, 1, 1), 0) * k["irreps"].get((1, 0, 1, -1), 0) == 0]
        if not K:
            continue
        S = string(r["n"])
        P = np.array([c[1] for c in chirals(S)])
        root = {tuple(np.round(24 * x).astype(int).tolist()) for x in S.roots()} | {(0,) * 24}
        for k in K:
            lab = sm_labels(P, *k["read"])
            q = irreps(lab)
            c = components(lab, 1 if q.get((0, 1, 1, 1), 0) > q.get((1, 0, 1, -1), 0) else -1)["Q"]
            if len(c) != 3:
                continue
            e = [tuple(np.round(24 * (P[c[i]] - P[c[j]])).astype(int).tolist()) in root for i, j in ((0, 1), (0, 2), (1, 2))]
            on = whole(2 * P[c] @ P[c].T).all()
            out["one line" if on else "two lines or more", "one multiplet or copies" if sum(e) >= 2 else "two joined, one apart" if any(e) else "three apart"] += 1
    print(dict(out))


def light():
    from core_pairs import load30
    from m30_quartic import Quartic
    s, odd = load30()
    on, _ = lines(s.P)
    Q, u, H = ([int(i) for i in s.comp(*a)] for a in ((("3", 2, 1), (1, 0), 1), (("3b", 1, -4), (-1, 0), 0), (("1", 2, 3), (0, 0), -1)))
    N = [int(i) for i in s.comp(("1", 1, 0), (0, 0), 0) if not odd[i]]
    Q, u, H = [i for i in Q if odd[i]], [i for i in u if odd[i]], [i for i in H if not odd[i]]
    key = lambda p: tuple(np.round(24 * p).astype(int).tolist())
    at = defaultdict(list)
    for i in N:
        at[key(s.P[i])].append(i)
    print("lines: Q", {i: int(on[i]) for i in Q}, "u", {i: int(on[i]) for i in u}, "H_u even", {i: int(on[i]) for i in H}, "even neutral fields by line", dict(sorted(Counter(on[N].tolist()).items())))
    E, pat = Quartic(s), Counter()
    for q, x, h in itertools.product(Q, u, H):
        for n in at.get(key(-s.P[q] - s.P[x] - s.P[h]), []):
            v, pole = E.lam(q, x, h, n)
            pat["heavy" if on[q] == on[287] else "light", tuple(int(on[i]) for i in (q, x, h, n)), "pole" if pole else round(abs(v), 2)] += 1
            if abs(v) > 1e-6 and on[q] != on[287]:
                print("   Q", q, "u", x, "H_u", h, "value", n, "| lines", [int(on[i]) for i in (q, x, h, n)], "| |lambda|", round(abs(v), 3))
    print("four-field terms allowed by charge: (Q, lines of Q u H value, |lambda|)", dict(pat))
    for X in (1e-4, 1e-3, 1e-2, .1, 1.):
        print(f"   X = {X}: ratio to the top = lambda / (4 pi^2) g sqrt(X), lambda 12.51, g 0.7: {12.51 / 39.478 * .7 * X**.5:.4f}; two values {(12.51 / 39.478 * .7)**2 * X:.5f}")


if __name__ == "__main__":
    f, *args = sys.argv[1:]
    sys.argv = sys.argv[:1]
    globals()[f](*args)

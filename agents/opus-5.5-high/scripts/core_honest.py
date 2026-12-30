# ruff: noqa: E501, E741
r"""core-honest: how much must the masses of the extra pairs differ for the three forces to meet?  (report core-honest.md, R12860 to R12879)

No vacuum is solved and no mass is fitted: only the charges of the stored strings and one loop.
fields DIR   : every string again from its stored label -> DIR/fields.pkl  (needs sixth_lattices_scan.cpp compiled as DIR/scan, for M58 and M59)
table DIR    : extra pairs, pushes (b_Y, b_2, b_3), pushes per unit of level, and pairs of different kinds that the same product of values makes heavy
run DIR      : least miss with one common mass M; least spread heavy / light that gives 0.5 -> data/core_honest.json
Push of a kind = what one pair adds to the one-loop coefficients of (Y, weak, colour), counted from the weights of all its components: sums of Y^2, (w/2)^2, (a/2)^2.
Run: CORE_DATA=<folder with the stored data> PYTHONPATH=<that repo>/src:<that repo>/agents/opus-5.5-high/scripts:. python core_honest.py <command> DIR
"""
import itertools
import json
import os
import pickle
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

DATA = Path(os.environ.get("CORE_DATA", Path(__file__).resolve().parent.parent / "data"))
OUT = Path(__file__).resolve().parent.parent / "data" / "core_honest.json"
FAMILY = {(3, 2, 1): 3, (-3, 1, -4): 3, (-3, 1, 2): 3, (1, 2, -3): 3, (1, 1, 6): 3}
NAMES = {(3, 2, 1): "Q", (3, 1, 4): "u", (3, 1, -2): "d", (1, 2, 3): "H", (1, 1, 6): "e"}
ORDER = ("M30", "M33", "M36", "M37", "M38", "M43", "M51", "M54", "M56", "M57", "M58", "M59", "M60", "M1", "110")


# ---------- the strings ----------
def put(M):
    """components (a, b, w, 6Y) of the chiral fields and of the massless vectors, and what fixes the mass term: left charge, sector"""
    f = lambda P: np.round(np.c_[P @ np.atleast_2d(M.c).T, P @ np.atleast_2d(M.w)[0], 6 * P @ M.Y]).astype(int)          # noqa: E731
    P, g = np.array(M.P), np.array(M.g)
    assert np.abs(6 * P @ M.Y - f(P)[:, 3]).max() < 1e-3
    return {"x": f(P), "g": f(g), "P": P, "K": np.array(M.K), "k": (2 * float(M.Y @ M.Y), 1, 1), "susy": True}


def fields(D):
    D, out = Path(D), {}
    import core_filter70 as F
    import core_m56
    from core_forces import strings
    for n, M, _ in strings():
        if n in ORDER:
            out[n] = put(M)
            print(n, len(M.P), flush=True)
    for n, c in (("M56", 51), ("110", 110)):
        out[n] = put(core_m56.string(c)[0])
        print(n, len(out[n]["x"]), flush=True)
    A = json.loads((DATA / "core_direct.json").read_text())
    for n, t, small in (("M58", "A11 D7 E6-E6", [200, 41, 12, 19]), ("M59", "D6^4-D6", [16, 28, 40, 17])):
        (D / "core_direct.json").write_text(json.dumps({t: {"one": {"readings": [r for r in A[t]["one"]["readings"] if r["small"] == small]}}}))
        F.HERE = D
        F.build(D)
        R = json.loads((D / "readings.json").read_text())[:-1]
        out[n] = put(F.get(R[0]))
        print(n, len(out[n]["x"]), "readings", len(R), flush=True)
    out["M60"] = m60(D)
    out["M51"] = m51()
    out["M57"] = m57()
    out["M1"] = m1()
    pickle.dump(out, open(D / "fields.pkl", "wb"))


def m60(D):
    """order 3 alone: three copies of everything"""
    import core_second2 as S2
    import core_third as T
    T.TMP = D
    full = json.loads((DATA / "core_second2.json").read_text())
    one = {t: {**e, "list": [r for r in e["list"] if list(r["v"]) == [8, 6, 9, 24]]} for t, e in full.items() if isinstance(e, dict) and e.get("list") and "control" not in t}
    T.stored = lambda: one
    T.build()
    S = [s for s in pickle.load(open(D / "strings.pkl", "rb")) if s["reads"] and "A7" in s["lattice"]]
    assert len(S) == 1, [(s["lattice"], len(s["reads"])) for s in S]
    s = S[0]
    r = s["reads"][0]
    f = lambda P: np.round(S2.table(P, r["c"], r["w"], r["Y"])).astype(int)                                              # noqa: E731
    print("M60", len(s["P"]) * 3, "readings", len(s["reads"]), "kY", 2 * r["Y"] @ r["Y"], flush=True)
    return {"x": np.repeat(f(s["P"]), 3, 0), "g": f(s["roots"]), "P": np.repeat(s["P"], 3, 0), "K": np.repeat(s["cl"], 3), "k": (2 * float(r["Y"] @ r["Y"]), 1, 1), "susy": True}


def m51():
    from core_level2_best import reading
    from core_level2_orders import load
    from core_level2_scan import sm_labels
    os.chdir(DATA.parent / "scripts")
    d = json.loads((DATA / "core_families_h.json").read_text())[271]
    S, _, M = load(d)
    A, B, W, g, lab = reading(S, M)

    def f(P):                                                            # the stored last label is a charge: 6 Y = 6 g W + 3 w + 2 (2 a + b)
        x = np.array(sm_labels(P, A, B, W))
        a, b, w = x[:, :3].T
        return np.c_[x[:, :3], 6 * g * x[:, 3] + 3 * w + 2 * (2 * a + b)].astype(int)
    print("M51", len(lab), flush=True)
    return {"x": f(M.P), "g": f(S.roots()), "P": M.P, "K": M.a, "k": (10 / 3, 2, 2), "susy": True}


def m57():
    import core_hyper as H
    import core_triple as C
    s = C.load()[2]
    G = H.groups(s)
    fr = np.array([*G[1][1], G[4][1][0]])
    f = lambda P: np.round(np.c_[P @ fr.T, -6 * P @ C.Y56]).astype(int)                                                  # noqa: E731
    fe, sc, g = [np.array([p for *_, p, m in s[x] for _ in range(m)]) for x in ("fer", "sca", "vec")] if len(s["vec"][0]) == 4 else [*[np.array([p for *_, p, m in s[x] for _ in range(m)]) for x in ("fer", "sca")], np.array(s["vec"])]
    print("M57", len(fe), len(sc), len(g), flush=True)
    return {"x": f(fe), "s": f(sc), "g": f(g), "P": fe, "K": np.array([k for k, _, _, m in s["fer"] for _ in range(m)]), "k": (2 * float(C.Y56 @ C.Y56), 1, 1), "susy": False}


def m1():
    d = json.loads((DATA / "a2cubed_551D40AD725A_fields.json").read_text())
    G = np.array(d["gram"], float)
    r, y = np.array(d["sm roots a, b, w"]) / 432, np.array(d["6Y functional (6 q gram y / 432)"])
    n = np.array([v @ G @ v for v in r])
    f = lambda P: np.c_[np.round(-(P @ G @ r[:2].T) * 2 / n[:2]), np.round(P @ G @ r[2] * 2 / n[2]), np.round(6 * P @ G @ y)].astype(int)      # noqa: E731
    P = np.array([q["charge"] for q in d["fields"]]) / 432
    print("M1", len(P), "levels", 2 / n, "k_Y", 2 * y @ G @ y, flush=True)
    return {"x": f(P), "g": f(np.array(d["roots"]) / 432), "P": P, "K": np.array([q["m"] for q in d["fields"]]), "k": (2 * float(y @ G @ y), 2, 2), "susy": True}


# ---------- representations ----------
def rep(hw):
    """weights of the colour representation of highest weight hw"""
    t = {(1, 0): 1, (-1, 1): 1, (0, -1): 1}
    b = {(-x, -y): 1 for x, y in t}
    p = lambda A, B: Counter(tuple(map(sum, zip(i, j, strict=True))) for i in A for j in B)                               # noqa: E731
    sq = lambda A: Counter(tuple(map(sum, zip(i, j, strict=True))) for i, j in itertools.combinations_with_replacement(A, 2))   # noqa: E731
    return {(0, 0): Counter({(0, 0): 1}), (1, 0): Counter(t), (0, 1): Counter(b), (1, 1): p(t, b) - Counter({(0, 0): 1}), (2, 0): sq(t), (0, 2): sq(b)}[hw]


COL = {(1, 1): 8, (2, 0): 6, (0, 2): -6, (1, 0): 3, (0, 1): -3, (0, 0): 1}


def irreps(x):
    """Counter {(colour, weak, 6Y)}; neutral ones left out"""
    c, out = Counter(map(tuple, np.asarray(x).tolist())), Counter()
    for hw, n in COL.items():
        for w, y in itertools.product(range(3, -1, -1), sorted({t[3] for t in c})):
            z = c[(*hw, w, y)]
            assert z >= 0
            if z:
                out[n, w + 1, y] += z
                for p, e in rep(hw).items():
                    for j in range(w + 1):
                        c[(*p, w - 2 * j, y)] -= z * e
    assert not any(c.values()), {k: v for k, v in c.items() if v}
    return Counter({k: v for k, v in out.items() if k != (1, 1, 0)})


def push(k):
    """what one pair k + anti-k adds to (b_Y, b_2, b_3); a real kind (8,1), (1,3): one field"""
    n, w, y = abs(k[0]), k[1], k[2] / 6
    T3, T2 = {1: 0, 3: .5, 6: 2.5, 8: 3}[n], w * (w * w - 1) / 12
    return np.array([2 * n * w * y * y, 2 * n * T2, 2 * w * T3]) / (2 if real(k) else 1)


def real(k):
    return k[2] == 0 and k[0] in (1, 8) and k[1] % 2 == 1


def conj(k):
    return (-k[0] if k[0] in (3, -3, 6, -6) else k[0], k[1], -k[2] + 0)


def pairs(r, take=FAMILY, higgs=1):
    """extra pairs {kind: number}; kind = the member with colour 3, 6 or with 6Y > 0"""
    r, out = Counter(r), {}
    for k, n in take.items():
        r[k] -= n
    assert min(r.values()) >= 0, r
    left = {}
    for k in sorted(r, key=lambda k: (k[0] in (-3, -6), k[2] < 0)):
        q = conj(k)
        if k in out or q in out or not r[k] + r[q]:
            continue
        if q == k:
            out[k] = r[k] if real(k) else r[k] / 2                      # (1,2) without charge: two fields make a pair
        else:
            out[k] = min(r[k], r[q])
            if r[k] != r[q]:
                left[k] = r[k] - r[q]
    out[1, 2, 3] = out.get((1, 2, 3), 0) - higgs
    return {k: v for k, v in out.items() if v}, left


def name(k):
    s = NAMES.get(k)
    q = {0: "0", 1: "1/6", 2: "1/3", 3: "1/2", 4: "2/3", 6: "1"}.get(abs(k[2]), str(abs(k[2]) / 6))
    return s or f"({k[0]},{k[1]})_{'-' * (k[2] < 0)}{q}"


def content(f):
    """[(name, number, push of one)] of all extra matter; broken vectors that feel our forces: 'V name' """
    out = []
    ours = Counter({(8, 1, 0): 1, (1, 3, 0): 1})
    g = irreps(f["g"])                                                   # the roots only: the neutral weights of 8 and 3 are missing, so count them by hand
    g.subtract(ours)
    V = {k: n for k, n in pairs(g, {}, 0)[0].items()} if any(g.values()) else {}
    if f["susy"]:
        E, left = pairs(irreps(f["x"]))
        for k, n in E.items():
            out.append((name(k), n - V.get(k, 0), push(k)))               # one chiral pair is eaten by each vector pair
        for k, n in V.items():
            out.append(("V " + name(k), n, -2 * push(k)))
    else:
        E, left = pairs(irreps(f["x"]), higgs=0)
        S, _ = pairs(Counter({k: n / 2 for k, n in irreps(f["s"]).items()}), {}, 0)       # stored with both signs
        for k, n in E.items():
            out.append((name(k), n, 2 / 3 * push(k)))
        for k, n in S.items():
            n = n - V.get(k, 0) / 1 - (.5 if k == (1, 2, 3) else 0)
            out.append(("s " + name(k), n, 1 / 3 * push(k)))
        for k, n in V.items():
            out.append(("V " + name(k), n, -7 / 2 * push(k)))
    return out, left


def load(D):
    return pickle.load(open(Path(D) / "fields.pkl", "rb"))


def roots_fix(f):
    """the zero weights of our own adjoints, so that irreps() can peel them"""
    return np.vstack([f["g"], np.zeros((3, 4), int)])


def table(D):
    S = load(D)
    for n in ORDER:
        f = S[n]
        f["g"] = roots_fix(f)
        L, left = content(f)
        b = sum(m * p for _, m, p in L)
        k = np.array(f["k"])
        print(f"{n:4s} k = ({k[0]:.3f}, {k[1]}, {k[2]}) |", ", ".join(f"{m:g} {q}" for q, m, _ in L), "| push Y, weak, colour", np.round(b, 2), "| per level", np.round(b / k, 2), "| not paired:" if left else "", left or "", flush=True)


# ---------- three forces, one loop ----------
MZ, MF = 91.19, 3e3                                                      # gauginos and higgsinos at 3 TeV; the convention of core_check70.py
A0 = np.array([127.95 * (1 - .23122), 127.95 * .23122, 1 / .1180])
SM, LOW, SUSY = np.array([41 / 6, -19 / 6, -7]), np.array([2 / 3, 2, 2]), np.array([11., 1, -3])
TIE = {"M1": ("(8,1)_0", "(1,3)_0")}                                     # same products of values, same mass (m1-joint.md, R7685)
GRID, SCALES = np.arange(3, 45, .5), (3e3, 1e7, 1e8, 1e9, 1e10, 1e11)


def top(x):
    return 5.27e17 * (4 * np.pi / x)**.5


def need(x, ms, k, susy=True):
    """1/alpha at the string scale without any extra pair, minus the value k x of the string: what the pairs must take away"""
    if not susy:
        return A0 - x * np.array(k) - SM * np.log(top(x) / MZ) / 2 / np.pi
    return A0 - x * np.array(k) - (SM * np.log(ms / MZ) + LOW * np.log(max(ms, MF) / MF) + SUSY * np.log(top(x) / ms)) / 2 / np.pi


def one_mass(L, k, ms, M, susy=True):
    """(least miss, 1/alpha) when every extra pair weighs M (at most the string scale)"""
    b = sum(m * p for _, m, p in L)
    return min((float(np.abs(need(x, ms, k, susy) - b * np.log(top(x) / min(max(M, ms), top(x))) / 2 / np.pi).max()), float(x)) for x in GRID)


def spread(L, k, ms, err=.5, susy=True, deep=False, tie=()):
    """least ratio heavy / light among the pairs, all between m_S and the string scale, that gives a miss of `err`: (ratio, 1/alpha, {kind: mean mass}); None: no masses at all do it.  deep: least ratio string scale / lightest pair instead.  tie: two kinds of equal mass"""
    S, n = np.array([m * p for _, m, p in L]), len(L)
    best, q = None, [t[0] for t in L]
    eq = np.array([[(t == tie[0]) - (t == tie[1]) for t in q] + [0, 0]], float) if tie else None
    for x in GRID:
        r, T = need(x, ms, k, susy), np.log(top(x) / ms) / 2 / np.pi
        # unknowns: mean of ln(top / mass) / 2 pi of every kind; a = the heaviest, r = spread
        A = np.vstack([np.c_[S.T, np.zeros((3, 2))], np.c_[-S.T, np.zeros((3, 2))], np.c_[-np.eye(n), np.ones(n), np.zeros(n)], np.c_[np.eye(n), -np.ones(n), -np.ones(n)], np.r_[np.zeros(n), 1, 1][None]])
        z = linprog(np.r_[np.zeros(n), float(deep), 1], A_ub=A, b_ub=np.r_[r + err, -r + err, np.zeros(2 * n), T], A_eq=eq, b_eq=None if eq is None else [0.], bounds=[(0, None)] * (n + 2))
        if z.status == 0 and (best is None or z.fun < best[0]):
            best = (z.fun, x, z.x[:n])
    if best is None:
        return None
    return float(np.exp(2 * np.pi * best[0])), float(best[1]), {q: float(top(best[1]) * np.exp(-2 * np.pi * t)) for (q, _, _), t in zip(L, best[2], strict=True)}


def extra(f):
    f["g"] = roots_fix(f)
    return [t for t in content(f)[0] if np.abs(t[2]).max() and t[1]]


def bare():
    """the three strengths at the string scale without extra pairs, in units of the level: what is missing is a difference, and equal pushes cannot change it"""
    for ms in SCALES:
        for n, k in (("k_Y 5/3", (5 / 3, 1, 1)), ("k_Y 7/3", (7 / 3, 1, 1)), ("k_Y 3", (3, 1, 1)), ("levels 10/3, 2, 2", (10 / 3, 2, 2))):
            m, x = one_mass([], k, ms, 1e19)
            a = (need(x, ms, k) + x * np.array(k)) / k
            print(f"m_S {ms:.0e} {n}: least miss {m:.2f} at 1/alpha {x} | 1/alpha per level (Y, weak, colour)", np.round(a, 2), "| weak - Y, weak - colour", np.round(a[1] - a[[0, 2]], 2))


def groups(D):
    """pairs that the same product of values makes heavy: sum of the two left charges (and of the two sectors) equal.  {kind: rank} for every product that serves colour and the weak force at once"""
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import maximum_bipartite_matching as match
    for n in ORDER:
        f = load(D)[n]
        if not f["susy"]:
            continue
        X, P, K, G = f["x"], np.asarray(f["P"], float), np.asarray(f["K"]), defaultdict(dict)
        num = {q: m for q, m, _ in extra(f)}
        for a, w, y in ((0, 0, 3), (0, 0, 6), (1, 0, -2), (1, 0, 1), (1, 0, 4), (0, 1, 3), (0, 1, 0), (1, 1, 1)):
            k = (3 if a else 1, w + 1, y)
            if not num.get(name(k), 0) > 0:
                continue
            I, J = (np.flatnonzero((X == (a * s, 0, w * s, y * s)).all(1)) for s in (1, -1))
            s = np.round(720 * (P[I][:, None] + P[J][None])).astype(int).reshape(len(I) * len(J), -1)
            e = np.array([[(3 - u - v) % 3 if min(u, v) >= 0 else 9 for v in K[J]] if n == "M60" else [(u + v) % 6 for v in K[J]] for u in K[I]]).ravel()
            u, at = np.unique(np.c_[s, e], axis=0, return_inverse=True)
            at = at.reshape(len(I), len(J))
            for z in range(len(u)):
                r = int((match(csr_matrix(at == z)) >= 0).sum())
                G[tuple(u[z])][name(k)] = min(r, int(np.ceil(num[name(k)])))
        col, weak = {"d", "u", "(3,1)_1/6", "Q"}, {"H", "(1,2)_0", "Q"}
        B = [g for g in G.values() if col & set(g) and weak & set(g)]
        print(f"{n:4s} products of charges {len(G)}, that serve a coloured and a weak pair at once {len(B)}, the largest:", sorted(B, key=lambda g: -min(sum(g.get(q, 0) for q in col), sum(g.get(q, 0) for q in weak)))[:3], flush=True)


def run(D):
    S, out = load(D), {}
    for n in ORDER:
        f = S[n]
        L, k, su = extra(f), f["k"], f["susy"]
        b = sum(m * p for _, m, p in L)
        o = out[n] = {"k": k, "pairs": [[q, m, p.tolist()] for q, m, p in L], "push": b.tolist(), "per level": (b / np.array(k)).tolist(), "scale": {}}
        for ms in SCALES if su else (MZ,):
            m = {f"{M:.0e}": one_mass(L, k, ms, M, su) for M in 10**np.arange(np.ceil(np.log10(ms)), 18.1, 1.)}
            a, c = (spread(L, k, ms, susy=su, deep=q, tie=TIE.get(n, ())) for q in (False, True))
            o["scale"][f"{ms:.0e}"] = {"one mass M: (miss, 1/alpha)": m, "least heavy / light": a, "least string scale / light": c}
        print(n, flush=True)
    OUT.parent.mkdir(exist_ok=True)
    OUT.write_text(json.dumps({"what": "core-honest: extra pairs, one-loop pushes (Y, weak, colour) and spread of masses", "strings": out}, separators=(",", ":")) + "\n")


def show(ms="1e+08"):
    S = json.loads(OUT.read_text())["strings"]
    z = lambda o: o["scale"].get(ms) or o["scale"]["9e+01"]                                                                 # noqa: E731
    for n, o in sorted(S.items(), key=lambda t: (z(t[1])["least heavy / light"] or [1e99])[0]):
        q = z(o)
        m, a, c = q["one mass M: (miss, 1/alpha)"], q["least heavy / light"], q["least string scale / light"]
        g = min(m, key=lambda t: m[t][0])
        print(f"{n:4s} per level", np.round(o["per level"], 1), "| miss for one mass:", " ".join(f"{t}:{v[0]:.1f}" for t, v in m.items()), f"| best {g} |", "none" if a is None else f"spread {a[0]:.1e} at {a[1]}: " + ", ".join(f"{u} {v:.0e}" for u, v in a[2].items()) + f" | string scale / lightest at least {c[0]:.1e} at {c[1]}", "| spread by m_S", [None if v["least heavy / light"] is None else float(f"{v['least heavy / light'][0]:.1e}") for v in o["scale"].values()])


def vary(D):
    """does the order of the strings depend on choices?  m_S = 1e8 GeV"""
    global MF
    S = load(D)
    for n in ORDER:
        f = S[n]
        L, k, su, ms = extra(f), f["k"], f["susy"], 1e8
        g = lambda **a: (lambda z: None if z is None else float(f"{z[0]:.1e}"))(spread(L, k, ms, susy=su, **{"tie": TIE.get(n, ())} | a))              # noqa: E731, B023
        r = {f"miss {e}": g(err=e) for e in (.25, .5, 1., 1.5)}
        MF = 1e8
        r["gauginos at m_S"] = g()
        MF = 3e3
        if n in TIE:
            r["octet and triplet free"] = g(tie=())
        if any(q.startswith("V ") for q, _, _ in L):                       # broken vectors all at the string scale: they drop out
            v, L = L, [t for t in L if not t[0].startswith("V ")]
            r["broken vectors at the string scale"] = g()
            L = v
        one = min(one_mass(L, k, ms, M, su)[0] for M in 10**np.arange(8, 18.1, .25))
        print(f"{n:4s} best single mass {one:.2f} |", r, flush=True)


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])

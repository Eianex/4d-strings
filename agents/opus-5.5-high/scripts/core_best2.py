# ruff: noqa: E501, E731, E741
r"""core-best2: which doublet is the light H_u at the stored points of M1, M61 and M62, and does the top's coupling rest on exact or on guessed coefficients?  (report core-best2.md, R15740 to R15759)

higgs KEY SECS : at every stored point of KEY = M1 | M1x (with field 104.0) | M61 | M62 | M62x (repaired): the H L block and the up matrix with
                 (i) products of up to four fields only (exact coefficients), (ii) the longer ones added with size one times 1/3, 1, 3 and the eight stored sets of phases (seeds 100 to 107 of the line, no new ones)
m56            : the same question for M56 with the program of core_check70.py, and the number of coefficients its top needs
needs KEY I    : the guessed products that matter at stored point number I
mass KEY TAG C... : top mass for couplings C g_st at the string, with the pairs stored for that point
Nothing is solved, moved or searched.  Coefficients in units where W = g_st (table), so cubic C3 = 1 means coupling g_st = 2^(1/2) g at levels (10/3, 2, 2).
Run: WORK=<folder> CORE_DATA=<data> PYTHONPATH=../../../src:. python core_best2.py <command>     WORK/M1, M61, M62: L.pkl and, but for M1, quartic.json and a2cubed_KEY_fields.json, made by the commands of core_best2.txt
"""
import itertools
import json
import pickle
import sys
import time
from collections import defaultdict

import core_proton as C
import numpy as np

C.PART |= {"yu": ("Q", "u", "H")}
R = lambda f: json.loads((C.DATA / f).read_text())
TOP = {"L": 6, "Q": 5, "yu": 4}                                                  # longest products listed, in values
SHOW = lambda v, t=.01: "  ".join(f"{n} {x:.3f}" for x, n in sorted(((float(x), n) for n, x in v.items() if x > t), reverse=True))


def points(key):
    """{label: (names, log|v| and phase, signs of the raw table?, exact zeros)}"""
    if key == "M61":
        return {"38 values": (*C.points("M61")["38 values"][:3], C.points("M61")["40 values, withdrawn"][3]), "40 values, no equilibrium": C.points("M61")["40 values, withdrawn"]}
    if key == "M62":
        return C.points("M62")
    if key == "M62x":
        z = R("core_pairtest.json")["repaired"]
        return {f"repaired {i}": (z["on"], np.array(p["log values, phases"], float).reshape(2, -1).T, False, []) for i, p in enumerate(z["points"])}
    if key == "M1":
        return {k: v for k, v in C.points("M1").items() if k != "37 values"}
    z = R("core_dpair.json")
    return {k: (z[k]["names"], np.array(z[k]["log values"], float), True, z[k]["exact_zeros"]) for k in ("P1+0.05", "P2+0.2,56=0.01")}


def listed(s, key, tag, secs):
    """{part: {charged fields: [products]}}, order by order until the clock stops; kept in WORK"""
    fn, t0 = C.WORK / f"best2.{key}.{tag}.pkl", time.time()
    d = pickle.loads(fn.read_bytes()) if fn.exists() else {}
    for k in range(max(TOP.values()) + 1):
        for p in ("yu", "L", "Q"):
            if k > TOP[p] or (p, k) in d:
                continue
            if time.time() - t0 > float(secs):
                pickle.dump(d, open(fn, "wb"))
                return d, False
            d[p, k] = {f: [tuple(int(i) for i in r) for r in s.p.t.rows(list(f), k)] for f in s.todo(p)}
    pickle.dump(d, open(fn, "wb"))
    return d, True


def key_(p, f, r):
    return f"{p} {f} {tuple(sorted(r))}"


def spelled(zeros):
    """stored exact zeros (part, charged fields, places in the list of all neutral fields), with the places sorted"""
    return {key_(p, a + ")", (int(i) for i in b.strip("(), ").split(",") if i.strip())) for z in zeros for p, _, q in [z.partition(" ")] for a, _, b in [q.partition(") ")]}


def tables(s, d, q, x, dead):
    """{part: (matrix of the exact products, matrix of the longer ones)}"""
    out = {}
    for p in TOP:
        A = np.zeros((2, *(len(s.T[t]) for t in C.PART[p])), complex)
        for (a, k), z in d.items():
            for f, r in z.items() if a == p else ():
                i = tuple(s.T[t].index(j) for t, j in zip(C.PART[p], f, strict=True))
                for w in r:
                    if key_(p, f, (s.p.on[j] for j in w)) not in dead:
                        A[(int(len(f) + k > 4), *i)] += q.coef([*f, *(s.p.t.on[j] for j in w)], len(f)) * np.prod(x[list(w)])
        out[p] = A
    return out


def light(X):
    """light H_u of the nearest matrix without determinant, and of every single entry tuned: weights by row"""
    u = np.linalg.svd(X)[0][:, -1].conj()
    one, n = [], len(X)
    for a, b in itertools.product(range(n), repeat=2):
        m = np.linalg.det(np.delete(np.delete(X, a, 0), b, 1)) if n > 1 else 1.
        if abs(m) > 1e-12 * abs(X).max()**(n - 1):
            Z = X.copy()
            Z[a, b] = 0
            Z[a, b] = -np.linalg.det(Z) / (m * (-1)**(a + b))
            one.append((abs(Z[a, b] - X[a, b]), a, b, np.linalg.svd(Z)[0][:, -1].conj()))
    return u, one


def null(A):
    """light states of the second kind, by numerical rank: a pair without any product stays light"""
    _, w, v = np.linalg.svd(A)
    return v[int((w > 1e-12 * max(w.max(initial=0), 1e-300)).sum()):].conj().T


def look(s, M, U, D, f):
    """(light H_u, singles, coupling of the heaviest up) with the guessed part times f"""
    L, Q, Y = (M[p][0] + f * M[p][1] for p in ("L", "Q", "yu"))
    h, one = light(L[np.ix_(U, D)])
    n = null(Q)
    g = lambda v: np.linalg.svd(n.T @ np.einsum("quh,h->qu", Y[:, :, U], v), compute_uv=False)
    return h, one, g


def higgs(key, secs="45"):
    import m1_m4_physics as ph
    P, S, old = points(key), None, None
    name = key.rstrip("x")
    res = {}
    for tag, (lab, (names, y, sign, dead)) in enumerate(P.items()):
        if S is None or names != old:
            S, old, first = C.String(name, names), names, tag
        s, nm = S, S.p.t.c.name
        d, full = listed(s, key, first, secs)
        v = np.exp(y[:, 0] + 1j * y[:, 1])
        x = v * [s.p.ex.s[j] for j in s.p.t.on] if sign else v
        e = s.p.every(np.r_[np.log(abs(x)), np.angle(x)])[0]
        print(f"\n== {key}, {lab}: {len(x)} values, largest F over its terms, to four fields {abs(e[:2 * s.p.ne]).max():.0e} ({int((np.hypot(*e[:2 * s.p.ne].reshape(2, -1)) > .01).sum())} of {s.p.ne} equations above 0.01), D {abs(e[2 * s.p.ne:]).max() / 30:.0e}; listed", {p: max(k for a, k in d if a == p) for p in TOP}, "" if full else "CLOCK", flush=True)
        H, Lp = [s.red(s.c[j]) for j in s.T["H"]], [s.red(s.c[j]) for j in s.T["L"]]
        cl = [(U, D) for h in dict.fromkeys(H) for U in [[i for i, c in enumerate(H) if c == h]] for D in [[i for i, c in enumerate(Lp) if c == s.red(s.m.t - np.array(h))]] if len(U) == len(D)]
        assert cl, "no class with as many H as L"
        for U, D in cl:
            hn = [nm[s.T["H"][i]] for i in U]
            print("   block H", hn, "x L", [nm[s.T["L"][i]] for i in D])
            M = tables(s, d, ph.Physics(None, None, None, 100, True, s.p), x, spelled(dead))
            print("   exact part of the block\n", np.round(abs(M["L"][0][np.ix_(U, D)]), 5), "\n   guessed part, first phases\n", np.round(abs(M["L"][1][np.ix_(U, D)]), 5))
            for (i, j, k) in np.argwhere(abs(M["yu"][0]) > 1e-9):
                if k in U:
                    f = tuple(s.T[t][a] for t, a in zip("QuH", (i, j, k), strict=True))
                    r = [w for n in (0, 1) for w in d["yu", n].get(f, [])]
                    print("   exact up product", " ".join(nm[a] for a in f), "|", [" ".join(nm[s.p.t.on[a]] for a in w) or "-" for w in r], f"{abs(M['yu'][0][i, j, k]):.4f}")
            rows = defaultdict(list)
            for seed in C.SEEDS:
                M = tables(s, d, ph.Physics(None, None, None, seed, True, s.p), x, spelled(dead))
                for f in (0., 1 / 3, 1., 3.):
                    if f == 0. and seed != C.SEEDS[0]:
                        continue
                    h, one, g = look(s, M, U, D, f)
                    a = g(h)
                    b = np.linalg.svd(null(M["Q"][0] + f * M["Q"][1]).T @ np.einsum("quh,h->qu", M["yu"][0][:, :, U], h), compute_uv=False)
                    rows[f].append((abs(h)**2, a[0], b[0], a[1] / max(a[0], 1e-300), [(z, i, j, abs(w)**2, g(w)[0]) for z, i, j, w in one]))
            for f, r in rows.items():
                w = np.array([q[0] for q in r])
                print(f"   guessed part x {f:.2f}: H_u median", SHOW(dict(zip(hn, np.median(w, 0), strict=True))), "| range of the first", np.round([w[:, np.median(w, 0).argmax()].min(), w[:, np.median(w, 0).argmax()].max()], 3),
                      f"| top / g_st {min(q[1] for q in r):.3f} to {max(q[1] for q in r):.3f}, from exact products alone {min(q[2] for q in r):.3f} to {max(q[2] for q in r):.3f} | second / first {min(q[3] for q in r):.3f} to {max(q[3] for q in r):.3f}", flush=True)
            one = [q for r in rows[1.] for q in r[4]]
            for i, j in sorted({q[1:3] for q in one}):
                z = [q for q in one if q[1:3] == (i, j)]
                print(f"      tuned by the entry {hn[i]} x {nm[s.T['L'][D[j]]]} alone (moved by {np.median([q[0] for q in z]):.1e}): H_u", SHOW(dict(zip(hn, np.median([q[3] for q in z], 0), strict=True)), .05), f"| top / g_st {min(q[4] for q in z):.3f} to {max(q[4] for q in z):.3f}")
            res[lab] = {"H": hn, **{f"guessed x {f:.2f}": {"weights, median": [round(float(q), 4) for q in np.median([z[0] for z in r], 0)], "top over g_st": [round(float(t(z[1] for z in r)), 4) for t in (min, max)], "exact products alone": [round(float(t(z[2] for z in r)), 4) for t in (min, max)]} for f, r in rows.items()}}
    store(key, res)

def needs(key, which="0", least=".05"):
    """guessed products that matter for the top at one stored point: in the H L block, and in the up matrix of the doublets with more than 5 % of the light H_u; size = |values| x coefficient one, compared with the largest of its row or matrix"""
    import m1_m4_physics as ph
    lab, (names, y, sign, dead) = list(points(key).items())[int(which)]
    s = C.String(key.rstrip("x"), names)
    first = next(i for i, v in enumerate(points(key).values()) if v[0] == names)
    d, _ = listed(s, key, first, 60)
    v, nm = np.exp(y[:, 0] + 1j * y[:, 1]), s.p.t.c.name
    x = v * [s.p.ex.s[j] for j in s.p.t.on] if sign else v
    q, dead = ph.Physics(None, None, None, 100, True, s.p), spelled(dead)
    print(key, lab)
    tot = {}
    for p in ("L", "yu"):
        z = []
        for (a, k), t in d.items():
            for f, r in t.items() if a == p else ():
                for w in r:
                    if key_(p, f, (s.p.on[j] for j in w)) not in dead:
                        z.append((float(abs(q.coef([*f, *(s.p.t.on[j] for j in w)], len(f)) * np.prod(x[list(w)]))), len(f) + k > 4, f, w))
        rows = defaultdict(float)
        for a, _, f, _ in z:
            if p == "L":
                rows[f[0]] = max(rows[f[0]], a)
        big = max(a for a, *_ in z)
        n = 0
        for a, g, f, w in sorted(z, key=lambda t: -t[0]):
            if a > float(least) * (rows[f[0]] if p == "L" else big):
                n += g
                print("  ", p, "GUESSED" if g else "exact  ", f"{a:.2e}", " ".join(nm[j] for j in f), "|", " ".join(nm[s.p.t.on[j]] for j in w) or "-")
        tot[p] = n
    print("   guessed products above the cut:", tot, flush=True)
    store("needs", {f"{key} {lab}": tot})


def m56(draws="8"):
    """M56 at its 28 values with core_check70.Up: weight of the four H_u, and the products of its top"""
    import core_check70 as K
    v, U = K.point_values(), K.Up()
    out = {}
    print("masses of the H_u, least number of values (rows H_d, columns H_u)", K.HU)
    for p in K.HD:
        print("  ", p, [next((n for n in range(7) for k in U.m[p, h][n] if abs(K.value((p, h), k, v)[0]) > 1e-9 * K.value((p, h), k, v)[1]), None) for h in K.HU])
    for tune in itertools.product(K.HD, K.HU):
        r = []
        for sd in range(int(draws)):
            try:
                h, m = U(v, sd, tune)
            except (np.linalg.LinAlgError, ZeroDivisionError):
                continue
            if np.isfinite(h).all():
                r.append([*(abs(h)**2), *np.linalg.svd(m)[1]])
        if r:
            w = np.median(r, 0)
            out[f"{tune[0]} {tune[1]}"] = [round(float(t), 4) for t in w]
            print("   entry", tune, "tuned: weights", np.round(w[:4], 3), "| 100 from", round(min(t[1] for t in r), 3), "| ups in units of g", np.round(w[4:], 3), "| heaviest from", round(min(t[4] for t in r), 2), "to", round(max(t[4] for t in r), 2), flush=True)
    z = [(U.f**n * abs(K.value((p, q, 100), k, v)[1]), p, q, k) for p in K.QS for q in K.US for n in range(6) for k in U.y[p, q, 100][n]]
    z.sort(reverse=True)
    print("   products of Q u and the doublet 100 with up to five values:", len(z))
    for cut in (.3, .1, .05):
        print("     above", cut, "of the largest:", sum(a > cut * z[0][0] for a, *_ in z))
    for a, p, q, k in z[:8]:
        print("    ", f"{a:.3f}", p, q, 100, "|", *k)
    store("M56", {"tuned entry: weights of 60 100 182 183, ups": out, "products of 100, above 0.3, 0.1, 0.05 of the largest": [sum(a > c * z[0][0] for a, *_ in z) for c in (.3, .1, .05)]})


def mass(key, tag, *cs):
    """top mass for couplings CS in units of g_st at the string, with the pairs stored for the point (median of the stored draws)"""
    import core_forces1 as cf
    import core_topmass as T
    r = R("core_m61vac.json")["draws 38"] if key == "M61" else R("core_dpair.json" if "+" in tag else "core_m1both.json")[tag]["draws"]
    P = [(np.array(cf.PUSH[k]) * (.6, 1, 1), float(np.median([q[k][i] for q in r]))) for k in "QdeL8W" for i in range(len(r[0][k]))]
    T.pairs = lambda *_: P
    for c in map(float, cs):
        out = [T.solve(lambda g, c=c: c * g, ms, "x") for ms in (1.5e7, 1e8)]
        print(key, tag, f"coupling {c:.3f} g_st = {2**.5 * c:.2f} g: top", [round(float(o[0]), 1) for o in out], "GeV for m_S 1.5e7, 1e8 | tan beta", [round(float(o[1]), 2) for o in out], flush=True)
        store("mass", {f"{key} {tag} {c:.3f}": [round(float(o[0]), 1) for o in out]})



def store(key, new):
    fn = C.HERE / "core_best2.json"
    d = json.loads(fn.read_text()) if fn.exists() else {}
    d[key] = d.get(key, {}) | new
    fn.write_text(json.dumps(d, indent=0) + "\n")


if __name__ == "__main__":
    import warnings
    warnings.filterwarnings("ignore")
    globals()[sys.argv[1]](*sys.argv[2:])

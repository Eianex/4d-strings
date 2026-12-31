# ruff: noqa: E501
"""build-true61: M61 (7FC8358B7819) and M62 (8F71D8187AE6) with the couplings of the string  (report build-true61.md)

triangles M       : every exact four-field coefficient of the string with one unturned field, by the angles of the three turned ones in its plane; closed rule against the older exact integrals
three M           : which triples of turned fields close, and for which of them all planes with a triangle have the same one
products M K [B]  : at the stored point (34 values in M62, 38 in M61): every mass product with up to K values, number of turned fields, exact zero test (generic_count_zeros.Rule, at most two fields of order-two type), -> WORK/M.p.json
force M K         : the same for the products of the F equations
ranks M           : rank of every mass block with the products allowed by charges, and with the zeros put in
WORK = scratch with 7FC8358B7819.pkl, 8F71D8187AE6.pkl (allorders_labels), M61.f.pkl, M62.f.pkl (real_w.fields); DATA = folder with core_pairtest.json, core_m61vac.json, core_m61_w.json, core_m62_quartic.json
"""
import itertools
import json
import os
import pickle
import sys
import time
from collections import Counter, defaultdict
from math import gamma, log2, pi, prod
from pathlib import Path

import numpy as np

WORK, DATA = Path(os.environ["WORK"]), Path(os.environ["DATA"])
KEY = {"M61": "7FC8358B7819", "M62": "8F71D8187AE6"}
LAM = 2.235260532105804                                             # A(2,2,2) / (2 pi sqrt 3)


def data(f):
    return json.loads((DATA / f"{f}.json").read_text())


def area(a):
    """pi prod Gamma(a/6) / Gamma(1 - a/6), a in sixths; 0 if one side does not turn"""
    return 0.0 if 0 in a else pi * prod(gamma(x / 6) / gamma(1 - x / 6) for x in a)


class Model:
    def __init__(s, m):
        import core_m62 as K
        s.m, s.l = m, K.Lister(KEY[m])
        c = s.c = s.l.c
        s.blocks = K.B
        s.at = {n: i for i, n in enumerate(c.name)}
        if m == "M62":
            on = data("core_pairtest")["repaired"]["on"]
        else:
            v, nm = data("core_m61vac"), data("core_m61_w")["names"]
            on = [nm[i] for i in v["raw38"]]
        s.on = [s.at[n] for n in on]
        s.every = s.l.neu.copy()
        s.l.neu = np.array(s.on)
        s.l.h = c.h[s.l.neu]
        s.turned = [tuple(map(int, g)) != (0, 0) for g in c.g]
        s.half = [int(g[0]) % 2 for g in c.g]

    def fields(s):
        """amplitude, and for every multiplet component of Content the number of the amplitude field of a given weight"""
        from generic_count_zeros import Rule
        s.rule = Rule(str(WORK / f"{s.m}.f.pkl"), str(WORK / f"{s.m}.rule.json"))
        with open(WORK / f"{s.m}.f.pkl", "rb") as h:
            f = pickle.load(h)["f"]
        import real_w
        new = real_w.load(str(WORK / f"{s.m}.f.pkl"))[2]
        s.num = defaultdict(list)
        for i, x in enumerate(f):
            if i in new:
                s.num[(tuple(map(int, x[1])), tuple(x[0]), tuple(int(v) for v in x[5]))].append(new[i])

    def find(s, j, w):
        return s.num.get((tuple(int(x) for x in w), tuple(map(int, s.c.g[j])), tuple(int(-x) for x in s.c.r[j])), [])

    def numbers(s, f):
        """amplitude numbers of one choice of components with total charge zero (all choices are tied by the unbroken gauge group); None if a state with an oscillator enters"""
        c = s.c
        ch = [i for i in f if c.type[i] != "1"]
        rest = [i for i in f if c.type[i] == "1"]
        goal = -c.q[rest].sum(0) if rest else np.zeros(22, int)
        legs = [list(c.legs[i]) if c.legs[i] else [tuple(c.q[i].tolist())] for i in ch]
        good = None
        for ws in itertools.product(*legs):
            if (np.sum(ws, 0) == goal).all() if ch else True:
                q = [s.find(i, w) for i, w in zip(ch, ws, strict=True)] + [s.find(i, c.q[i]) for i in rest]
                if all(q):
                    good = q
                    break
        return good

    def test(s, f):
        """zero / free / many (four or more fields of order-two type: no test) / none"""
        if sum(s.half[i] for i in f) > 2:
            return "many"
        q = s.numbers(f)
        if q is None:
            return "none"
        got = {s.rule.one(tuple(sorted(x))) for x in itertools.product(*q)}
        return "zero" if got == {"zero"} else "free"


def triangles(m="M62"):
    with open(WORK / f"{m}.f.pkl", "rb") as h:
        d = pickle.load(h)
    n, r = [tuple(x[0]) for x in d["f"]], np.array([x[5] for x in d["f"]], int)
    if m == "M62":
        lam = [(tuple(t), v) for t, v in data("core_m62_quartic")["lambda"]]
    else:
        w = data("core_m61_w")
        at = defaultdict(list)
        for i, x in enumerate(d["f"]):
            at[tuple(map(int, x[1]))].append(i)
        lam = [(tuple(at[tuple(w["charge"][i])][0] for i in t), v) for t, v in w["lam"] if all(len(at[tuple(w["charge"][i])]) == 1 for i in t)]
        print("products of neutral fields with one state per charge", len(lam), "of", len(w["lam"]))
    out = defaultdict(Counter)
    for q, v in lam:
        u, t = [i for i in q if n[i] == (0, 0)], [i for i in q if n[i] != (0, 0)]
        if len(u) != 1:
            out[f"{len(u)} unturned"]["zero" if abs(v) < 1e-6 else "not zero"] += 1
            continue
        p = int(np.argmax(r[u[0]]))
        a = tuple(sorted(int(r[i][p]) for i in t))
        x = abs(v) / (area(a) / 2 / pi / 3**.5) if area(a) else abs(v)
        out[a]["zero" if x < 1e-6 else f"2^({2 * log2(x):.3f}/2)", f"{sum(n[i][0] % 2 for i in q)} of order-two type"] += 1
    for k, v in out.items():
        print(m, "angles in the plane of the unturned field (sixths)", k, "area / area of 2,2,2:", round(area(k) / area((2, 2, 2)), 4) if isinstance(k, tuple) else "", dict(v))


def three(m="M62"):
    with open(WORK / f"{m}.f.pkl", "rb") as h:
        d = pickle.load(h)
    r = sorted({(tuple(x[0]), tuple(int(v) for v in x[5])) for x in d["f"] if tuple(x[0]) != (0, 0)})
    c = Counter()
    for t in itertools.combinations_with_replacement(r, 3):
        if sum(x[0][0] for x in t) % 6 or sum(x[0][1] for x in t) % 3 or any(sum(x[1][p] for x in t) != 6 for p in range(3)):
            continue
        a = [tuple(sorted(x[1][p] for x in t)) for p in range(3)]
        z = {x for x in a if 0 not in x}
        c[len(z), sum(0 in x for x in a)] += 1
        print("  ", [x[1] for x in t], "triangles by plane", ["none" if 0 in x else x for x in a])
    print(m, "(different triangles, planes without one): number of classes", dict(c))


def products(m="M62", most="5", which="", secs="95"):
    t0, s, p = time.time(), Model(m), WORK / f"{m}.p.json"
    s.fields()
    out = json.loads(p.read_text()) if p.exists() else {}
    for b, z in s.blocks.items():
        if (which and b not in which.split(",")) or not all(x in s.l.T for x in z):
            continue
        for f in itertools.product(*(s.l.T[x] for x in z)):
            if (b == "ye" and f[0] >= f[2]) or (b in "8W" and f[0] > f[1]):
                continue
            for k in range(int(most) + 1 - (b[0] == "y")):
                for t in s.l.rows(f, k):
                    v = [int(s.l.neu[i]) for i in t]
                    key = b + " | " + " ".join(s.c.name[i] for i in f) + " | " + " ".join(s.c.name[i] for i in v)
                    if key in out:
                        continue
                    if time.time() - t0 > float(secs):
                        p.write_text(json.dumps(out)), s.rule.save()
                        print("stopped by time, stored", len(out))
                        return
                    g = [*f, *v]
                    n3 = sum(s.turned[i] for i in g)
                    out[key] = [n3, sum(s.half[i] for i in g), "cubic" if len(g) == 3 else s.test(g)]
    p.write_text(json.dumps(out)), s.rule.save()
    c = defaultdict(Counter)
    for key, v in out.items():
        c[key.split(" | ")[0]][v[2]] += 1
    print(m, "to", most, "values", {k: dict(v) for k, v in c.items()}, "| all", dict(Counter(v[2] for v in out.values())), "| tests cut by the clock", s.rule.cut, "| seconds", round(time.time() - t0))


TINY = {"Q | 33.0 124.0 | 10.3 42.0 56.0 102.0 109.0", "Q | 33.0 124.0 | 10.3 42.0 56.0 104.0 108.0"}     # integral 0.000 +- 0.002


def masses62(draws="2", pair="1e13", scale="1"):
    """M62 at its eight stored points: pairs Q, d, e, H with coefficients of size 0.5 to 1.5 times SCALE^(values - 1) and a free phase, (a) every product allowed by charges, (b) with the zeros;
    the doublet pair without short product is held at PAIR GeV, one Higgs pair is tuned; miss of the three forces with a free common strength, masses free by a factor 1 or 3 (core_recheck)"""
    import core_forces1 as cf
    import core_recheck as R
    s, z = Model("M62"), data("core_pairtest")["repaired"]
    n, P = len(z["on"]), json.loads((WORK / "M62.p.json").read_text())
    F, MS = 1.12 * LAM, 1.12 * 1.217e18
    X = [{a: np.exp(float(p["log values, phases"][i]) + 1j * float(p["log values, phases"][n + i])) for i, a in enumerate(z["on"])} for p in z["points"]]
    hu = s.c.d["chars"][72]["phases"]["Hu"]
    res = defaultdict(list)
    for x in X:
        for d in range(int(draws)):
            for case in "ab":
                rng, M, T = np.random.default_rng(100 + d), {}, {}
                for b in "QdeL":
                    T[b] = [[s.c.name[j] for j in s.l.T[t]] for t in s.blocks[b]]
                    M[b] = np.zeros([len(v) for v in T[b]], complex)
                for key, v in P.items():
                    b, f, w = (key + " ").split(" | ")
                    if b not in M:
                        continue
                    w = w.split()
                    c = rng.uniform(.5, 1.5) * np.exp(2j * np.pi * rng.random()) * float(scale)**(len(w) - 1)
                    if case == "b" and (v[2] == "zero" or key in TINY):
                        continue
                    i, j = f.split()
                    M[b][T[b][0].index(i), T[b][1].index(j)] += c * F**(len(w) - 1) * np.prod([x[a] for a in w])
                sv = {b: np.sort(np.linalg.svd(M[b], compute_uv=False) * MS) for b in "Qde"}
                U, D = ([i for i, a in enumerate(T["L"][q]) if s.c.d["chars"][72]["field"][s.at[a]] == hu] for q in (0, 1))
                h = np.linalg.svd(M["L"][np.ix_(U, D)], compute_uv=False) * MS
                o = np.linalg.svd(np.delete(np.delete(M["L"], U, 0), D, 1), compute_uv=False) * MS
                m = {**{b: [float(q) for q in v] for b, v in sv.items()}, "L": [float(q) for q in h[:-1]] + [float(q) for q in o[:-1]] + [float(pair)]}
                p = [(b, max(q, 1e8)) for b in "QdeL" for q in m[b]]
                S = R.runs(p, cf.K1, cf.PUSH)
                e = [R.free(lambda y, f=f, S=S: R.miss(*S, 1e8, y, f, f, high=cf.high))[0] for f in (1, 3)]
                q = np.linalg.svd(M["Q"])[2][len(M["Q"]):]                          # light Q: null space of the mass matrix
                w = np.linalg.svd(M["L"][np.ix_(U, D)])[0][:, -1]
                m["top"] = np.linalg.norm(q[:, T["Q"][1].index("124.0")]) * abs(w[[T["L"][0][i] for i in U].index("21.0")])
                res[case].append((m, e))
    for case in "ab":
        r = res[case]
        print({"a": "allowed by charges", "b": "with the zeros    "}[case], "| lightest Q pair", *(f"{q:.0e}" for q in np.quantile([a["Q"][0] for a, _ in r], (0, .5, 1))), "| two lightest d", *(f"{q:.0e}" for i in (0, 1) for q in np.quantile([a["d"][i] for a, _ in r], (0, .5, 1))),
              "| direct top coupling / g", *np.round(np.quantile([a["top"] for a, _ in r], (0, .5, 1)), 2), "| miss at factor 1", *np.round(np.quantile([e[0] for _, e in r], (0, .5, 1)), 2), "at factor 3", *np.round(np.quantile([e[1] for _, e in r], (0, .5, 1)), 2), "| pass", sum(e[1] <= .5 for _, e in r), "of", len(r), flush=True)


def couplings(most="5", secs="80"):
    """exact zero test of the couplings of the parity-free colour triplets of M62 to two light-type fields, -> WORK/M62.c.json"""
    t0, s, p = time.time(), Model("M62"), WORK / "M62.c.json"
    s.fields()
    par, out = s.c.d["chars"][72]["field"], json.loads(p.read_text()) if p.exists() else {}
    for k in range(int(most) + 1):
        for y, t in {"QQ": ("Q", "Q", "db"), "ue": ("u", "e", "db"), "QL": ("Q", "L", "d"), "ud": ("u", "d", "d")}.items():
            for f in itertools.product(*([j for j in s.l.T[a] if par[j] == v] for a, v in zip(t, (1, 1, 0), strict=True))):
                if y == "QQ" and f[0] > f[1]:
                    continue
                for r in s.l.rows(f, k):
                    key = f"{y} {' '.join(map(str, f))} | {' '.join(map(str, r))}"
                    if key not in out and time.time() - t0 < float(secs):
                        g = [*f, *(int(s.l.neu[i]) for i in r)]
                        out[key] = "cubic" if len(g) == 3 else s.test(g)
        print("to", k, "values", dict(Counter(out.values())), round(time.time() - t0), "s", flush=True)
    p.write_text(json.dumps(out))


def proton62(draws="4", scale="0.7", most="6"):
    """largest coefficient of Q Q Q L and of u u d e from the exchange of the colour triplets that carry no matter parity, light fields only, x 1.36e18 GeV, and the least m_S with gauginos at 3 TeV (as core_m62 rest); charges only against zeros, same draws.
    Mass products to 7 values, couplings to MOST; coefficients as in masses62"""
    from a2cubed_5_proton import LIMIT
    s, z = Model("M62"), data("core_pairtest")["repaired"]
    n, P, T = len(z["on"]), json.loads((WORK / "M62.p.json").read_text()), s.l.T
    F, par, f = 1.12 * LAM, s.c.d["chars"][72]["field"], float(scale)
    X = np.array([[np.exp(float(p["log values, phases"][i]) + 1j * float(p["log values, phases"][n + i])) for i in range(n)] for p in z["points"]])
    pick = lambda t, q: [j for j in T[t] if par[j] == q]                            # noqa: E731
    at = {a: i for i, a in enumerate(z["on"])}
    # stored order of the values = order of s.on
    S = {"Q": (pick("Qb", 1), pick("Q", 1)), "e": (pick("eb", 1), pick("e", 1)), "dd": (pick("db", 1), pick("d", 1)), "T": (pick("db", 0), pick("d", 0)), "L": (pick("H", 1), pick("L", 1))}
    Y = {"QQ": ("Q", "Q", "db"), "ue": ("u", "e", "db"), "QL": ("Q", "L", "d"), "ud": ("u", "d", "d")}
    term = {}
    for y, t in Y.items():
        A = [pick(t[0], 1), pick(t[1], 1), pick(t[2], 0)]
        term[y] = A, [((i, j, k), r) for (i, a), (j, b), (k, c) in itertools.product(*(list(enumerate(q)) for q in A)) if y != "QQ" or i <= j for q in range(int(most) + 1) for r in s.l.rows((a, b, c), q)]
    print("couplings of the triplets, number of products", {y: len(t[1]) for y, t in term.items()})
    out, gone = defaultdict(list), set()
    if (WORK / "M62.c.json").exists():
        gone = {k for k, v in json.loads((WORK / "M62.c.json").read_text()).items() if v == "zero"}
    for w, x in enumerate(X):
        for d in range(int(draws)):
            for case in "ab":
                rng, M = np.random.default_rng(100 + d), {b: np.zeros([len(q) for q in v], complex) for b, v in S.items()}
                one = lambda k, rng=rng: rng.uniform(.5, 1.5) * np.exp(2j * np.pi * rng.random()) * f**k   # noqa: E731
                for key, v in P.items():
                    b, g, r = (key + " ").split(" | ")
                    if b not in "QdeL":
                        continue
                    r, (i, j) = r.split(), (s.at[q] for q in g.split())
                    c = one(max(len(r) - 1, 0))
                    for name in ("dd", "T") if b == "d" else (b,):
                        if i in S[name][0] and j in S[name][1] and not (case == "b" and (v[2] == "zero" or key in TINY)):
                            M[name][S[name][0].index(i), S[name][1].index(j)] += c * F**(len(r) - 1) * np.prod([x[at[q]] for q in r])
                C = {}
                for y, (A, t) in term.items():
                    C[y] = np.zeros([len(q) for q in A], complex)
                    for (i, j, k), r in t:
                        q = one(len(r)) * F**len(r) * np.prod(x[list(r)])
                        if case == "b" and f"{y} {A[0][i]} {A[1][j]} {A[2][k]} | {' '.join(map(str, r))}" in gone:
                            continue
                        C[y][i, j, k] += q
                        if y == "QQ" and i != j:
                            C[y][j, i, k] += q
                nul = lambda m: np.linalg.svd(m)[2][len(m):].conj().T                # noqa: E731
                q, le, e, dd = nul(M["Q"]), nul(M["L"]), nul(M["e"]) if len(M["e"]) else np.eye(M["e"].shape[1]), nul(M["dd"])
                G = np.linalg.inv(M["T"])                                          # G[d, db]
                a = np.einsum("ijk,dk,lmd->ijlm", np.einsum("ia,jb,ijk->abk", q, q, C["QQ"]), G, np.einsum("ia,jb,ijk->abk", q, le, C["QL"]))
                b = np.einsum("ijk,dk,lmd->ijlm", np.einsum("jb,ijk->ibk", e, C["ue"]), G, np.einsum("jb,ijk->ibk", dd, C["ud"]))
                b = (b - b.transpose(2, 1, 0, 3)) / 2                              # the two u are antisymmetric in colour
                top = max(abs(a).max(), abs(b).max())
                out[case].append((abs(a).max(), abs(b).max(), 1 / abs(G).max(), (top * 3e3 / (1.12 * 1.217e18) / LIMIT / 16 / np.pi**2)**.5))
            r = np.array(out["b"][-1]) / out["a"][-1]
            out["ratio"].append(r)
        print("point", w, "QQQL, uude, triplet, zeros / charges only", *(f"{q:.1e}" for q in np.median(out["ratio"][-int(draws):], 0)[:3]), "| with zeros", *(f"{q:.1e}" for q in np.median(out["b"][-int(draws):], 0)[:3]),
              "| least m_S, GeV: charges only", *(f"{q:.1e}" for q in np.quantile([v[3] for v in out["a"][-int(draws):]], (0, .5))), "with zeros (least, median)", *(f"{q:.1e}" for q in np.quantile([v[3] for v in out["b"][-int(draws):]], (0, .5))), flush=True)
    print("draws below the Higgs ceiling 1.5e8 GeV: charges only", sum(v[3] < 1.5e8 for v in out["a"]), "with zeros", sum(v[3] < 1.5e8 for v in out["b"]), "of", len(out["b"]))


def masses61(draws="8", scale="1", most="8"):
    """M61 at its stored point of 38 values, the same reading: every pair from the products up to MOST values (zeros of M61.p.json in), the pairs with longer products only at their largest product with coefficient 1: Q 5.8e13 (14 values), e 1.7e13 (15), 5e13 (10), 6.9e12 (12) GeV
    (core_pairs61), times SCALE^(values - 1); one Higgs pair is tuned"""
    import core_forces1 as cf
    import core_recheck as R
    s, v = Model("M61"), np.array(data("core_m61vac")["log values 38"], float)
    x = np.exp(v[:, 0] + 1j * v[:, 1])
    gone = {k for k, q in json.loads((WORK / "M61.p.json").read_text()).items() if q[2] == "zero"}
    F, MS, f = 1.12 * LAM, 1.12 * 1.217e18, float(scale)
    par, hu = s.c.d["chars"][70]["field"], s.c.d["chars"][70]["phases"]["Hu"]
    name = lambda j: s.c.name[j]                                                    # noqa: E731
    terms = {}
    for b in "QdeL8W":
        u, w = (s.l.T[t] for t in s.blocks[b])
        terms[b] = [(i, j, t) for i in range(len(u)) for j in range(len(w)) if b not in "8W" or i <= j for k in range(int(most) + 1) for t in s.l.rows((u[i], w[j]), k)
                    if f"{b} | {name(u[i])} {name(w[j])} | " + " ".join(name(s.l.neu[a]) for a in t) not in gone]
    out = []
    for d in range(int(draws)):
        rng, m = np.random.default_rng(100 + d), {}
        for b, z in terms.items():
            u, w = (s.l.T[t] for t in s.blocks[b])
            M = np.zeros((len(u), len(w)), complex)
            for i, j, t in z:
                q = rng.uniform(.5, 1.5) * np.exp(2j * np.pi * rng.random()) * f**(len(t) - 1) * F**(len(t) - 1) * np.prod(x[list(t)])
                M[i, j] += q
                if b in "8W" and i != j:
                    M[j, i] += q
            sv = lambda A: np.sort(np.linalg.svd(A, compute_uv=False)) * MS         # noqa: E731
            if b == "L":
                U, D = ([i for i, a in enumerate(c) if par[a] == hu] for c in (u, w))
                h, o = sv(M[np.ix_(U, D)]), sv(np.delete(np.delete(M, U, 0), D, 1))
                m[b] = [*h[1:], *o]
            else:
                m[b] = list(sv(M))
        m["Q"], m["e"] = [q for q in m["Q"] if q > 1e4] + [5.8e13 * f**13], [q for q in m["e"] if q > 1e4] + [1.7e13 * f**14, 5e13 * f**9, 6.9e12 * f**11]
        p = [(b, max(float(q), 1e8)) for b in m for q in m[b]]
        S = R.runs(p, cf.K1, cf.PUSH)
        out.append((m, [R.free(lambda y, g=g, S=S: R.miss(*S, 1e8, y, g, g, high=cf.high))[0] for g in (1, 3)]))
    print("M61, size per further value", scale, "| products", {b: len(z) for b, z in terms.items()}, "| pairs", {b: len(q) for b, q in out[0][0].items()})
    for b in out[0][0]:
        print("  ", b, *(f"{q:.0e}" for q in np.median([sorted(m[b]) for m, _ in out], 0)))
    e = np.array([q for _, q in out])
    print("   miss at factor 1", *np.round(np.quantile(e[:, 0], (0, .5, 1)), 2), "at factor 3", *np.round(np.quantile(e[:, 1], (0, .5, 1)), 2), "| pass", int((e[:, 1] <= .5).sum()), "of", len(e), flush=True)


def integral(m, names, secs="12", seed="1", tries="2"):
    """d^N W / Lambda^(N-3) of one product (two fields of order-two type) with the sampler of core_ratio62.cpp (WORK/cr62), for the TRIES fields at w = 1 with the largest margin"""
    import subprocess
    from types import SimpleNamespace

    import core_ratio62 as R
    import higher_couplings_mc as mc
    s = Model(m)
    s.fields()
    A = s.rule.amp
    q = [x[0] for x in s.numbers([s.at[a] for a in names.split()])]
    me = SimpleNamespace(A=A, table=lambda o: {k: w for k, w in mc.pieces(A, o)[0].items() if abs(w) > 1e-12})
    tw, ev, all_ = [i for i in q if A.al.tw[i]], [i for i in q if not A.al.tw[i]], []
    for x in dict.fromkeys(ev):
        r = list(ev)
        r.remove(x)
        acc = me.table([*tw, x, *r])
        if not acc:
            print(names, "zero: no piece with field", x, "at w = 1")
            return
        all_.append((mc.margin(acc, len(q) - 3, True), [*tw, x, *r]))
    for g, o in sorted(all_, key=lambda t: -t[0])[:int(tries)]:
        if g <= 0:
            continue
        a, f = R.Average(me, o), WORK / f"i{os.getpid()}.txt"
        a.write(f)
        for how, sd in (("train", seed), ("run", str(int(seed) + 1))):
            r = subprocess.run([WORK / "cr62", f, WORK / f"i{os.getpid()}", how, secs, sd, *(["10"] if how == "train" else [])], capture_output=True, text=True, check=True).stdout
        r = json.loads(r)
        print(m, names, f"| margin {g:.2f} pieces {len(a.c)} | {r['mean']:+.4f} +- {r['err']:.4f}", flush=True)


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])

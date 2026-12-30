# ruff: noqa: E501, E731, E741, B023
r"""core-dpair: why is the lightest extra d pair of M1 (551D40AD725A) light, and which field cures it?  (report core-dpair.md, R13760 to R13779)

entries       : the 8 x 11 matrix of d-type masses: least number of values with the 37 fields, powers of 60.0 mod 3, least with any field
doors         : every product of one or two values, of ANY neutral field, in the two rows 46.0 and 50.0, with its coefficient of the exact table; three values with the exact zero rule
couplings     : products u d d and u e db with the states of the two blocks, to four values
flat          : field 104.0: shortest terms of W that contain it, any length; D = 0; masses by classes
solve TAG V S : the point TAG (P1, P2) with 104.0 = V, F to eight fields (coefficients of core_m1vac) and D; S = value of 56.0 (0: free); refined with 60 digits -> data/core_dpair.json
lists         : mass, Yukawa and proton products that contain 104.0 (needs `list 9`, `extra 8`, `longer TAG KINDS`, `rows`, `zeros` of core_m1sheet.py)
masses TAG | forces TAG | floor TAG : the sheet of core_m1sheet.py at the new points
fall K TAGS   : equations F = 0 that gain a term with 104.0 to K fields, and the twelve-field term against the ten-field one
second        : the shortest terms with 104.0 again, with the program of core_review1_terms.py (own selection rules)
avoid TAG     : weights of the d fields in the light states, and the floor with one mass put in by hand
Folders and variables as in core_m1sheet.py.  Run: SCRATCH=/tmp/m1-joint LABELS=/tmp/m1-joint/L.pkl WORK=<folder> PYTHONPATH=../../../src:. python core_dpair.py <command>   (each about a minute or less)
"""
import itertools
import json
import sys
import warnings
from collections import Counter

import core_fair1 as c
import core_m1both as b
import core_m1sheet as S
import numpy as np

SHEET = dict(c.STORE)
c.OUT = c.HERE / "core_dpair.json"
c.STORE = json.loads(c.OUT.read_text()) if c.OUT.exists() else {}
N37, NEW = S.N37, "104.0"
ROWS, COLS = ("46.0", "50.0", "75.0", "108.0"), ("22.0", "30.1", "74.0", "102.0")


def base():
    global J, nm, on, red, x60, T
    c.load()
    nm = c.m.c.name
    J, on = {n: j for j, n in enumerate(nm)}, [c.at[n] for n in N37]
    lat = c.m.lattice(c.ct.neu[[i for i in on if c.nm[i] != "60.0"]])
    red, x60 = (lambda v: c.reduce(lat, v)), c.m.x[J["60.0"]]
    T = c.gr.Terms(str(c.SCR / "L.pkl"), 0, c.nm)


def need(*f):
    """powers of 60.0 (mod 3) that the charges ask for in a product of the 37 fields with the fields f; None: never"""
    r = sum(c.m.x[J[n]] for n in f)
    return next((q for q in range(3) if red(r + q * x60) == red(c.m.t)), None)


def kind(n):
    return next((q for q in range(3) if red(c.m.x[J[n]]) == red(q * x60)), None)


def entries():
    base()
    one, out = dict.fromkeys(on, 1.), {}
    for i, j in itertools.product(c.T["db"], c.T["d"]):
        a, d = nm[i], nm[j]
        k = need(a, d)
        z = b.Entry(on, (i, j), 30)(one, 1, 5) if k is not None else []
        s = next((q for q in range(1, 4) if len(T.rows([i, j], q))), None)
        out[f"{a} {d}"] = {"37 fields": len(z[0][1]) if z else None, "60.0 mod 3": k, "any field": s, "product": " ".join(c.nm[q] for q in z[0][1]) if z else ""}
    for rows, cols in ((ROWS, COLS), (("29.0", "97.0", "77.0", "105.0"), ("66.0", "96.0", "55.0", "81.0", "127.0", "21.0", "30.0"))):
        print("least values, 37 fields | power of 60.0 mod 3 | least with any field", *cols, sep="   ")
        for a in rows:
            print("  ", a, *("|".join(str(v) for v in list(out[f"{a} {d}"].values())[:3]) for d in cols))
    print("between the two blocks:", {v["37 fields"] for k, v in out.items() if (k.split()[0] in ROWS) != (k.split()[1] in COLS)})
    for a, d in itertools.product(ROWS[:2], COLS):
        print("  ", a, d, out[f"{a} {d}"]["product"])
    c.store("entries", **out)


def exact(ch, s):
    """number in the exact table of W for charged fields CH and singlets S (three or four fields in all), and the exact zero rule"""
    import m1_m4_physics as ph
    import m1_m4_vacuum as mv
    from generic_count_zeros import Rule
    if "q" not in exact.__dict__:
        exact.q = ph.Physics(None, None, None, 1, True, mv.Zero(str(c.SCR / "L.pkl"), c.nm, 2))
        exact.R, exact.ch = Rule(str(c.SCR / "f.pkl"), str(c.SCR / "zc.json")), np.array([f["charge"] for f in c.FL])
    f = [J[n] for n in ch]
    rest = [tuple(c.m.c.q[J[n]].tolist()) for n in s]
    tot = -np.sum(rest, axis=0)
    w = next((w for w in itertools.product(*(exact.q.st.get(j, {}) for j in f)) if (exact.ch[list(w)].sum(0) == tot).all()), None)
    rule = "no state" if w is None else exact.R([*(tuple(exact.ch[i].tolist()) for i in w), *rest])
    return (round(float(exact.q.coef([*f, *(J[n] for n in s)], len(f)).real), 4) if len(f) + len(s) < 5 else None), rule


def doors():
    base()
    out = []
    for a, d in itertools.product(ROWS[:2], COLS):
        for k in (1, 2, 3):
            for r in T.rows([J[a], J[d]], k):
                s = [c.nm[i] for i in r]
                v = exact((a, d), s)
                out.append([a, d, " ".join(s), *v])
                print("  ", a, d, "|", " ".join(n if n in N37 else f"{n}*(class {kind(n)})" for n in s), "| coefficient", v[0], "| rule", v[1])
    print("control: 46.0 102.0 with 3.0 48.0 (the known mass)", exact(("46.0", "102.0"), ("3.0", "48.0")))
    c.store("doors", products=out)


def couplings():
    base()
    G = c.gr.Terms(str(c.SCR / "L.pkl"), 0, N37)
    tp = lambda t: [nm[j] for j in c.T[t]]
    out = []
    for tag, F in (("u d d", [(u, d, x) for u in tp("u") for x in COLS for d in tp("d") if d not in COLS]), ("u d d, both of the block", [(u, *q) for u in tp("u") for q in itertools.combinations(COLS, 2)]), ("u e db", [(u, e, x) for u in tp("u") for e in tp("e") for x in ROWS])):
        for f in F:
            z = next(((k, r) for k in range(5) if len(r := G.rows([J[n] for n in f], k))), None)
            if z:
                out.append([tag, " ".join(f), z[0], [" ".join(N37[i] for i in r) for r in z[1][:3]]])
                print("  ", *out[-1], sep=" | ")
    c.store("couplings", shortest=out)


def flat():
    base()
    full = [*on, c.at[NEW]]
    one, out = dict.fromkeys(full, 1.), {}

    def least(f, secs=4):
        z = b.Entry(full, [J[n] for n in f], 40)(one, 1, secs)
        return [c.nm[i] for i in z[0][1]] if z else None
    q = c.RAWQ[[c.back[i] for i in full]] / 432.
    from scipy.optimize import linprog
    v = np.r_[np.zeros(37), -1]
    r = linprog(v, A_eq=q.T, b_eq=-c.TR, bounds=[(1e-9, .4)] * 38)
    w = least([NEW])
    print("class of 104.0", kind(NEW), "| shortest product with every field on:", len(w) + 1, "fields:", NEW, *w)
    for g in c.nm:
        if g not in N37 and g != NEW and kind(g) is not None and (z := least([g, NEW])):
            out[g] = [len(z) + 2, " ".join(z)]
    print("fields in the shortest product with 104.0 and one field that is off:", sorted((v[0], g) for g, v in out.items()))
    print("largest value of 104.0 that D = 0 allows:", round((-r.fun)**.5, 3), "| extra U(1) left", c.ct.leftover(full), "| masses by classes as before:", any(map(c.chosen, c.look(c.m.lattice(c.ct.neu[full]))["higgs"])))
    c.store("flat", **{"every field on": [len(w) + 1, " ".join([NEW, *w])], "one field off": out, "largest value by D": (-r.fun)**.5})


def fall(top="10", tags="P1+0.05 P2+0.2,56=0.01"):
    """equations F = 0 that gain a term with 104.0 to TOP fields: with how many products each, who could absorb a product that is alone, and sizes at the points"""
    base()
    G = c.gr.Terms(str(c.SCR / "L.pkl"), 0, [*N37, NEW])
    names, out = [*N37, NEW], {}
    X = {t: dict(zip(z["names"], np.exp(np.array(z["log values"], float)[:, 0]), strict=True)) for t, z in c.STORE.items() if t in tags.split()}
    size = lambda x, r: float(np.prod([x[n] for n in r]) * 2.5**(len(r) - 2))
    for g in c.nm:
        if g in names or kind(g) is None:
            continue
        w = [[names[i] for i in r] for k in range(2, int(top)) for r in G.rows([J[g]], k)]
        new = [r for r in w if NEW in r]
        if not new:
            continue
        other = Counter()
        for t in c.W3:                                             # a small value of one more field: its product with fields that are on, in this equation
            if c.at[g] in t:
                r = list(t)
                r.remove(c.at[g])
                o = [c.nm[i] for i in r if c.nm[i] not in names]
                if len(o) == 1:
                    other[" ".join(c.nm[i] for i in r)] += 1
        out[g] = {"class": kind(g), "products with 104.0": len(new), "without": len(w) - len(new), "shortest with 104.0": " ".join(new[0]), "fields": len(new[0]) + 1, "largest with 104.0": {t: float(f"{max(size(x, r) for r in new):.1e}") for t, x in X.items()},
                  "largest without": {t: float(f"{max((size(x, r) for r in w if NEW not in r), default=0):.1e}") for t, x in X.items()}, "one more field": sorted(other)}
        print("  F(" + g + ")", out[g], flush=True)
    r = "3.0 3.0 48.0 48.0 52.0 52.0 61.1 61.1 104.0 109.0 109.0".split()
    z = {t: float(f"{size(x, r) * .3 * 2 / 64:.1e}") for t, x in X.items()}      # coefficient 0.3 x 2.5^9, six equal pairs (1/64), derivative of a square
    ten = "3.0 35.1 48.0 56.0 59.1 60.0 115.1 118.0 123.0 131.0".split()                        # B of core-m1ideal, coefficient -0.22, two equal halves
    y = {t: float(f"{2 * .22 * 2.5**7 * float(np.prod([x[n] for n in ten])):.1e}") for t, x in X.items()}
    for t in X:
        print("push on 104.0 by the twelve-field product:", t, z[t], "| that term of W", f"{z[t] * X[t][NEW] / 2:.1e}", "| the ten-field term B there", y[t], "| least and largest value", f"{min(X[t][n] for n in N37):.0e} {max(X[t].values()):.2f}")
    c.store("fall", **{"to fields": int(top), "equations": out, "twelve fields, push on 104.0": z, "ten-field term B": y})


def second(top="7"):
    import core_review1_terms as ct
    j, out = ct.NAME.index(NEW), {}
    for g in [None, *(i for i in ct.NEU if i not in ct.ON and i != j)]:
        for k in range(1, int(top) + 1):
            if r := ct.products([j] if g is None else [g, j], k):
                out["none" if g is None else ct.NAME[g]] = (k + 1 + (g is not None), " ".join(ct.NAME[ct.ON[i]] for i in r[0]))
                break
    print("terms with one 104.0 and at most one field off, to", int(top), "values of the 37: (fields, first)", out)
    print("twelve-field term allowed:", ct.allowed([ct.NAME.index(n) for n in ("3.0 48.0 52.0 61.1 109.0 104.0 " * 2).split()], 0))


# ---------------------------------------------------------------- the point
def solve(tag, v104, v56="0", name=""):
    """F to eight fields and D with 104.0 on; 104.0 is in no product to nine fields, so it enters D only"""
    import core_review1 as c1
    import mpmath as mp
    from scipy.optimize import least_squares
    base()
    z, n = SHEET[tag], 37
    y0 = np.array(z["log values"], float)[:37].T.ravel()
    c1.values = lambda: (list(z["raw"][:37]), [mp.exp(mp.mpc(y0[i], y0[n + i])) for i in range(n)])
    import core_m1vac as v
    p, raw, x104 = v.Point(0, 8), int(c.back[c.at[NEW]]), float(v104)
    tr = p.tr + np.r_[c1.Q[raw] / 432 * x104**2, np.zeros(len(p.tr) - 22)]
    use = [j for j in p.eq if p.eq[j] and v.ct.NAME[j] not in ("87.1", "124.0")]
    ix = np.array([i for i, j in enumerate(use) for _ in p.eq[j]])
    co, e = np.array([q[1] for j in use for q in p.eq[j]]), np.array([q[2] for j in use for q in p.eq[j]], float)
    soft = {"111.0": 0., "118.0": 0.} | ({"56.0": np.log(float(v56)), **dict.fromkeys(("3.0", "48.0", "52.0", "61.1", "109.0", "119.0"), 0.)} if float(v56) else {})        # the octet; Q, the twelve-field product and the mixture of 22.0 and 30.1
    k56 = N37.index("56.0")

    def fun(y, pull, tie):
        w, x = co * np.exp(e @ (y[:n] + 1j * y[n:])), np.exp(y[:n] + 1j * y[n:])
        s, f = np.bincount(ix, abs(w), len(use)), np.zeros(len(use), complex)
        np.add.at(f, ix, w)
        D = np.einsum("i,aij,j->a", x.conj(), p.A, x) + tr
        r = [(f / s).real, (f / s).imag, 30 * D.real, 30 * D.imag[22:], pull * (y - y0)]
        r += [[tie * (y[N37.index(k)] - (t or y0[N37.index(k)]))] for k, t in soft.items()]
        return np.concatenate(r)
    y = y0
    for pull, tie in ((.03, .3), (.003, .3), (0., 0.)):
        o = least_squares(fun, y, args=(pull, tie), xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=200)
        y = o.x
    print(tag, "104.0 =", x104, "| cost", f"{2 * o.cost:.0e}", "| 56.0", f"{np.exp(y0[k56]):.3f} -> {np.exp(y[k56]):.4f}", flush=True)
    # 60 digits: Newton with the smallest step
    mp.mp.dps = 60
    Y = [mp.mpf(float(t)) for t in y]
    A = np.array(p.A)
    Tr = [mp.mpf(int(t)) / 432 / (48 * mp.pi**2) + mp.mpf(int(c1.Q[raw][a])) / 432 * mp.mpf(v104)**2 for a, t in enumerate(np.rint(c1.Q.sum(0)).astype(int))]

    def res():
        x = [mp.exp(mp.mpc(Y[i], Y[n + i])) for i in range(n)]
        f = [mp.mpc(0)] * len(use)
        for i, a, r in zip(ix, co, e.astype(int), strict=True):
            f[i] += mp.mpc(a) * mp.fprod(x[k]**int(m) for k, m in enumerate(r) if m)
        d = [mp.fsum(mp.mpf(int(c1.Q[r][a])) / 432 * abs(q)**2 for r, q in zip(z["raw"][:n], x, strict=True)) + Tr[a] for a in range(22)]
        o = [mp.fsum(mp.mpf(M[i, j]) * mp.conj(x[i]) * x[j] for i, j in zip(*np.nonzero(M), strict=True)) for M in A[22:]]
        d += [q.real for q in o] + [q.imag for q in o]
        return x, f, d
    for _ in range(9):
        x, f, d = res()
        V = mp.fsum(abs(q)**2 for q in f) + mp.fsum(q * q for q in d) / 2
        if V < mp.mpf(10)**-90:
            break
        xx, w = np.array([complex(q) for q in x]), co * np.exp(e @ np.array([float(Y[i]) + 1j * float(Y[n + i]) for i in range(n)]))
        g = np.zeros((len(use), n), complex)
        np.add.at(g, ix, w[:, None] * e)
        G = np.einsum("i,aij,j->ai", xx.conj(), A, xx)
        G2 = np.einsum("i,aij,j->aj", xx.conj(), A, xx)
        s = np.bincount(ix, abs(w), len(use))
        Jm = np.vstack([np.c_[g.real, -g.imag] / s[:, None], np.c_[g.imag, g.real] / s[:, None], np.c_[(G + G2).real, (G - G2).imag], np.c_[(G + G2).imag, (G2 - G).real][22:]])
        r = [q.real / t for q, t in zip(f, s, strict=True)] + [q.imag / t for q, t in zip(f, s, strict=True)] + d
        big = max(abs(q) for q in r)
        step = np.linalg.pinv(Jm, rcond=1e-9) @ np.array([float(q / big) for q in r])
        Y = [a - big * mp.mpf(float(h)) for a, h in zip(Y, step, strict=True)]
    y, x = np.array([float(q) for q in Y]), np.array([complex(q) for q in x])
    m = np.exp(y[:n] - y0[:n])
    small = [-p.on_field(x)[0], -p.F("124.0", x)[0] / p.v(x, "111.0"), -p.F("87.1", x)[0] / p.v(x, "111.0")]
    vv = np.zeros(len(c.FL), complex)
    for i, q in zip(on, x, strict=True):
        vv[c.back[i]] = q
    sv = np.linalg.svd(np.array(c.moved(vv)), compute_uv=False)
    print("   V =", mp.nstr(V, 2), "| equations", len(use), "| generators broken without 104.0", int((sv > 1e-9 * sv[0]).sum()), "| values moved by", f"{m.min():.2f} to {m.max():.2f}", {k: round(float(q), 2) for k, q in zip(N37, m, strict=True) if q < .7 or q > 1.4}, "| small", [f"{abs(q):.1e}" for q in small])
    t = name or f"{tag}+{v104}" + (f",56={v56}" if float(v56) else "")
    c.store(t, names=[*N37, *S.SMALL, NEW], raw=[*z["raw"], raw], exact_zeros=z["exact_zeros"], V=mp.nstr(V, 2), parent=tag, moved=[float(m.min()), float(m.max())],
            **{"log values": [[mp.nstr(Y[i], 40), mp.nstr(Y[n + i], 40)] for i in range(n)] + [[repr(float(np.log(abs(q)))), repr(float(np.angle(q)))] for q in [*small, complex(x104)]]})


PARTS = ("ued", "udd", "QQd", "QLd", "uude", "QQQL", "d", "Q", "e", "L")


def lists():
    """products with one 104.0 (and with one of the three induced small values, for the proton) and up to five more; with two 104.0 and up to four more"""
    base()
    pos, out = {j: i for i, j in enumerate(c.ct.neu)}, {k: [] for k in c.B}
    G = c.gr.Terms(str(c.SCR / "L.pkl"), 0, [*N37, *S.SMALL])
    j = J[NEW]
    for k in c.B:
        for f in itertools.product(*[c.T[x] for x in c.B[k]]):
            if k == "ye" and f[0] > f[2] or need(*(nm[i] for i in f), NEW) is None:
                continue
            for n in (1, 2):
                for q in range(7 - n):
                    out[k] += [(f, tuple(sorted([pos[G.on[i]] for i in r] + [c.at[NEW]] * n))) for r in G.rows([*f, *[j] * n], q)]
    c.keep("with104.pkl", out)
    print("products with 104.0:", {k: sorted(Counter(len(r) for _, r in v).items()) for k, v in out.items()})
    for k, v in out.items():
        for f, r in sorted(v, key=lambda t: len(t[1]))[:3]:
            print("   shortest", k, *(nm[i] for i in f), "|", *(c.nm[i] for i in r))
    p = S.pro()
    s, d = p.String("M1", [*N37, *S.SMALL, NEW]), {}
    for q in PARTS:
        for f in s.todo(q):
            for n in (1, 2):
                for k in range(7 - n):
                    for r in G.rows([*f, *[j] * n], k):
                        if sum(i > 36 for i in r) < 2:
                            d.setdefault((q, k + n), {}).setdefault(f, []).append(tuple(sorted([int(i) for i in r] + [40] * n)))
    c.keep("M1.104.rows.pkl", d)
    print("proton parts with 104.0:", {k: sum(map(len, v.values())) for k, v in d.items()})


def ready(tag):
    """the lists of core_m1sheet.py for the parent point and those with 104.0"""
    base()
    z = c.STORE[tag]
    c.STORE |= {k: v for k, v in SHEET.items() if k in ("P1", "P2") and k not in c.STORE}
    S.join(z["parent"])
    L, e = c.get(f"long{z['parent']}.pkl"), c.get("with104.pkl")
    c.keep(f"long{tag}.pkl", {k: [*L[k], *e[k]] for k in c.B})
    del c.STORE["P1"], c.STORE["P2"]
    return z


def masses(tag, seeds=8):
    ready(tag)
    s = c.At(tag)
    R = [s.draw(k) for k in range(100, 100 + int(seeds))]
    print(tag, "| least number of values", c.Orders(s.o)(s.on), "| values", {k: float(f"{abs(s.x[c.at[k]]):.2g}") for k in ("56.0", "60.0", "80.0", "119.0", "111.0", "118.0", NEW)}, "| largest", f"{max(abs(s.v)):.2f}")
    for k in S.KEYS:
        print("  ", k, [c.rng2([r[k][i] for r in R]) for i in range(len(R[0][k]))], flush=True)
    lead = {f"{k} {i}": S.top(s, k, s.C[k], i, c.MS, 3) for k, i in (("Q", 0), ("d", 5), ("d", 6), ("d", 7))}
    lead |= {k: S.top(s, k, s.C[k], 0, 2 * c.MS, 3) for k in "8W"}
    for k, v in lead.items():
        print("  ", k, *v, sep=" | ")
    c.store(tag, draws=[{k: [float(f"{x:.3g}") for x in v] for k, v in r.items()} for r in R], **{"largest products, last draw": lead})


def forces(tag):
    S.forces(tag)


def avoid(tag="P1", seeds=2):
    """can the three light d quarks be the ones that the pair does not touch?  Weight of every d field in the light states, and the floor with a mass 105.0 127.0 of that many GeV put in by hand"""
    import core_proton as p
    base()
    names, keep = [nm[j] for j in c.T["d"]], dict(c.STORE)
    print("classes of the d fields modulo the 37 fields:", len({tuple(c.reduce(c.m.lattice(c.ct.neu[on]), c.m.x[j])) for j in c.T["d"]}), "| of the db fields:", len({tuple(c.reduce(c.m.lattice(c.ct.neu[on]), c.m.x[j])) for j in c.T["db"]}))
    old, say = p.matrices, p.light
    for hand in (0., 1e15, 1e16, 1e17):
        got = []

        def matrices(s, d, q, x, part, dead, Kmax, hand=hand):
            o = old(s, d, q, x, part, dead, Kmax)
            if part == "d" and hand:
                o[99] = np.zeros_like(next(iter(o.values())))
                o[99][s.T["db"].index(J["105.0"]), s.T["d"].index(J["127.0"])] = hand / c.MS
            return o

        def light(M, tiny=1e-14, got=got):
            v = say(M, tiny)
            if v.shape[0] == len(names):
                got.append((abs(v)**2).sum(1))
            return v
        p.matrices, p.light = matrices, light
        r = floor(tag, seeds)
        w = np.mean(got, 0)
        z = {"weights": {n: float(f"{x:.2g}") for n, x in zip(names, w, strict=True)}, "floor, GeV": r}
        print("by hand", f"{hand:.0e} GeV", z, flush=True)
        keep.setdefault("avoid", {})[f"{tag}, {hand:.0e}"] = z
    p.matrices, p.light = old, say
    c.STORE.clear()
    c.STORE.update(keep)
    c.store("avoid")


def floor(tag, seeds=8):
    """program and convention of core_m1sheet.py, with the products that contain 104.0"""
    base()
    if tag in SHEET:                                               # control: the point without 104.0 must give the floor of core_m1sheet.py
        c.STORE[tag] = dict(SHEET[tag])
    old, get, new = S.pro, c.get, NEW in c.STORE[tag]["names"]

    def pro():
        p = old()
        p.points = lambda _: {t: (z["names"], np.array(z["log values"], float), True, z["exact_zeros"]) for t, z in c.STORE.items() if t == tag}
        return p

    def merged(name):
        d = get(name)
        if new and name == "M1.small.rows.pkl":
            for k, z in get("M1.104.rows.pkl").items():
                o = d.setdefault(k, {})
                d[k] = {f: sorted({*o.get(f, []), *z.get(f, [])}) for f in {*o, *z}}
        return d
    S.pro, c.get = pro, merged
    S.floor(tag, seeds)
    S.pro, c.get = old, get
    return c.STORE[tag]["proton"]["floor, GeV"]


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    globals()[sys.argv[1]](*sys.argv[2:])

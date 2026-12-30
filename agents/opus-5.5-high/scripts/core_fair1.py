# ruff: noqa: E501, E731, E741
r"""core-fair1: M1 (551D40AD725A) with ONE pair of Higgs tuned by hand, the rule already used for M56  (report core-fair1.md, R12900 to R12919)

check        : D and F to four fields at the stored points, from files of the repository only (seconds)
classes A B  : stored sets A ... B-1 and the same with one more field on, by charges to every order: masses, mixing, neutrinos, matter parity
count        : the table of the above
osc          : terms of W to four fields with the two oscillator fields 17.0 and 18.0, which the exact table does not list
terms K      : mass terms and Yukawas to K values for the fields in use
words K      : every term of W with 5 to K fields allowed by the selection rules
search N     : supports = set + one field - up to N values switched off by equations with one term; those with every mass by classes
sort         : of these, D = 0, extra U(1), carriers left, first number of fields with a one-term equation
orders F K S skip : number of values of each light mass, listed to K values, S seconds, best parents first
solve TAG k  : zeros of D (Cartan and roots) and F (exact, four fields) on the k-th best support
point TAG    : 40 digits, exact ranks, carriers left -> data/core_fair1.json
long TAG K   : mass terms to K values at the point;  rule TAG K S : exact zero rule on them, S seconds, resumable
masses TAG   : orders without the exact zeros and sizes in eight draws of what is not computed
second TAG   : the same F and D with the program of m1-m4; one-term equations to eight fields
five TAG     : terms of five fields and the equations they leave with one term
neutrinos TAG K | proton TAG | forces TAG
35 A         : the stored vacuum of 35 values with one more field A
TAG = A (the point of the report).  SCRATCH = folder with L.pkl f.pkl zc.json parts.json of task m1-joint (m1_exact_*.py, generic_count_labels.py).  WORK = own scratch folder.
Run: PYTHONPATH=../../../src:. WORK=... python core_fair1.py <command>        (each about a minute or less)
"""
import itertools
import json
import os
import pickle
import sys
import time
import warnings
from collections import Counter, defaultdict
from math import factorial
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares
from scipy.optimize import linear_sum_assignment as lsa

HERE = Path(__file__).resolve().parents[1] / "data"
SCR, WORK, OUT = Path(os.environ.get("SCRATCH", "/tmp/m1-joint")), Path(os.environ.get("WORK", ".")), HERE / "core_fair1.json"
GST, MS, BIG, LAM = 1.12, 1.12 * 1.217e18, 1000., 300.
B = {"Q": ("Qb", "Q"), "d": ("db", "d"), "e": ("eb", "e"), "L": ("H", "L"), "yu": ("Q", "u", "H"), "yd": ("Q", "d", "L"), "ye": ("L", "e", "L"), "8": ("T1,1,0,0",) * 2, "W": ("T0,0,2,0",) * 2}
SEVEN = [k for k in B if k not in "8W"]
STORE = json.loads(OUT.read_text()) if OUT.exists() else {}


def store(tag, **a):
    STORE.setdefault(tag, {}).update(a)
    OUT.write_text(json.dumps(STORE, indent=0) + "\n")


def keep(name, x):
    (WORK / name).write_bytes(pickle.dumps(x))


def get(name):
    return pickle.loads((WORK / name).read_bytes())


# ---------------------------------------------------------------- exact table of W, repository only
q4 = json.loads((HERE / "chosen_551d_quartic.json").read_text())
FL = json.loads((HERE / "a2cubed_551D40AD725A_fields.json").read_text())["fields"]
RAWQ = np.array([f["charge"] for f in FL])
TR = RAWQ.sum(0) / 432 / (48 * np.pi**2)
W4 = [(t, x * g / np.prod([factorial(v) for v in Counter(t).values()])) for tab, g in ((q4["C3"], 1.), (q4["lambda"], GST)) for t, x in tab if abs(x) > 1e-6]


class Point:
    """D and F for the raw fields ON (numbers of the table)"""
    def __init__(s, on):
        s.on, n = list(on), len(on)
        s.n, s.ix, rows = n, {f: k for k, f in enumerate(on)}, defaultdict(list)
        for t, c in W4:
            for f in set(t):
                r = list(t)
                r.remove(f)
                if all(x in s.ix for x in r):
                    rows[f].append((c * t.count(f), np.bincount([s.ix[x] for x in r], minlength=n)))
        s.eq = sorted(rows)
        s.r = np.array([k for k, f in enumerate(s.eq) for _ in rows[f]])
        s.c = np.array([a for f in s.eq for a, _ in rows[f]])
        s.e = np.array([b for f in s.eq for _, b in rows[f]], float)
        s.A, s.g = RAWQ[s.on].T / 432., []
        for _, G in q4["generators"]:
            M = np.zeros((n, n))
            for j, i, x, _ in G:
                if i in s.ix and j in s.ix:
                    M[s.ix[j], s.ix[i]] = x
            if M.any():
                s.g.append(M)

    def every(s, y):
        n, k = s.n, len(s.eq)
        z = np.exp(s.e @ (y[:n] + 1j * y[n:])) * s.c
        f, a, df, da = np.zeros(k, complex), np.bincount(s.r, abs(z), k), np.zeros((k, n), complex), np.zeros((k, n))
        np.add.at(f, s.r, z)
        np.add.at(df, s.r, z[:, None] * s.e)
        np.add.at(da, s.r, abs(z)[:, None] * s.e)
        u, v = df / a[:, None] - (f / a**2)[:, None] * da, 1j * df / a[:, None]
        x = np.exp(y[:n] + 1j * y[n:])
        R = [(f / a).real, (f / a).imag, 30 * (s.A @ abs(x)**2 + TR)]
        J = [np.c_[u.real, v.real], np.c_[u.imag, v.imag], 30 * np.c_[s.A * 2 * abs(x)**2, 0 * s.A]]
        for M in s.g:
            o, p, w = x.conj() @ M @ x, x.conj() * (M @ x), (x.conj() @ M) * x
            h = np.r_[p + w, 1j * (w - p)]
            R += [[30 * o.real], [30 * o.imag]]
            J += [30 * h.real[None], 30 * h.imag[None]]
        return np.concatenate(R), np.vstack(J)

    def solve(s, starts, secs=20, low=1e-4, top=.7):
        rng, n, out, st, t0 = np.random.default_rng(1), s.n, [], [], time.time()
        for _ in range(starts):
            y = np.r_[np.log(rng.uniform(.03, .4, n)), rng.uniform(-np.pi, np.pi, n)]
            r = least_squares(lambda z: s.every(z)[0], y, lambda z: s.every(z)[1], xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=300, bounds=(np.r_[np.full(n, -14), np.full(n, -60)], np.r_[np.full(n, np.log(top)), np.full(n, 60)]))
            x = np.exp(r.x[:n])
            st.append((2 * r.cost, x.min()))
            if 2 * r.cost < 1e-20 and x.min() > low:
                out.append(r.x)
            if time.time() - t0 > secs:
                break
        return out, st


def check():
    for tag in [k for k in STORE if "raw" in STORE[k]]:
        z = STORE[tag]
        p = Point(z["raw"])
        y = np.array(z["log values"], float).T.ravel()
        r, k = p.every(y)[0], 2 * len(p.eq)
        x = np.exp(y[:p.n])
        print(tag, p.n, f"values from {x.min():.3f} to {x.max():.3f} | F equations", len(p.eq), f"largest |F|/sum|terms| {abs(r[:k]).max():.1e} | largest |D| {abs(r[k:]).max() / 30:.1e}, FI term {abs(TR).max():.1e} | fewest terms in one equation", min(Counter(p.r.tolist()).values()))
        assert abs(r).max() < 1e-12


# ---------------------------------------------------------------- the model with every charge
def load():
    global ct, m, nm, at, P, T, raw, back, mv, reduce, W3, gr
    import generic_count_rank as gr
    import m1_m4_score  # noqa: F401
    import m1_m4_vacuum as mv
    from generic_count_lib import Model, reduce
    from generic_count_sets import Count
    ct = Count(Model(str(SCR / "L.pkl")))
    m = ct.m
    nm = [m.c.name[j] for j in ct.neu]
    at = {n: i for i, n in enumerate(nm)}
    P = json.loads((SCR / "parts.json").read_text())["parts"]
    T = {k: [j for j, z in enumerate(m.type) if z == k] for k in set(m.type)}
    ex = mv.Exact(m.c, "551D40AD725A")
    back = {i: ex.no[j] for i, j in enumerate(ct.neu) if ex.no[j] is not None}
    raw = {r: i for i, r in back.items()}
    assert all((m.c.q[ct.neu[i]] == RAWQ[r]).all() for i, r in back.items())
    W3 = [tuple(sorted(raw[i] for i in t)) for t, _ in W4 if all(i in raw for i in t)]


rng = np.random.default_rng(3)
rk = lambda p: int(np.linalg.matrix_rank(p * rng.normal(size=p.shape))) if p.size else 0
spread = lambda c: [v for v, n in sorted(c.items()) for _ in range(n)]


def look(b):
    """one tuned pair in every class of H: ranks of the light matrices to every order, by classes modulo the lattice b"""
    red = lambda v: reduce(b, v)
    t, zero = np.array(red(m.t)), red(0 * m.t)
    _, light = ct.massless(b)
    ok = lambda *v: red(sum(np.array(x) for x in v)) == tuple(t)
    num = Counter(red(m.x[j]) for j in ct.neu)
    eat = Counter(red(q) for z in m.roots if z["sm"] == (0, 0, 0) and z["y"] == 0 for q in (z["row"], -z["row"]))
    li = {k: spread(light[k]) for k in "QudeLH"}
    cH, cL, out = Counter(red(m.x[j]) for j in T["H"]), Counter(red(m.x[j]) for j in T["L"]), []
    for h in cH:
        hd = red(t - np.array(h))
        if not cL.get(hd) or light["H"].get(h, 0) or len(li["H"]) > 1:
            continue
        lep = list(li["L"])
        if li["H"]:                       # a second pair, light by symmetry: its H_d is not a lepton
            s0 = red(-np.array(li["H"][0]))
            if s0 in lep:
                lep.remove(s0)
        mat = lambda A, C, x: np.array([[ok(q, u, x) for u in C] for q in A], float)
        mu, md, me = mat(li["Q"], li["u"], h), mat(li["Q"], li["d"], hd), mat(lep, li["e"], hd)
        n = np.array([[ok(x, y, h, h) for y in lep] for x in lep], float)
        s, left = n * rng.normal(size=n.shape), 0
        for x in lep:
            N, q = red(t - np.array(h) - np.array(x)), red(np.array(x) + np.array(h))
            left = max(left, 0 if N == q else num[N] - eat[N] - num[q] + eat[q])
        two = lambda A: itertools.combinations(A, 2)
        out.append({"conditions": abs(cL[hd] - cH[h]) + 1, "rank": (rk(mu), rk(md), rk(me)), "nu": rk(s + s.T), "N left": left, "Q classes": len(set(li["Q"])),
                    "fast": any(ok(u, *d) for u in li["u"] for d in two(li["d"])) or any(ok(q, d, l) for q in li["Q"] for d in li["d"] for l in lep) or any(ok(*l, e) for l in two(lep) for e in li["e"]) or any(ok(l, h) for l in lep),
                    "slow": any(ok(*u, d, e) for u in itertools.product(li["u"], repeat=2) for d in li["d"] for e in li["e"])})
    return {"R": tuple(t) != zero, "classes": len(num), "light Higgs by symmetry": len(li["H"]), "higgs": out}


good = lambda x: min(x["rank"]) == 3 and x["nu"] == 3 and not x["N left"]
chosen = lambda x: good(x) and x["conditions"] == 1 and not x["fast"]


def classes(a, b):
    t0 = time.time()
    for i in range(int(a), min(int(b), len(P))):
        on, seen, r = [at[n] for n in P[i]["names"]], {}, {}
        for f in [None, *(f for f in range(len(nm)) if f not in on)]:
            l = m.lattice(ct.neu[on + ([] if f is None else [f])])
            k = tuple(reduce(l, v) for v in m.x) + (reduce(l, m.t),)
            r[f] = seen.setdefault(k, None) or look(l)
            seen[k] = r[f]
        keep(f"class{i}.pkl", r)
    print("sets", a, b, round(time.time() - t0, 1), "s")


def cases():
    return [(i, f) for i in range(len(P)) for f, r in get(f"class{i}.pkl").items() if f is not None and any(map(chosen, r["higgs"]))]


def count():
    R = [(i, f, r) for i in range(len(P)) for f, r in get(f"class{i}.pkl").items()]
    old = [r for _, f, r in R if f is None]
    new = [(i, f, r) for i, f, r in R if f is not None]
    print("stored sets", len(old), "| light Higgs by symmetry", Counter(r["light Higgs by symmetry"] for r in old), "| pass with one tuned pair", sum(any(map(good, r["higgs"])) for r in old))
    g = [(i, r, x) for i, f, r in new for x in r["higgs"] if good(x)]
    c = [(i, r) for i, f, r in new if any(map(chosen, r["higgs"]))]
    print("one more field:", len(new), "cases | all masses, mixing and neutrinos", sum(any(map(good, r["higgs"])) for _, _, r in new), "in", len({i for i, *_ in g}), "sets | with matter parity and one condition", len(c), "in", len({i for i, _ in c}), "sets, classes left", Counter(r["classes"] for _, r in c), "| R symmetry left in", sum(r["R"] for _, r in c), "| slow proton allowed in", sum(any(x["slow"] for x in r["higgs"] if chosen(x)) for _, r in c))
    store("classes", sets=len(old), old_pass=sum(any(map(good, r["higgs"])) for r in old), cases=len(new), all_masses=sum(any(map(good, r["higgs"])) for _, _, r in new), with_parity=len(c))


def osc():
    t, pos, out = gr.Terms(str(SCR / "L.pkl"), 0, nm), {j: i for i, j in enumerate(ct.neu)}, set()
    for f in (at["17.0"], at["18.0"]):
        for k in (2, 3):
            out |= {tuple(sorted([f, *(pos[t.on[i]] for i in r)])) for r in t.rows([ct.neu[f]], k)}
    keep("osc.pkl", sorted(out))
    print("terms with 17.0 or 18.0 to four fields", len(out), [" ".join(nm[i] for i in w) for w in sorted(out)])


def listing(on, K, tags, secs=70):
    """mass terms on the support, order by order"""
    t0, t, pos = time.time(), gr.Terms(str(SCR / "L.pkl"), 0, [nm[i] for i in on]), {j: i for i, j in enumerate(ct.neu)}
    b = m.lattice(ct.neu[on])
    w, out, reach = reduce(b, m.t), {k: [] for k in tags}, -1
    use = {k: [f for f in itertools.product(*[T[x] for x in B[k]]) if (k != "ye" or f[0] <= f[2]) and reduce(b, sum(m.x[j] for j in f)) == w] for k in tags}
    for k in range(K + 1):
        for tag in tags:
            for f in use[tag]:
                out[tag] += [(f, tuple(pos[t.on[i]] for i in r)) for r in t.rows(f, k)]
        reach = k
        if time.time() - t0 > secs:
            break
    return out, reach


def terms(K):
    use = sorted({at[n] for i, _ in cases() for n in P[i]["names"]} | {f for _, f in cases()})
    o, reach = listing(use, int(K), SEVEN)
    keep("terms.pkl", o)
    print("fields in use", len(use), "| complete to", reach, "values", {k: len(v) for k, v in o.items()})


bits = lambda r: (sum(1 << i for i in set(r) if i < 64), sum(1 << (i - 64) for i in set(r) if i > 63))


class Orders:
    """number of values each light mass costs: cheapest matchings, the Yukawa entries last"""
    def __init__(s, o):
        s.o = {}
        for k in SEVEN:                  # position in the mass matrix, number of values, values used (bits)
            z = [(g, r) for f, r in o[k] for g in ({f, f[::-1]} if k == "ye" else {f})]
            at_ = tuple(np.array([[T[x].index(j) for x, j in zip(B[k], f, strict=True)] for f, _ in z], int).reshape(-1, len(B[k])).T)
            s.o[k] = at_, np.array([len(r) for _, r in z], float), np.array([bits(r) for _, r in z], np.uint64).reshape(-1, 2)

    def __call__(s, on):
        out, mat = np.array([~x & (2**64 - 1) for x in bits(on)], np.uint64), {}
        for k, (i, n, w) in s.o.items():
            g = ~(w & out).any(1)
            mat[k] = np.full([len(T[x]) for x in B[k]], BIG)
            np.minimum.at(mat[k], tuple(x[g] for x in i), n[g])
        s.last = mat
        b = m.lattice(ct.neu[sorted(on)])
        red = lambda v: reduce(b, v)
        cH, cL, best = [red(m.x[j]) for j in T["H"]], [red(m.x[j]) for j in T["L"]], None
        for h in sorted(set(cH)):
            hd = red(m.t - np.array(h))
            U, D = [i for i, c in enumerate(cH) if c == h], [i for i, c in enumerate(cL) if c == hd]
            if len(U) == len(D) and (r := s.one(mat, U, D)) and (best is None or bad(r) < bad(best)):
                best = r
        return best

    def one(s, M, U, D):
        S = M["L"][np.ix_(U, D)]
        def cost(X):
            i, j = lsa(X)
            return X[i, j].sum() if len(i) == len(X) else BIG
        wu = np.array([cost(np.delete(S, i, 0)) for i in range(len(U))]) if len(U) > 1 else np.zeros(1)
        wd = np.array([cost(np.delete(S, j, 1).T) for j in range(len(D))]) if len(D) > 1 else np.zeros(1)
        if min(wu.min(), wd.min()) >= BIG:
            return None
        wu, wd = wu - wu.min(), wd - wd.min()
        lep, ho = [i for i in range(len(T["L"])) if i not in D], [i for i in range(len(T["H"])) if i not in U]
        Y = [np.min(M["yu"][:, :, U] + wu, 2), np.min(M["yd"][:, :, D] + wd, 2), np.min(M["ye"][np.ix_(lep, range(len(T["e"])), D)] + wd, 2)]
        Y = [np.where(y < BIG, y + LAM, BIG) for y in Y]
        z = lambda a, b: np.full((len(a), len(b)), BIG)
        X = {"up": np.c_[Y[0], M["Q"].T], "down": np.block([[Y[1], M["Q"].T], [M["d"], z(T["db"], T["Qb"])]]), "leptons": np.block([[Y[2], M["L"][np.ix_(ho, lep)].T], [M["e"], z(T["eb"], ho)]])}
        return {k: s.seq(x) for k, x in X.items()}

    def unpaired(s, on):
        """pairs without a term in the list"""
        s.last = None
        s(on)
        n = 0
        for k in "QdeL":
            A = np.where(s.last[k] < BIG, 0, 1)
            i, j = lsa(A)
            n += int(A[i, j].sum())
        return n

    @staticmethod
    def seq(M):
        n, w = len(M), []
        assert M.shape == (n, n)
        for K in (3, 2, 1, 0):
            X = np.full((n + K, n + K), 1e5)
            X[:n, :n] = np.where(M < BIG, M, 1e5)
            X[:n, n:] = X[n:, :n] = 0
            i, j = lsa(X)
            w.append(X[i, j].sum())
        d = [w[k + 1] - w[k] - LAM for k in range(3)]
        return [int(x) if w[k + 1] < 1e5 and 0 <= x < LAM / 2 else None for k, x in enumerate(d)] if w[0] < LAM / 2 else [None] * 3


bad = lambda r: (sum(x is None for v in r.values() for x in v), sum(x or 0 for v in r.values() for x in v))


def single(on, tab):
    """equations F = 0 with one term"""
    e = defaultdict(set)
    for t in tab:
        off = [i for i in t if i not in on]
        if len(off) < 2:
            for i in off or set(t):
                r = list(t)
                r.remove(i)
                e[i].add(tuple(r))
    return {i: next(iter(v)) for i, v in e.items() if len(v) == 1}


def clean(starts, tab, depth, fixed=(), secs=60):
    """switch values off until no equation has one term"""
    seen, sol, t0 = set(), {}, time.time()

    def go(on, root, d):
        if on in seen or time.time() - t0 > secs:
            return
        seen.add(on)
        s = single(on, tab)
        if not s:
            sol.setdefault(on, root)
        elif d:
            for x in set(min(s.values(), key=lambda t: len(set(t)))) - {root[1]} - set(fixed):
                go(on - {x}, root, d - 1)
    for on, root in starts:
        go(frozenset(on), root, depth)
    print("visited", len(seen), "clean supports", len(sol), "clock", time.time() - t0 > secs)
    return sol


def words(K):
    """every term of W with 5 ... K fields that the selection rules allow"""
    t, pos, out, t0 = gr.Terms(str(SCR / "L.pkl"), 0, nm), {j: i for i, j in enumerate(ct.neu)}, set(), time.time()
    on = [pos[j] for j in t.on]
    for k in range(4, int(K)):
        for f in range(len(nm)):
            out |= {tuple(sorted([f, *(on[i] for i in r)])) for r in t.rows([ct.neu[f]], k)}
    keep("words.pkl", sorted(out))
    print("terms by number of fields", sorted(Counter(map(len, out)).items()), round(time.time() - t0, 1), "s")


def search(N):
    """clean to four fields; then every mass by classes, to every order"""
    G, tab, t0 = cases(), W3 + get("osc.pkl"), time.time()
    full = lambda i, f: {at[n] for n in P[i]["names"]} | {f}
    print("one-term equations of set + one field:", sorted(Counter(len(single(full(*g), tab)) for g in G).items()))
    seen, out = {}, []
    for on, root in clean([(full(*g), g) for g in G], tab, int(N)).items():
        b = m.lattice(ct.neu[sorted(on)])
        k = tuple(reduce(b, v) for v in m.x) + (reduce(b, m.t),)
        if k not in seen:
            seen[k] = any(map(chosen, look(b)["higgs"])) and not any(ct.massless(b)[0].values())
        if seen[k]:
            out.append((sorted(on), root))
    keep("clean.pkl", out)
    print("every mass, mixing, neutrinos and matter parity by classes:", len(out), round(time.time() - t0, 1), "s")


def sort():
    """D = 0, no extra U(1) on matter, carriers left, first number of fields where an equation F = 0 has one term, masses without a term to five values"""
    t0, W = time.time(), W3 + get("osc.pkl") + get("words.pkl")
    X = np.zeros((len(W), len(nm)), np.int16)
    for a, t in enumerate(W):
        for i in t:
            X[a, i] += 1
    deg, O, out, r_ = X.sum(1), Orders(get("terms.pkl")), [], np.random.default_rng(5)
    eight = sorted(((len(r), frozenset(r)) for _, r in listing(list(range(len(nm))), 7, ["8"], 45)[0]["8"]), key=lambda z: z[0])
    for on, root in get("clean.pkl"):
        k = ct.cone(on)
        if k is None or len(k) < len(on) or ct.leftover(on)[0] or any(i not in back for i in on):
            continue
        off = np.ones(len(nm), bool)
        off[on] = False
        n, e, first = X[:, off].sum(1), np.zeros(len(nm), int), 8
        for d in range(3, 8):
            e += ((X[(n == 1) & (deg == d)] * off) > 0).sum(0) + (X[(n == 0) & (deg == d)] > 0).sum(0)
            if d > 3 and (e == 1).any():
                first = d
                break
        x = np.zeros(len(FL), complex)
        x[[back[i] for i in on]] = r_.normal(size=(len(on), 2)) @ (1, 1j)
        s = frozenset(on)
        out.append((first, np.linalg.matrix_rank(np.array(moved(x))), next((q for q, r in eight if r <= s), 99), O.unpaired(on), on, root))
    keep("sort.pkl", out)
    print("D = 0 and no extra U(1):", len(out), "| hidden generators broken (22 = all)", Counter(int(z[1]) for z in out))
    print("only our forces, by the first number of fields with a one-term equation (8: none to seven)", sorted(Counter(z[0] for z in out if z[1] == 22).items()), "| of them with an octet mass to seven values", sorted(Counter(z[0] for z in out if z[1] == 22 and z[2] < 99).items()), round(time.time() - t0, 1), "s")


def moved(x):
    """T x for the 22 Cartan and the hidden root generators"""
    big = [RAWQ[:, k] / 432 * x for k in range(22)]
    for _, G in q4["generators"]:
        for a, b in ((0, 1), (1, 0)):
            v = np.zeros(len(FL), complex)
            for e in G:
                v[e[a]] += e[2] * x[e[b]]
            big.append(v)
    return big


def orders(first, K, secs, skip=0):
    """orders to K values for the supports with only our forces and no one-term equation below FIRST fields, best first (fewest pairs without a term)"""
    t0, par = time.time(), defaultdict(list)
    for z in get("sort.pkl"):
        if z[0] >= int(first) and z[1] == 22 and z[2] < 99:
            par[z[5]].append(z)
    todo, best = sorted(par, key=lambda p: min((z[3], z[2]) for z in par[p])), []
    if int(skip):
        best = get("best.pkl")
    for p in todo[int(skip):]:
        if time.time() - t0 > float(secs):
            break
        o, reach = listing(sorted(set().union(*[z[4] for z in par[p]])), int(K), SEVEN, 12)
        O = Orders(o)
        r = min(((O(z[4]), z) for z in par[p]), key=lambda q: (bad(q[0]) if q[0] else (99, 0), -len(q[1][4])))
        best.append((bad(r[0]) if r[0] else (99, 0), r[1][4], p))
        print("  set", p[0], "+", nm[p[1]], len(r[1][4]), "values to", reach, "| octet", r[1][2], "| one-term equation at", r[1][0], r[0], flush=True)
    print("looked at", len(best), "of", len(todo), "parents")
    keep("best.pkl", sorted(best, key=lambda z: z[0]))


def solve(tag, k=0):
    _, on, root = get("best.pkl")[int(k)]
    s, st = Point([back[i] for i in on]).solve(40, 25, 3e-3)
    print("set", root[0], "+", nm[root[1]], len(on), "values | zeros", len(s), "of", len(st))
    keep(f"zero{tag}.pkl", (on, root, len(st), s))


def point(tag):
    import mpmath as mp
    import sympy
    on, root, starts, s = get(f"zero{tag}.pkl")
    p, n = Point([back[i] for i in on]), len(on)
    y = min(s, key=lambda y: np.ptp(y[:n]))
    names, old = [nm[i] for i in on], set(P[root[0]]["names"])
    print("on", sorted(set(names) - old), "off", sorted(old - set(names)))
    rank, g = lambda M: sympy.Matrix(np.unique(M, axis=0).tolist()).rank(), m.gauge
    r1, r2, r3 = rank(g[ct.neu[on]]), rank(g), rank(np.r_[g[ct.neu[on]], g[[j for j, t in enumerate(m.type) if t != "1"]]])
    x = np.zeros(len(FL), complex)
    x[p.on] = np.exp(y[:n] + 1j * y[n:])
    sv = np.linalg.svd(np.array(moved(x)), compute_uv=False)
    broken = int((sv > 1e-9 * sv[0]).sum())
    print("exact ranks: hidden charges", r2 - 1, "broken", r1, "| extra U(1) on our matter", r3 - r1 - 1, "| hidden generators broken, roots included", broken)
    mp.mp.dps = 60
    Y, inv = [mp.mpc(a, b) for a, b in zip(y[:n], y[n:], strict=True)], np.linalg.pinv(p.every(y)[1], rcond=1e-9)
    tr = RAWQ.sum(0)
    for _ in range(12):
        f, a = [mp.mpc(0)] * len(p.eq), [mp.mpf(0)] * len(p.eq)
        for c, r, e in zip(p.c, p.r, p.e, strict=True):
            w = mp.mpf(float(c)) * mp.exp(mp.fsum(int(k) * Y[i] for i, k in enumerate(e) if k))
            f[r] += w
            a[r] += abs(w)
        X = [mp.exp(v) for v in Y]
        d = [mp.fsum(int(RAWQ[j, k]) * abs(v)**2 for j, v in zip(p.on, X, strict=True)) / 432 + mp.mpf(int(tr[k])) / 432 / (48 * mp.pi**2) for k in range(22)]
        o = [mp.fsum(int(M[i, j]) * mp.conj(X[i]) * X[j] for i, j in np.argwhere(M)) for M in p.g]
        V = mp.fsum(abs(q)**2 for q in [*f, *d, *o])
        if V < mp.mpf(10)**-80:
            break
        res = [mp.re(u / v) for u, v in zip(f, a, strict=True)] + [mp.im(u / v) for u, v in zip(f, a, strict=True)] + [30 * v for v in d] + [30 * w for q in o for w in (mp.re(q), mp.im(q))]
        top = max(map(abs, res))
        dy = inv @ np.array([float(v / top) for v in res])
        Y = [v - top * mp.mpc(dy[i], dy[n + i]) for i, v in enumerate(Y)]
    sj = np.linalg.svd(p.every(y)[1], compute_uv=False)
    print("V", mp.nstr(V, 3), "| values", mp.nstr(min(map(abs, X)), 3), "to", mp.nstr(max(map(abs, X)), 3), "| real conditions", int((sj > 1e-8 * sj[0]).sum()), "of", 2 * n)
    store(tag, names=names, raw=[int(i) for i in p.on], **{"log values": [[mp.nstr(mp.re(v), 40), mp.nstr(mp.im(v), 40)] for v in Y], "V": mp.nstr(V, 3), "zeros": [len(s), starts], "stored set": [root[0], nm[root[1]]], "hidden generators broken": broken, "extra U(1) on matter": int(r3 - r1 - 1)})


def long(tag, K):
    on = [at[n] for n in STORE[tag]["names"]]
    o, reach = listing(on, int(K), list(B))
    keep(f"long{tag}.pkl", o)
    store(tag, reach=reach)
    print(tag, "complete to", reach, "values", {k: np.bincount([len(r) for _, r in v]).tolist() for k, v in o.items()})


def rule(tag, K, secs):
    import m1_m4_physics as ph
    from generic_count_zeros import Rule
    t0, fn, R = time.time(), WORK / f"rule{tag}.json", Rule(str(SCR / "f.pkl"), str(SCR / "zc.json"))
    f0 = R.symmetric
    R.symmetric = lambda ids, _=0: f0(ids, .7)
    names = STORE[tag]["names"]
    x = ph.Physics(str(SCR / "L.pkl"), {"names": names, "points": [{"vevs": [[0, 0]] * len(names)}]}, 0, 100)
    done = json.loads(fn.read_text()) if fn.exists() else {}
    todo = sorted((len(r), k, f, r) for k, z in get(f"long{tag}.pkl").items() for f, r in z if len(r) <= int(K))
    for _, k, f, r in todo:
        key = f"{k} {f} {r}"
        if key in done:
            continue
        if time.time() - t0 > float(secs):
            break
        rest = [tuple(m.c.q[ct.neu[i]].tolist()) for i in r]
        tot = -np.sum(rest, axis=0) if rest else np.zeros(22, int)
        w = next((w for w in itertools.product(*(x.st[j] for j in f)) if (RAWQ[list(w)].sum(0) == tot).all()), None)
        done[key] = "no state" if w is None else R([*(tuple(RAWQ[i].tolist()) for i in w), *rest])
    fn.write_text(json.dumps(done))
    store(tag, exact_zeros=sorted(k for k, v in done.items() if v == "zero"), rule_done=[len(done), len(todo)])
    print(len(done), "of", len(todo), Counter(done.values()), "zeros", Counter(k.split()[0] for k, v in done.items() if v == "zero"))


class At:
    """matrices at a stored point; exact coefficients to four fields, drawn beyond"""
    def __init__(s, tag):
        z = STORE[tag]
        s.names, dead = z["names"], set(z.get("exact_zeros", ()))
        s.on = [at[n] for n in s.names]
        s.o = {k: [(f, r) for f, r in v if f"{k} {f} {r}" not in dead] for k, v in get(f"long{tag}.pkl").items()}
        s.p = mv.Zero(str(SCR / "L.pkl"), s.names, 3)
        y = np.array(z["log values"], float)
        s.y, v = y.T.ravel(), np.exp(y[:, 0] + 1j * y[:, 1])
        s.v = v * [s.p.ex.s[ct.neu[i]] for i in s.on]                # signs between the two tables
        s.x = dict(zip(s.on, s.v, strict=True))
        b = m.lattice(ct.neu[s.on])
        s.red = lambda v: reduce(b, v)
        s.w, s.c = s.red(m.t), {j: s.red(m.x[j]) for j in range(len(m.x))}

    def draw(s, seed):
        import m1_m4_physics as ph
        s.q = ph.Physics(None, None, None, seed, True, s.p)
        C = {}
        for k, z in s.o.items():
            sh = [T[t] for t in B[k]]
            M = np.zeros([len(v) for v in sh], complex)
            for f, r in z:
                c = s.q.coef([*f, *(ct.neu[i] for i in r)], len(f)) * np.prod([s.x[i] for i in r])
                M[tuple(v.index(j) for v, j in zip(sh, f, strict=True))] += c
                if k == "ye" and f[0] != f[2]:
                    M[tuple(v.index(j) for v, j in zip(sh, f[::-1], strict=True))] -= c
            C[k] = M
        s.C = C
        for h in {s.c[j] for j in T["H"]}:
            U = [i for i, j in enumerate(T["H"]) if s.c[j] == h]
            D = [i for i, j in enumerate(T["L"]) if s.c[j] == s.red(m.t - np.array(h))]
            if len(U) == len(D):
                break
        u, S, w = np.linalg.svd(C["L"][np.ix_(U, D)])
        s.hu, s.hd = np.zeros(len(T["H"]), complex), np.zeros(len(T["L"]), complex)
        s.hu[U], s.hd[D] = u[:, -1].conj(), w[-1].conj()
        il, ih = [i for i in range(len(T["L"])) if i not in D], [i for i in range(len(T["H"])) if i not in U]
        nul = lambda M: np.linalg.svd(M)[2][len(M):].conj().T
        sv = lambda M: np.linalg.svd(M, compute_uv=False)
        ML, LL = C["L"][np.ix_(ih, il)], np.zeros((len(T["L"]), 3), complex)
        LL[il] = nul(ML)
        s.l = l = {"Q": nul(C["Q"]), "d": nul(C["d"]), "e": nul(C["e"]), "L": LL}
        yu = l["Q"].T @ np.einsum("quh,h->qu", C["yu"], s.hu)
        yd = l["Q"].T @ np.einsum("qdl,l->qd", C["yd"], s.hd) @ l["d"]
        ye = LL.T @ np.einsum("lek,k->le", C["ye"], s.hd) @ l["e"]
        ckm = abs(np.linalg.svd(yu)[0].conj().T @ np.linalg.svd(yd)[0])
        r = {"tuned": S[-1:], "Q": sv(C["Q"]), "d": sv(C["d"]), "e": sv(C["e"]), "L": np.r_[S[:-1], sv(ML)], "8": [2 * abs(C["8"][0, 0])], "W": [2 * abs(C["W"][0, 0])]}
        return {**{k: (np.array(v) * MS).tolist() for k, v in r.items()}, "up": sv(yu).tolist(), "down": sv(yd).tolist(), "leptons": sv(ye).tolist(), "mixing": [ckm[0, 1], ckm[1, 2], ckm[0, 2]]}


rng2 = lambda v: f"{min(v):.1e} to {max(v):.1e}"


def masses(tag):
    s = At(tag)
    print(tag, "orders of the light masses", (o := Orders(s.o)(s.on)))
    pairs = {}
    for k in "QdeL8W":
        sh = [T[t] for t in B[k]]
        M = np.full([len(v) for v in sh], 1e4)
        for f, r in s.o[k]:
            i = sh[0].index(f[0]), sh[1].index(f[1])
            M[i] = min(M[i], len(r))
        w, (n, l) = [], M.shape
        for q in range(n + 1):
            K = n - q
            X = np.full((n + K, l + K), 1e4)
            X[:n, :l], X[:n, l:], X[n:, :l] = M, 0, 0
            i, j = lsa(X)
            w.append(X[i, j].sum())
        pairs[k] = [int(b - a) for a, b in itertools.pairwise(w)]
    print("orders of the extra pairs", pairs)
    R = [s.draw(k) for k in range(100, 108)]
    for k in ("tuned", "Q", "d", "e", "L", "8", "W", "up", "down", "leptons", "mixing"):
        print("  ", k, [rng2([r[k][i] for r in R]) for i in range(len(R[0][k]))])
    print("   second / first up quark", rng2([r["up"][1] / r["up"][0] for r in R]))
    store(tag, orders=o, pair_orders=pairs, draws=[{k: [float(f"{x:.3g}") for x in v] for k, v in r.items()} for r in R])


def second(tag):
    s = At(tag)
    q = mv.Zero(str(SCR / "L.pkl"), s.names, 4)
    r = q.every(np.r_[np.log(abs(s.v)), np.angle(s.v)])[0]
    print("program of m1-m4: equations", q.ne, f"largest |F|/sum|terms| {abs(r[:2 * q.ne]).max():.1e}, largest 30 |D| {abs(r[2 * q.ne:]).max():.1e}")
    e = Counter()
    for k in range(2, 8):
        for j in ct.neu:
            if s.c[j] == s.w:
                e[j] += len(q.t.rows([j], k))
        print("  W to", k + 1, "fields: equations", sum(v > 0 for v in e.values()), "with one term", sum(v == 1 for v in e.values()))


def five(tag):
    from generic_count_zeros import Rule
    s, R, W, ver = At(tag), Rule(str(SCR / "f.pkl"), str(SCR / "zc.json")), set(), {}
    f0, q, neu = R.symmetric, mv.Zero(str(SCR / "L.pkl"), STORE[tag]["names"], 4), list(ct.neu)
    R.symmetric = lambda ids, _=0: f0(ids, 2.)
    for j in neu:
        if s.c[j] == s.w:
            W |= {tuple(sorted([int(j), *(int(q.t.on[i]) for i in r)])) for r in q.t.rows([j], 4)}
    for t in W:
        e = s.p.ex(list(t))
        ver[t] = R([tuple(m.c.q[j].tolist()) for j in t]) if e is None or isinstance(e, str) else "zero, computed" if abs(e) < 1e-2 else "not zero, computed"
    print("terms of five fields", len(W), Counter(ver.values()))
    left = [tuple(neu.index(j) for j in t) for t, v in ver.items() if not v.startswith("zero")]
    on, e, low = set(s.on), defaultdict(int), {raw[f] for f in Point(STORE[tag]["raw"]).eq}
    for t in left:
        for i in [i for i in t if i not in on] or set(t):
            e[i] += 1
    print("equations that start at five fields", len(set(e) - low), "with one term", sum(v == 1 for i, v in e.items() if i not in low), "| products with every field on", [" ".join(nm[i] for i in t) for t in left if on >= set(t)])
    keep(f"five{tag}.pkl", left)


def block(s, names, K, sym=False):
    """couplings of the listed blocks to K values, at the point; and the least number of values"""
    A = np.zeros([len(b) for b in names], complex)
    O = np.full(A.shape, 99)
    for i in np.ndindex(*A.shape):
        f = [b[j] for b, j in zip(names, i, strict=True)]
        if (sym and i[0] > i[1]) or s.red(sum(m.x[j] for j in f)) != s.w:
            continue
        for k in range(K + 1):
            for r in s.p.t.rows(f, k):
                r = np.asarray(r, int)
                A[i] += s.q.coef([*f, *(s.p.t.on[q] for q in r)], sum(m.type[j] != "1" for j in f)) * np.prod(s.v[r])
                O[i] = min(O[i], k)
    return A, O


def neutrinos(tag, K):
    import mpmath as mp
    s = At(tag)
    s.draw(100)
    zero, neu = s.red(0 * m.t), list(ct.neu)
    N = [j for j in neu if s.c[j] != zero]
    A, O = block(s, (N, N), int(K), True)
    O = np.where((O := np.minimum(O, O.T)) < 99, O, 1e4)
    i, j = lsa(O)
    x, G = np.zeros(len(FL), complex), []
    x[STORE[tag]["raw"]] = np.exp(s.y[:len(s.on)] + 1j * s.y[len(s.on):])
    for _, g in q4["generators"]:
        for a, b in ((0, 1), (1, 0)):
            v = np.zeros(len(FL), complex)
            for e in g:
                v[e[a]] += e[2] * x[e[b]]
            v = np.array([v[back[neu.index(j)]] * s.p.ex.s[j] if neu.index(j) in back else 0 for j in N])
            if abs(v).max() > 1e-12:
                G.append(v)
    k = np.linalg.matrix_rank(np.array(G)) if G else 0
    V = np.linalg.svd(np.array(G).conj())[2][k:].conj().T if k else np.eye(len(N))
    M = 2 * V.T @ (A + A.T) @ V
    y = np.einsum("lhn,h,la->an", block(s, (T["L"], T["H"], N), 4)[0], s.hu, s.l["L"]) @ V
    mp.mp.dps = 60
    F = np.block([[np.zeros((3, 3)), y * 174 / MS], [y.T * 174 / MS, M]])
    E = sorted(float(e) * MS for e in mp.svd_c(mp.matrix(F.tolist()), compute_uv=False))
    print("odd neutral fields", len(N), "eaten", k, "| unpaired to", K, "values:", int((O[i, j] > 99).sum()), "| five lightest masses, GeV", [f"{e:.1e}" for e in E[:5]])
    store(tag, neutrinos_eV=[float(f"{e * 1e9:.2g}") for e in E[:3]], lightest_N_GeV=float(f"{E[3]:.2g}"))


def proton(tag):
    """u u d e and Q Q Q L among light fields, direct (two values) and by exchange of heavy d pairs (couplings to three values); formula of core_forces1.proton"""
    from a2cubed_5_proton import LIMIT
    s, S, ks = At(tag), T, []
    for seed in range(100, 104):
        s.draw(seed)
        l, inv = s.l, np.linalg.pinv(s.C["d"], rcond=1e-14)
        g = lambda *b: block(s, [S[k] for k in b[:-1]], b[-1])[0]
        ue, ud = np.einsum("abh,bj->ajh", g("u", "e", "db", 3), l["e"]), np.einsum("abh,bj->ajh", g("u", "d", "d", 3), l["d"])
        qq, ql = np.einsum("abh,ai,bj->ijh", g("Q", "Q", "db", 3), l["Q"], l["Q"]), np.einsum("abh,ai,bj->ijh", g("Q", "L", "d", 3), l["Q"], l["L"])
        r = np.einsum("ijh,hg,klg->ijkl", ue, inv.T, ud)
        d = np.einsum("abcd,ck,dl->albk", g("u", "u", "d", "e", 2), l["d"], l["e"])       # u e u d
        r = r + d
        r = (r - r.transpose(2, 1, 0, 3)) / 2
        w = np.einsum("ijh,hg,klg->ijkl", qq, inv.T, ql)
        k = float(max(abs(r).max(), abs(w).max()))
        ks.append((float(abs(r).max()), float(abs(w).max())))
        print(seed, "largest coefficient x M: uude, QQQL", np.round(ks[-1], 1), "direct uude", round(float(abs(d).max()), 2), f"| least m_S, gauginos at 3 TeV: {(k * 3e3 / MS / LIMIT / 16 / np.pi**2)**.5:.1e} GeV", flush=True)
    store(tag, proton=[[float(f"{x:.3g}") for x in v] for v in ks], proton_least_mS=[float(f"{(max(k) * 3e3 / MS / LIMIT / 16 / np.pi**2)**.5:.2g}") for k in ks])


def forces(tag):
    import core_forces1 as cf
    for ms in (1e7, 1e9, 5e9):
        o = {}
        for f in (1, 3, 10):
            v = []
            for r in STORE[tag]["draws"]:
                p = [(k, q) for k in "QdeL" for q in r[k]] + [(k, r["8"][0]) for k in "8W"]
                v.append(cf.best(p, ms, 3e3, np.arange(6, 20, 1.), up=f, down=f)[0])
            o[f"factor {f}"] = [round(min(v), 2), round(max(v), 2)]
        print(tag, f"m_S {ms:.0e}, gauginos 3 TeV: largest error of 1/alpha at M_Z", o, flush=True)
        store(tag, **{f"forces m_S {ms:.0e}": o})


def old(a):
    v = json.loads((HERE / "m1_exact_vacuum.json").read_text())["names"]
    tab = W3 + get("osc.pkl")
    e0, e1 = (single({at[n] for n in x}, tab) for x in (v, [*v, a]))
    o, reach = listing(sorted(at[n] for n in [*v, a]), 7, SEVEN, 45)
    print("35 values: one-term equations to four fields", len(e0), "| with", a, len(e1), "| listed to", reach, "values", Orders(o)(sorted(at[n] for n in [*v, a])))


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    c = sys.argv[1]
    if c != "check":
        load()
    {"35": old}.get(c, globals().get(c))(*sys.argv[2:])

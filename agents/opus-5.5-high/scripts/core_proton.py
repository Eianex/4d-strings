# ruff: noqa: B023, E501, E731, E741
r"""core-proton: one yardstick for the proton in M1, M56, M61 and M62  (report core-proton.md, R13420 to R13439)

rows STRING PART KMAX SECS : every allowed product with up to KMAX values of one part (Q d e L = masses; ued udd QQd QLd = couplings; uude QQQL = direct terms) -> WORK/STRING.rows.pkl; may be repeated, goes on where it stopped
zeros, lift                : exact zero rule on them
floor STRING               : largest coefficient of u u d e and Q Q Q L, by exchange of heavy d pairs and direct, for every length of the products, eight draws, and the least m_S
fifty DRAWS                : the same for M56 (its own engine; no exchange is allowed, only direct terms)
table                      : the four strings together, Higgs ceilings of core_m1scale.json, lifetimes
Order used: rows (couplings and direct to 7 values, masses to 11), zeros (d to 8, the rest to 5), lift, floor, floor .. 8 8 (masses to 8, control), floor M61 0 '' 8 99 y, fifty, table
Convention (that of core-m1scale): coefficient x M_s = k; four-fermion coefficient = k / M_s x (m_gaugino / m_S^2) / (16 pi^2), no gauge coupling, no family factor, every mixing the largest; must stay below LIMIT of a2cubed_5_proton.py (e+ pi0, 2.4e34 years, the stricter of its two channels).
A product of n fields beyond four has a drawn coefficient of size (g Lambda)^(n-3); three and four fields exact when stored.  Rates go as 1 / m_S^4.
Run: PYTHONPATH=../../../src:. WORK=<folder> python core_proton.py ...      WORK/STRING holds L.pkl (generic_count_labels.py KEY:0:2) and, for M61 and M62, the exact tables (core_m61_build/fmt.py; core_m62_quartic.json with the field list of real_w.py)
"""
import itertools
import json
import os
import pickle
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np

WORK, HERE = Path(os.environ.get("WORK", ".")), Path(__file__).resolve().parents[1] / "data"
DATA = HERE if (HERE / "core_fair1.json").exists() else Path(os.environ.get("CORE_DATA", "."))
OUT = HERE / "core_proton.json"
MS, SEEDS, KM = 1.12 * 1.217e18, range(100, 108), (3, 4, 5, 6, 7)
PART = {"Q": ("Qb", "Q"), "d": ("db", "d"), "e": ("eb", "e"), "L": ("H", "L"), "ued": ("u", "e", "db"), "udd": ("u", "d", "d"), "QQd": ("Q", "Q", "db"), "QLd": ("Q", "L", "d"), "uude": ("u", "u", "d", "e"), "QQQL": ("Q", "Q", "Q", "L")}


def store(**new):
    d = json.loads(OUT.read_text()) if OUT.exists() else {}
    OUT.write_text(json.dumps(d | new, indent=0) + "\n")


def points(name):
    """{label: (names, log|v|, phase, signs of the raw table?)}"""
    r = lambda f: json.loads((DATA / f).read_text())
    if name == "M1":
        z = {"37 values": r("core_fair1.json")["A"]} | {k: r("core_m1both.json")[k] for k in ("P1", "P2")}
        return {k: (v["names"], np.array(v["log values"], float), True, v["exact_zeros"]) for k, v in z.items()}
    if name == "M62":
        z = r("core_m62.json")
        n = len(z["on"])
        y = lambda p: np.array(p["log values, phases"], float).reshape(2, n).T
        return {f"point {i}": (z["on"], y(p), False, []) for i, p in enumerate(z["points"])}
    z, w, v = r("core_m61.json"), r("core_m61_w.json")["names"], r("core_m61vac.json")
    return {"38 values": ([w[i] for i in v["raw38"]], np.array(v["log values 38"], float), True, []), "40 values, withdrawn": (z["names"], np.array(z["log values"], float), True, z["exact_zeros"])}


class String:
    def __init__(s, name, names):
        import m1_m4_vacuum as mv
        from generic_count_lib import Model, reduce
        from generic_count_sets import Count
        lab = str(WORK / name / "L.pkl")
        mv.DATA = DATA
        if name != "M1":
            mv.DATA, key = WORK / name, {"M61": "7FC8358B7819:0:2", "M62": "8F71D8187AE6"}[name]
            mv.QUARTIC = {k: "quartic.json" for k in (key, key + ":0:2")}
        s.ct = Count(Model(lab))
        s.m, s.neu, s.names = s.ct.m, list(s.ct.neu), names
        s.p = mv.Zero(lab, names, 4)
        s.T = {k: [j for j, z in enumerate(s.m.type) if z == k] for k in set(s.m.type)}
        b = s.m.lattice(s.p.t.on)
        s.red = lambda v: reduce(b, v)
        s.w, s.c = s.red(s.m.t), {j: np.array(s.m.x[j]) for j in range(len(s.m.x))}
        c, memo, f0 = s.p.t.c, {}, s.p.t.c.vector

        def vector(f, whole=False):                                 # the same invariant for every draw
            k = tuple(f), whole
            if k not in memo:
                memo[k] = f0(f, whole)
            return memo[k]
        c.vector = vector

    def todo(s, part):
        """ordered choices of charged fields that some product can reach (classes of charges); equal colour and weak triples left out"""
        for f in itertools.product(*(s.T[k] for k in PART[part])):
            if (part == "uude" and f[0] >= f[1]) or (part == "QQQL" and (list(f[:3]) != sorted(f[:3]) or len(set(f[:3])) < 2)) or (part == "udd" and f[1] == f[2]):
                continue
            if s.red(sum(s.c[j] for j in f)) == s.w:
                yield f


def rows(name, tag, part, top, secs="50"):
    t0, fn = time.time(), WORK / f"{name}.{tag}.rows.pkl"
    names = list(points(name).values())[int(tag)][0]
    d = pickle.loads(fn.read_bytes()) if fn.exists() else {}
    s = String(name, names)
    for q in part.split(","):
        F = list(s.todo(q))
        for k in range(int(top) + 1):
            z = d.setdefault((q, k), {})
            for f in F:
                if f not in z:
                    if time.time() - t0 > float(secs):
                        pickle.dump(d, open(fn, "wb"))
                        print(name, tag, q, "stopped at", k, "values", len(z), "of", len(F))
                        return
                    z[f] = [tuple(int(i) for i in r) for r in s.p.t.rows(list(f), k)]
            print(name, tag, q, k, "values | charged choices", len(F), "| products", sum(map(len, z.values())), round(time.time() - t0, 1), "s", flush=True)
    pickle.dump(d, open(fn, "wb"))


def zeros(name, tag, parts, top, secs="50"):
    """exact zero rule of generic_count_zeros.py on the products of the listed parts to TOP values -> WORK/STRING.TAG.zeros.json"""
    import m1_m4_physics as ph
    from generic_count_zeros import Rule
    t0, fn = time.time(), WORK / f"{name}.{tag}.zeros.json"
    done, d = json.loads(fn.read_text()) if fn.exists() else {}, pickle.loads((WORK / f"{name}.{tag}.rows.pkl").read_bytes())
    names = list(points(name).values())[int(tag)][0]
    s = String(name, names)
    q = ph.Physics(None, None, None, 100, True, s.p)
    import m1_m4_vacuum as mv
    fl = json.loads((mv.DATA / f"a2cubed_{s.p.ex and s.m.c.d['key']}_fields.json").read_text())["fields"]
    ch = np.array([f["charge"] for f in fl])
    R = Rule(str(WORK / name / "f.pkl"), str(WORK / name / "zc.json"))
    f0 = R.symmetric
    R.symmetric = lambda ids, _=0: f0(ids, .4)
    todo = sorted((k, p, f, r) for (p, k), z in d.items() if p in parts.split(",") and k <= int(top) for f, v in z.items() for r in v)
    for _, p, f, r in todo:
        key = f"{p} {f} {r}"
        if key in done:
            continue
        if time.time() - t0 > float(secs):
            break
        rest = [tuple(s.m.c.q[s.p.t.on[i]].tolist()) for i in r]
        tot = -np.sum(rest, axis=0) if rest else np.zeros(22, int)
        w = next((w for w in itertools.product(*(q.st.get(j, {}) for j in f)) if (ch[list(w)].sum(0) == tot).all()), None)
        done[key] = "no state" if w is None else R([*(tuple(ch[i].tolist()) for i in w), *rest])
    fn.write_text(json.dumps(done))
    c = defaultdict(lambda: defaultdict(int))
    for key, v in done.items():
        c[key.split()[0]][v] += 1
    print(name, tag, len([1 for k, p, f, r in todo if f"{p} {f} {r}" in done]), "of", len(todo), {k: dict(v) for k, v in c.items()}, round(time.time() - t0, 1), "s", flush=True)


def floors(k, f=1., mf=3e3):
    """least m_S (GeV) for the coefficient k / M_s"""
    from a2cubed_5_proton import LIMIT
    return (k * f * mf / MS / LIMIT / 16 / np.pi**2)**.5


def light(M, tiny=1e-14):
    """states of the second kind with no mass, as columns; a pair without any product counts as light (worst case)"""
    u, w, v = np.linalg.svd(M)
    return v[int((w > tiny * w[0]).sum()):].conj().T


def matrices(s, d, q, x, part, dead, Kmax):
    """{number of values: matrix of the part in the basis of the fields}"""
    out = {}
    for (p, k), z in d.items():
        if p != part or k > Kmax:
            continue
        A = np.zeros([len(s.T[t]) for t in PART[p]], complex)
        for f, r in z.items():
            c = 0.
            for w in r:
                if dead and f"{p} {f} {w}" in dead:
                    continue
                c += q.coef([*f, *(s.p.t.on[i] for i in w)], len(f)) * np.prod(x[list(w)])
            if c:
                i = [s.T[t].index(j) for t, j in zip(PART[p], f, strict=True)]
                if p == "QQQL":
                    for o in set(itertools.permutations(i[:3])):
                        A[(*o, i[3])] = c
                elif p == "uude":
                    A[tuple(i)], A[(i[1], i[0], *i[2:])] = c, -c
                else:
                    A[tuple(i)] = c
        out[k] = A
    return out


def floor(name, tag="0", only="", seeds="8", Kmass="99", tested=""):
    """KMASS: longest products in the masses; TESTED: beyond eight values, only the d masses that `lift` found not zero"""
    import m1_m4_physics as ph
    t0, P = time.time(), points(name)
    d = pickle.loads((WORK / f"{name}.{tag}.rows.pkl").read_bytes())
    names0, s, res = list(P.values())[int(tag)][0], None, {}
    for lab, (names, y, sign, dead) in P.items():
        if names != names0 or (only and only != lab):
            continue
        s = s or String(name, names)
        v = np.exp(y[:, 0] + 1j * y[:, 1])
        x = v * [s.p.ex.s[j] for j in s.p.t.on] if sign else v
        e = s.p.every(np.r_[np.log(abs(x)), np.angle(x)])[0]
        print(name, lab, len(x), f"values {abs(x).min():.4f} to {abs(x).max():.3f} | largest |F| / terms {abs(e[:2 * s.p.ne]).max():.0e}, 30 |D| {abs(e[2 * s.p.ne:]).max():.0e}")
        zf = WORK / f"{name}.{tag}.zeros.json"
        dead, out = {k for k, v_ in json.loads(zf.read_text()).items() if v_ == "zero"} if zf.exists() else set(), []
        if tested:
            ok = {k for k, v_ in json.loads((WORK / f"{name}.{tag}.lift.json").read_text()).items() if v_ == "free"}
            dead |= {z for (p, k), v_ in d.items() if p == "d" and k > 8 for f, r in v_.items() for w_ in r if (z := f"{p} {f} {w_}") not in ok}
        for seed in SEEDS[:int(seeds)]:
            q = ph.Physics(None, None, None, seed, True, s.p)
            g = lambda p, k=99: matrices(s, d, q, x, p, dead, k)
            M = {p: sum(g(p, int(Kmass)).values()) for p in "QdeL"}
            l = {p: light(M[p]) for p in "Qde"}
            # leptons: the Higgs pair is the class of the nearest zero mass; every other light L counts, at least three (worst case)
            c = {p: g(p) for p in PART if len(p) > 1}
            l["L"] = np.eye(len(s.T["L"]))                            # replaced below by the null space where the matter parity tells the leptons
            odd = parity(s, x)
            if odd is not None:
                il, ih = [i for i, j in enumerate(s.T["L"]) if odd[j]], [i for i, j in enumerate(s.T["H"]) if odd[j]]
                n = light(M["L"][np.ix_(ih, il)]) if ih else np.eye(len(il))
                l["L"] = np.zeros((len(s.T["L"]), n.shape[1]), complex)
                l["L"][il] = n
            w = np.linalg.svd(M["d"], compute_uv=False) * MS
            inv = np.linalg.pinv(M["d"], rcond=1e-14).T
            r = {"d pairs, GeV": [float(f"{q_:.2g}") for q_ in w], "light": {a: b.shape[1] for a, b in l.items()}}
            for K in KM:
                z = {p: sum(a for k, a in c[p].items() if k <= K) for p in ("ued", "udd", "QQd", "QLd")}
                ue, ud = np.einsum("abh,bj->ajh", z["ued"], l["e"]), np.einsum("abh,bj->ajh", z["udd"], l["d"])
                qq, ql = np.einsum("abh,ai,bj->ijh", z["QQd"], l["Q"], l["Q"]), np.einsum("abh,ai,bj->ijh", z["QLd"], l["Q"], l["L"])
                a = np.einsum("ijh,hg,klg->ijkl", ue, inv, ud)
                a = (a - a.transpose(2, 1, 0, 3)) / 2
                b = np.einsum("ijh,hg,klg->ijkl", qq, inv, ql)
                e1 = sum((m for k, m in c["uude"].items() if k <= K), np.zeros([len(s.T[t]) for t in PART["uude"]]))
                e2 = sum((m for k, m in c["QQQL"].items() if k <= K), np.zeros([len(s.T[t]) for t in PART["QQQL"]]))
                e1 = np.einsum("abcd,ck,dl->albk", e1, l["d"], l["e"])
                e2 = np.einsum("abcd,ai,bj,ck,dl->ijkl", e2, l["Q"], l["Q"], l["Q"], l["L"], optimize=True)
                r[K] = {"uude exchange": abs(a).max(), "uude direct": abs(e1).max(), "QQQL exchange": abs(b).max(), "QQQL direct": abs(e2).max(), "uude": abs(a + e1).max(), "QQQL": abs(b + e2).max()}
                r[K] = {k: float(f"{v_:.3g}") for k, v_ in r[K].items()}
            out.append(r)
            print("  ", seed, "lightest d pair", r["d pairs, GeV"][-1], "| light", r["light"], "| k, 7 values", r[7], "| floor by length", [f"{floors(max(r[K]['uude'], r[K]['QQQL'])):.1e}" for K in KM], round(time.time() - t0, 1), "s", flush=True)
        res[f"{name}, {lab}"] = {"draws": out, "listed": {p: max(k for a, k in d if a == p) for p in PART if any(a == p for a, _ in d)}}
    store(**{k + (f", masses to {Kmass}" if Kmass != "99" else "") + (", only tested products beyond eight" if tested else ""): v for k, v in res.items()})


def lift(name="M61", tag="0", most="10", secs="55"):
    """products of nine and more values that give mass to the d pair left lightest by eight values; exact zero rule on them where it applies (two twist fields at most)"""
    import ast
    import re

    import m1_m4_physics as ph
    import m1_m4_vacuum as mv
    from generic_count_zeros import Rule
    t0, (names, y, sign, _) = time.time(), list(points(name).values())[int(tag)]
    d, s = pickle.loads((WORK / f"{name}.{tag}.rows.pkl").read_bytes()), String(name, names)
    v = np.exp(y[:, 0] + 1j * y[:, 1])
    x = v * [s.p.ex.s[j] for j in s.p.t.on] if sign else v
    dead, nm, size = {k for k, w in json.loads((WORK / f"{name}.{tag}.zeros.json").read_text()).items() if w == "zero"}, s.p.t.c.name, defaultdict(float)
    for seed in SEEDS:
        q = ph.Physics(None, None, None, seed, True, s.p)
        U, w, V = np.linalg.svd(sum(a for k, a in matrices(s, d, q, x, "d", dead, 99).items() if k <= 8))
        n = len(w) - 1
        for (p, k), z in d.items():
            for f, r in z.items() if p == "d" and k > 8 else ():
                a = abs(U[s.T["db"].index(f[0]), n] * V[n, s.T["d"].index(f[1])]) * MS
                for m in r:
                    size[f"d {f} {m}"] = max(size[f"d {f} {m}"], a * abs(q.coef([*f, *(s.p.t.on[i] for i in m)], 2) * np.prod(x[list(m)])))
    fl = json.loads((mv.DATA / f"a2cubed_{s.m.c.d['key']}_fields.json").read_text())["fields"]
    ch, R, fn = np.array([f["charge"] for f in fl]), Rule(str(WORK / name / "f.pkl"), str(WORK / name / "zc.json")), WORK / f"{name}.{tag}.lift.json"
    out = json.loads(fn.read_text()) if fn.exists() else {}
    for key in sorted(size, key=size.get, reverse=True)[:int(most)]:
        f, r = map(ast.literal_eval, re.findall(r"\([^)]*\)", key))
        rest = [tuple(s.m.c.q[s.p.t.on[i]].tolist()) for i in r]
        w = next(w for w in itertools.product(*(q.st.get(j, {}) for j in f)) if (ch[list(w)].sum(0) == -np.sum(rest, axis=0)).all())
        c = [*(tuple(ch[i].tolist()) for i in w), *rest]
        if key not in out and time.time() - t0 < float(secs):
            ids = [tuple(sorted(z)) for z in itertools.product(*(R.at[z] for z in c))]
            if any(z in R.osc for z in c) or not ids or sum(R.amp.al.tw[i] for i in ids[0]) > 2:
                out[key] = "not covered"
            else:
                z = [R.old.zero(i) or R.symmetric(i, 25.) for i in ids]
                out[key] = "zero" if all(z) else "free" if not R.cut else "stopped"
        print(f"{size[key]:.1e} GeV", nm[f[0]], nm[f[1]], *sorted(nm[s.p.t.on[i]] for i in r), out.get(key, "not tested"), round(time.time() - t0, 1), "s", flush=True)
    fn.write_text(json.dumps(out))


def fifty(top="7", seeds="8"):
    """M56 at its 28 values: direct Q Q Q L and u u d e to TOP values, nothing dropped (the test `vanishes` of core_point56 calls all of them zero, the later one of core_zeros56, R12847, none: worst case kept); same size law: every value counts as Lambda v / 1.217e18 GeV, v = 1.94e17 g X^(1/2) GeV with 1/alpha = 19"""
    os.environ.setdefault("CORE_TMP", str(WORK))
    from collections import Counter
    from math import factorial

    import core_point56 as p5
    from guarded_build_sets import Fields
    from m1_m4_vacuum import LAM
    from m33_orders import Terms
    t0 = time.time()
    C, *_, o = p5.base()
    M = C.M
    z = json.loads((DATA / "core_point56.json").read_text())["solution of D = F = 0, sizes0"]
    on, g = sorted(map(int, z["v"])), (4 * np.pi / 19)**.5
    y = {i: complex(*z["v"][str(i)]) * 1.94e17 * g * LAM / 1.217e18 for i in on}
    T = Terms(Fields(M, o), on, int(top))
    odd = lambda k: [int(i) for i in M.at[k] if o[i]]
    Q, L, u, d, e = map(odd, ("Q+", "L-", "u", "d", "e"))
    print("28 values, factor of one value", round(min(map(abs, y.values())), 3), "to", round(max(map(abs, y.values())), 3), "| odd Q u d e L", [len(v) for v in (Q, u, d, e, L)], "| even d", int((~o[M.at["d"]]).sum()), "even ~d", int((~o[M.at["~d"]]).sum()))
    F = {"QQQL": [(*t, k) for t in itertools.combinations_with_replacement(Q, 3) if len(set(t)) > 1 for k in L], "uude": [(*t, i, j) for t in itertools.combinations(u, 2) for i in d for j in e],
         "fast u d d": [(i, *t) for i in u for t in itertools.combinations(d, 2)], "fast Q L d": list(itertools.product(Q, L, d))}
    W, n = {}, {}
    for k, fs in F.items():
        W[k] = {f: zz for f in fs if (zz := {q: v for q, v in T.coupled(f, 0, True).items() if v})}
        n[k] = dict(sorted(Counter(q for zz in W[k].values() for q, v in zz.items() for _ in v).items()))
        print("  ", k, "charged choices", len(fs), "with products", len(W[k]), "| products by number of values", n[k], round(time.time() - t0, 1), "s", flush=True)
    out = []
    for s in range(int(seeds)):
        r = np.random.default_rng([s, 56])
        c, a = {}, {}
        for k in ("QQQL", "uude"):
            for K in KM:
                t = defaultdict(float)
                for f, zz in W[k].items():
                    v = 0.
                    for q, ms in zz.items():
                        for m in ms:
                            if (k, f, m) not in c:
                                w = r.normal(size=2) @ [1, 1j]
                                c[k, f, m] = w / abs(w) / np.prod([factorial(x) for x in Counter(m).values()])
                            v += c[k, f, m] * np.prod([y[i] for i in m]) if q <= K else 0.
                    t[f[:3]] += abs(v)**2                                 # any mixture of the L (or e): upper bound
                a.setdefault(K, {})[k] = float(max(t.values(), default=0.))**.5 * 1.12 * LAM
        out.append({K: {k: float(f"{v:.3g}") for k, v in q.items()} for K, q in a.items()})
        print("  ", s, "k", out[-1][7], "| floor by length", [f"{floors(max(v.values())):.1e}" for v in out[-1].values()], flush=True)
    store(**{"M56, 28 values": {"draws": out, "products by number of values": n}})


def table():
    """floors, ceilings, room and lifetime for p -> K+ nu; rate as 1 / m_S^4 (gauginos fixed) or 1 / m_S^2 (all at m_S)"""
    from a2cubed_5_proton import LIMIT
    hb, mp = 6.582119569e-25, .938272
    lim = lambda t, m, w: (hb / (t * 3.15576e7) * 32 * np.pi / mp)**.5 / (1 - (m / mp)**2) / w / 2.5
    LK = lim(5.9e33, .493677, .139)
    assert abs(lim(2.4e34, .134977, .131) / LIMIT - 1) < 1e-9
    a = LK / LIMIT                                                   # the K+ channel allows a coefficient this much larger
    h = json.loads((DATA / "core_m1scale.json").read_text())["higgs_largest_log10_mS"]
    ceil = {"3 TeV": [10**x for x in h["3000.0"]], "all at m_S": [10**x for x in h["None"]]}
    print("K+ limit / strictest limit in amplitude", round(a, 2), "| ceilings: central, one, two errors", {k: [f"{x:.1e}" for x in v] for k, v in ceil.items()})
    S = lambda v: f"{v:.1e}"
    word = lambda lo, hi, c: "yes" if hi <= c[1] else "touching" if lo <= c[2] else "no"          # yes: every draw under the one-error ceiling; touching: some draw under the two-error one
    out = {}
    for lab, v in json.loads(OUT.read_text()).items():
        if "draws" not in v:
            continue
        k = [max(z["7"][x] for x in ("uude", "QQQL")) for z in v["draws"]]
        long = [max(max(z[str(K)][x] for x in ("uude", "QQQL")) for z in v["draws"]) for K in KM]
        r = {"k": [min(k), max(k)], "largest k by length 3..7": long}
        for q, c in ceil.items():
            n = 4 if q == "3 TeV" else 2                              # lifetime goes as m_S^n
            for fam in (1., .04):
                b = [floors(x * fam) if n == 4 else x * fam / MS / LIMIT / 32 / np.pi**2 for x in (min(k), max(k))]
                bk = [x * a**(-2 / n) for x in b]
                life = [[5.9e33 * (y / x)**n for x in bk[::-1]] for y in c]    # at the ceiling: [largest k, smallest k]
                r[f"gauginos {q}, family {fam:g}"] = {"floor": b, "floor, K+ only": bk, "room": word(*b, c), "room, K+ only": word(*bk, c), "draws with room at the central / one / two error ceiling": [sum((floors(x * fam) if n == 4 else x * fam / MS / LIMIT / 32 / np.pi**2) < y for x in k) for y in c], "K+ years at the ceiling, central / one / two errors": life}
                print(f"{lab:26} {q:10} fam {fam:<4g} | k {min(k):.2g} to {max(k):.2g} | floor {S(b[0])} to {S(b[1])}, K+ {S(bk[0])} to {S(bk[1])} | {r[f'gauginos {q}, family {fam:g}']['room']} / K+ {word(*bk, c)} | years at ceiling", [[S(x) for x in y] for y in life])
        out[lab] = r
    store(table=out, ceilings=ceil)


def parity(s, x):
    """a stored matter parity under which every value is even and quarks, leptons are odd against the Higgs: {field: odd?}; the one of the M62 file has number 72"""
    c, on = s.m.c.d["chars"], s.p.t.on
    ok = [z for z in c if z["symmetry"] == "matter parity" and z["order"] == 2 and all(z["field"][j] == 0 for j in on)]
    if not ok:
        return None
    z = ok[0]
    lep = z["phases"]["L"]
    return defaultdict(int, {j: int(z["field"][j] == lep) for k in "LH" for j in s.T[k]})


if __name__ == "__main__":
    import warnings
    warnings.filterwarnings("ignore")
    globals()[sys.argv[1]](*sys.argv[2:])

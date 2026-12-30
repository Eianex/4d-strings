# ruff: noqa: E501, E741
r"""core-recheck: what changes when two faulty tools are replaced  (report core-recheck.md, R13920 to R13939)

core_direct.level answers `D = 0 can be solved` from a linear programme without a bound on the sizes and without looking at the error; core_e6asks.flat answers with a solution whose error is measured or with a direction that forbids it.
core_forces1.best looks at the common strength in steps of 0.5 and so inflates the miss of the three forces; `free` below takes any strength.

readings          : every stored reading of core_direct.json again: `level` and `flat` against `largest` (exact fractions), and the forces left on ordinary matter  -> json   (needs sixth_lattices_scan.cpp compiled as CORE_TMP/scan)
order3            : the same for the 14 strings with the third alone (CORE_TMP/strings.pkl, made by `core_third.py build`)
masses60 three|parity|pairs|deep: the tests of core_third.py for M60 with the exact answer
symmetries, gather: M60: its matter parities and baryon trialities, in parts
parities NAME     : M56 or M58: every matter parity, the linear programme of sixth_susy_vacuum.Vac against `largest`; D = 0 of the whole group with all neutral fields on
field25           : the use of `level` in core_two_one.py (M56, field 25)
forces            : miss of the three forces, steps of 0.5 (old) against any strength (new), same stored masses  -> json
needs             : least common factor that brings the miss to 0.5
m60               : point Azc of M60 (needs CORE_TMP/m60_pairs.pkl of core_forces56.m60)
m62               : the same at the repaired point of M62, masses computed again (needs WORK, see core_m62.py)
Run: CORE_DATA=<stored data> CORE_TMP=<scratch> PYTHONPATH=../../../src:. python core_recheck.py <command>
"""
import functools
import json
import os
import pickle
import sys
import warnings
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parents[1] / "data"
DATA, TMP = Path(os.environ.get("CORE_DATA", HERE)), Path(os.environ.get("CORE_TMP", "/tmp"))
OUT = HERE / "core_recheck.json"
NUM = ("Qb", "xu", "xd", "xe", "L", "Hu", "N", "up", "up1", "down", "down1", "lep", "lep1", "frac", "loose")
KEEP = ("kY", "Qb", "xu", "xd", "xe", "L", "Hu", "N", "up", "up1", "down", "down1", "lep", "frac", "loose")


def store(**new):
    d = json.loads(OUT.read_text()) if OUT.exists() else {}
    OUT.write_text(json.dumps(d | new) + "\n")


def tools():
    a, sys.argv = sys.argv, sys.argv[:1]
    import core_direct as C
    import core_e6asks as E
    sys.argv = a
    return C, E.flat


def sure(N, t):
    """(yes?, error of the solution relative to the trace, least size used, condition of the fields used): a second look at a `yes`"""
    from scipy.optimize import nnls
    x, _ = nnls(N.T, -t, maxiter=50000)
    s = x > 1e-9
    z, *_ = np.linalg.lstsq(N[s].T, -t, rcond=None)
    v = np.linalg.svd(N[s], compute_uv=False)
    return float(np.abs(N[s].T @ z + t).max() / np.abs(t).max()), float(z.min()), float(v[0] / v[-1])


def whole_numbers(P, roots):
    """the charges as whole numbers: coordinates in a basis of the lattice they span"""
    from asym_planes_scan import basis
    B = basis(np.vstack([P, roots]))
    c = P @ np.linalg.pinv(B)
    z = np.round(c).astype(int)
    assert np.abs(z - c).max() < 1e-4 and np.abs(z @ B - P).max() < 1e-4
    return z


def largest(N, t):
    """arbiter, no rounding: every field that is on in some solution of x >= 0, sum x_i N_i = - t (whole numbers), as a mask, or None if there is no solution.
    Simplex in fractions, smallest index first (it cannot cycle).  Answers are checked: a `yes` by one solution with all these fields on, a `no` by a direction y with N y <= 0 and - t y > 0"""
    from gmpy2 import mpq as Q
    N, b = [list(map(int, r)) for r in N], [-int(z) for z in t]
    n, m = len(N), len(b)
    sg = [1 if z >= 0 else -1 for z in b]
    T = [[Q(sg[i] * N[j][i]) for j in range(n)] + [Q(i == k) for k in range(m)] + [Q(sg[i] * b[i])] for i in range(m)]
    base = [n + i for i in range(m)]

    def turn(i, j, c):
        p = T[i][j]
        T[i] = [z / p if z else z for z in T[i]]
        for k in range(len(T)):
            if k != i and (f := T[k][j]):
                T[k] = [u - f * v if v else u for u, v in zip(T[k], T[i], strict=True)]
        f, base[i] = c[j], j
        return [u - f * v if v else u for u, v in zip(c, T[i], strict=True)] if f else c

    def down(c):
        """minimum of a cost; a column that lowers it for ever is given back"""
        while (j := next((j for j in range(n) if c[j] < 0), None)) is not None:
            r = [(T[i][-1] / T[i][j], base[i], i) for i in range(len(T)) if T[i][j] > 0]
            if not r:
                return c, j
            c = turn(min(r)[2], j, c)
        return c, None

    now = lambda: {base[i]: T[i][-1] for i in range(len(T)) if base[i] < n and T[i][-1]}              # noqa: E731
    c, _ = down([-sum(T[i][j] for i in range(m)) for j in range(n)] + [Q(0)] * m + [-sum(T[i][-1] for i in range(m))])
    if c[-1] != 0:
        y = [sg[k] * (1 - c[n + k]) for k in range(m)]
        assert all(sum(u * v for u, v in zip(r, y, strict=True)) <= 0 for r in N) and sum(u * v for u, v in zip(b, y, strict=True)) > 0
        return None
    for i in range(m - 1, -1, -1):                                      # helpers out
        if base[i] >= n:
            j = next((j for j in range(n) if T[i][j]), None)
            if j is None:
                del T[i], base[i]
            else:
                turn(i, j, [Q(0)] * (n + m + 1))
    for i in range(len(T)):
        T[i] = T[i][:n] + T[i][-1:]
    pts, on = [now()], set()
    while True:
        on |= set().union(*pts)
        c = [Q(0 if j in on else -1) for j in range(n)] + [Q(0)]         # raise the sum of the fields still off
        for i, j in enumerate(base):
            if c[j]:
                f = c[j]
                c = [u - f * v for u, v in zip(c, T[i], strict=True)]
        c, ray = down(c)
        x = now()
        if ray is not None:
            x = {j: x.get(j, 0) + Q(j == ray) for j in {*x, ray, *base}}
            for i, j in enumerate(base):
                x[j] -= T[i][ray]
            x = {j: v for j, v in x.items() if v}
        if set(x) <= on:
            break
        pts.append(x)
    mean = {j: sum(p.get(j, Q(0)) for p in pts) / len(pts) for j in on}
    assert min(mean.values(), default=1) > 0 and all(sum(v * N[j][k] for j, v in mean.items()) == b[k] for k in range(m))
    return np.isin(np.arange(n), list(on))


def both(P, al, ic, iw, Y, roots, copies=1):
    """what `level`, `flat` and `largest` say of one reading: None = D = 0 impossible, else the ordinary particles that feel an extra force"""
    C, flat = tools()
    old, r, z = C.level, {}, whole_numbers(P, roots)
    P, z = np.vstack([P] * copies), np.vstack([z] * copies)
    c, w = al[ic][1], al[iw][1][0]
    k = (np.abs(P @ np.vstack([c, w, Y]).T) < 1e-4).all(1)
    try:
        for nm, f in (("level", old), ("flat", flat), ("exact", lambda N, t: largest(z[k], z.sum(0)))):
            C.level = f
            x = C.extra(P, al, ic, iw, Y, True)
            r[nm] = None if x is None else x["felt by"]
    finally:
        C.level = old
    return r


def readings(seconds="50"):
    """resumable: stops after `seconds`, keeps what is done in CORE_TMP/readings.json; run it again until it prints the summary"""
    import subprocess
    import time

    from nosusy_z3_class import algebra
    C, flat = tools()
    t0, keep = time.time(), TMP / "readings.json"
    done = json.loads(keep.read_text()) if keep.exists() else {}
    for tag, e in json.loads((DATA / "core_direct.json").read_text()).items():
        for one in ("zero", "one"):
            R = (e.get(one) or {}).get("readings")
            if not R:
                continue
            old = done.setdefault(f"{tag} {one}", {})
            if len({str(r["V"]) for r in R}) == len(old):
                continue
            L = C.Lattice(tag)
            lab = {t: {tuple(l): k for k, (l, _) in enumerate(x)} for t, x in L.lab.items()}
            Vs = list(dict.fromkeys(tuple(map(tuple, r["V"])) for r in R))
            I = [tuple(lab[t][q] for t, q in zip(L.T, V, strict=True)) for V in Vs]
            f = TMP / f"{tag} {one}.scan".replace(" ", "_")
            use = {t: sorted({v[i] for v in I for i in range(len(L.T)) if L.T[i] == t}) for t in set(L.T)}
            W = [tuple(use[t].index(x) for t, x in zip(L.T, v, strict=True)) for v in I]            # the numbering of core_direct.dump
            if not f.exists():
                assert C.dump(L, I, TMP / "t.tab") == W
                f.write_text(subprocess.run([str(TMP / "scan"), str(TMP / "t.tab"), "1.6667" if one == "one" else "6", "2000000", "free", str(len(L.T)), "x"], input="".join(" ".join(map(str, w)) + "\n" for w in W), capture_output=True, text=True, check=True).stdout)
            s, t0 = f.read_text(), max(t0, time.time() - float(seconds) + 5)                       # at least five seconds of strings in every round
            rows, basis = defaultdict(list), [C.frame(x)[1] for x in L.T]
            for l in s.splitlines():
                f = [x.split() for x in l.split("|")]
                rows[tuple(map(int, f[0]))].append(f)
            for V, i, w in zip(Vs, I, W, strict=True):
                if str(V) in old:
                    continue
                if time.time() - t0 > float(seconds):
                    keep.write_text(json.dumps(done))
                    return print("stopped by the clock: strings done", sum(map(len, done.values())))
                new = []
                want = {tuple(round(float(r[k]), 4) for k in KEEP): r for r in R if tuple(map(tuple, r["V"])) == V}
                x, ch = C.chirals(L, i)
                P, al = np.array([c[0] for c in ch]), algebra(C.gauge(L, x))
                for f in sorted(rows[tuple(w)], key=lambda f: (round(float(f[4][0]), 5), int(f[4][1]) // 10)):
                    num = {"kY": round(float(f[4][0]), 5)} | dict(zip(NUM, map(int, f[5] + f[6] + f[7]), strict=True))
                    r = want.pop(tuple(round(float(num[k]), 4) for k in KEEP), None)
                    if r is None:
                        continue
                    pos = []
                    for q in (f[1], f[2]):
                        j, u = int(q[0]), int(q[1])
                        k0, rt = sum(b.shape[1] for b in basis[:j]), C.frame(L.T[j])[0]
                        y = rt @ x[k0:k0 + rt.shape[1]]
                        z = algebra(rt[np.abs(y - np.round(y)) < 1e-6])[u][1]
                        z = np.pad(z, ((0, 0), (k0, len(x) - k0 - z.shape[1])))
                        pos.append(next(n for n, (_, s) in enumerate(al) if len(s) == len(z) and np.abs(z @ np.linalg.pinv(s) @ s - z).max() < 1e-6))
                    y, k, Y = np.array(f[9], float), 0, []
                    for s in basis:
                        Y.append(y[k:k + len(s)] @ s)
                        k += len(s)
                    Y = np.concatenate(Y)
                    b = both(P, al, *pos, Y, C.gauge(L, x))
                    b |= {"tag": tag, "list": one, "small": r["small"], "kY": r["kY"], "stored": r["left with D = 0"], "one heavy up": r["up1"] == 1, "loose": r["loose"]}
                    new.append(b)
                assert not want, (tag, V, "readings not found again", len(want))
                old[str(V)] = new
    keep.write_text(json.dumps(done))
    out = [r for v in done.values() for q in v.values() for r in q]
    for k, v in done.items():
        n = [r for q in v.values() for r in q]
        print(f"{k}: strings {len(v)}, readings {len(n)} | D = 0: stored {sum(r['stored'] is not None for r in n)}, level now {sum(r['level'] is not None for r in n)}, flat {sum(r['flat'] is not None for r in n)}, exact {sum(r['exact'] is not None for r in n)}", flush=True)
    bad = [r for r in out if r["stored"] != r["exact"] or r["flat"] != r["exact"]]
    print("readings", len(out), "| the exact answer differs from the stored one or from flat", len(bad), "| level now different from stored", sum(r["level"] != r["stored"] for r in out))
    for r in bad:
        print("  ", r)
    print("shifts with one heavy up whose readings all lose D = 0:", sum(all(r["exact"] is None for r in out if (r["tag"], str(r["small"])) == k) for k in {(r["tag"], str(r["small"])) for r in out if r["one heavy up"]}))
    store(readings={"columns": ["lattice", "list", "shift", "k_Y", "stored", "level", "flat", "exact", "one heavy up"], "rows": [[r[k] for k in ("tag", "list", "small", "kY", "stored", "level", "flat", "exact", "one heavy up")] for r in out]})


# ---------------------------------------------------------------- forces
def runs(pairs, K, kinds):
    return np.array([kinds[k] for k, _ in pairs], float), np.array([q for _, q in pairs]), np.array(K, float)


def miss(S, m, K, ms, x, up, down, tie=None, high=None):
    """largest error of 1/alpha at M_Z for one common strength x; every mass between value / down and value * up, never under m_S.  Same convention as core_forces1.miss"""
    from scipy.optimize import linprog
    r, top = high(ms, 3e3, x)
    r = r - x * K
    lo, hi = np.log(top / np.clip(m * up, ms, top)) / 2 / np.pi, np.log(top / np.clip(m / down, ms, top)) / 2 / np.pi
    if up == down == 1:
        return float(np.abs(r - lo @ S).max())
    eq = {}
    if tie:                                                             # octet and weak triplet share one mass
        e = np.zeros(len(m) + 1)
        e[tie[0]], e[tie[1]] = 1, -1
        eq = {"A_eq": [e], "b_eq": [0.]}
    z = linprog(np.r_[np.zeros(len(m)), 1], A_ub=np.c_[np.vstack([S.T, -S.T]), -np.ones(6)], b_ub=np.r_[r, -r], bounds=[*zip(lo, hi, strict=True), (0, None)], method="highs", **eq)
    return float(z.fun) if z.status == 0 else 99.


def free(f, a=1., b=60.):
    """least value of f over the strength x, any x in (a, b): coarse steps, then every valley closed in"""
    from scipy.optimize import minimize_scalar
    g = np.r_[np.arange(a, 32, 1.), np.arange(32, b, 4.)]
    v = np.array([f(x) for x in g])
    i = [k for k in range(len(g)) if v[k] <= v[max(k - 1, 0)] and v[k] <= v[min(k + 1, len(g) - 1)] and v[k] < v.min() + 2.5]
    o = [minimize_scalar(f, bounds=(g[max(k - 1, 0)], g[min(k + 1, len(g) - 1)]), method="bounded", options={"xatol": 1e-3}) for k in i]
    return min(((float(z.fun), float(z.x)) for z in o), default=(float(v.min()), float(g[v.argmin()])))


def cases():
    """{name: (sets of pairs, levels, old grid, note)} with the stored masses of each report"""
    import core_forces1 as cf
    k = {**cf.PUSH, "8o": cf.PUSH["8"]}
    J = lambda n: json.loads((DATA / n).read_text())                    # noqa: E731
    sh, fair, m61, vac, m62 = J("core_m1sheet.json"), J("core_fair1.json"), J("core_m61.json"), J("core_m61vac.json"), J("core_m62.json")
    li = lambda r: [("8o" if a == "8" else a, q) for a in "QdeL8W" if a in r for q in r[a]]          # noqa: E731
    p6 = [tuple(q) for q in J("core_thresh.json")["M56, 41 pairs and the tuned Higgs, GeV (core_check70)"]]
    p6.remove(("Higgs or L", min(q for a, q in p6 if a == "Higgs or L")))
    g = np.arange(6, 20, .5)
    low = sorted((q, i) for i, (a, q) in enumerate(p6) if a == "doublet of half charges")
    out = {"M1 at P1": ([li(r) for r in sh["P1"]["draws"]], cf.K1, g), "M1 at P2": ([li(r) for r in sh["P2"]["draws"]], cf.K1, g),
           "M1, 35 values": (cf.draws(), cf.K1, g), "M1, 37 values of core-fair1": ([li(r) for r in fair["A"]["draws"]], cf.K1, g),
           "M56, 28 values": ([p6], cf.K56, np.arange(8, 30, .5)),
           "M61, 40 values": ([li(r) for r in m61["draws"]], cf.K1, np.arange(4, 20, .5)), "M61, 40 values, core-m61vac": ([li(r) for r in vac["draws 40"]], cf.K1, np.arange(4, 20, .5)),
           "M62, old point 0": ([li(r) for r in m62["draws"]["point 0"]], cf.K1, np.arange(4, 16, 1.)), "M62, old point 3": ([li(r) for r in m62["draws"]["point 3"]], cf.K1, np.arange(4, 16, 1.))}
    more = lambda d, tag: ([li(r) for r in d["draws"]], cf.K1, g)                                      # noqa: E731
    out |= {f"M1 with 104.0, {k}": more(v, k) for k, v in J("core_dpair.json").items() if k in ("P1+0.2,56=0.02", "P2+0.2,56=0.01")}
    out |= {f"M1, {k}": more(v, k) for k, v in J("core_small60.json")["points"].items() if v.get("draws")}
    f = TMP / "m62_repaired.json"
    if f.exists():
        out["M62, repaired"] = ([li(r) for r in json.loads(f.read_text())], cf.K1, np.arange(4, 16, 1.))
    print("lightest doublets of half charges in the list of M56:", [f"{q:.1e}" for q, _ in low[:3]])
    return out, k


def forces(only="", scales="1e7 1e8 1e9"):
    """only = part of the name of the cases wanted, "" = all"""
    import core_forces1 as cf
    cf.OUT = DATA / "core_forces1.json"                                 # stored masses, read only
    C, kinds = cases()
    res = json.loads(OUT.read_text()).get("forces", {}) if OUT.exists() else {}
    for n, (sets, K, grid) in C.items():
        if only and only not in n:
            continue
        for ms in map(float, scales.split()):
            row = {}
            for u, d in ((1, 1), (3, 3)):
                a, b, x = [], [], []
                for p in sets:
                    S, m, k = runs(p, K, kinds)
                    names = [q for q, _ in p]
                    f = functools.partial(miss, S, m, k, ms, up=u, down=d, tie=(names.index("8"), names.index("W")) if "8" in names else None, high=cf.high)
                    a.append(min(f(z) for z in grid))
                    v, y = free(f)
                    b.append(v)
                    x.append(y)
                row[str(u)] = {"old": [round(min(a), 2), round(max(a), 2)], "new": [round(min(b), 2), round(max(b), 2)], "each": [round(z, 3) for z in b], "strength": [round(min(x), 1), round(max(x), 1)], "pass old, new": [sum(z < .5 for z in a), sum(z < .5 for z in b)], "of": len(b)}
            res[f"{n} | {ms:.0e}"] = row
            print(f"{n} | m_S {ms:.0e}", " | ".join(f"factor {u}: old {r['old']} new {r['new']} pass {r['pass old, new']} of {r['of']}, x {r['strength']}" for u, r in row.items()), flush=True)
    store(forces=res)


def needs(ms="1e8"):
    """least common factor (own masses times or divided by it) that brings the miss to 0.5, any strength"""
    import core_forces1 as cf
    cf.OUT = DATA / "core_forces1.json"
    C, kinds = cases()
    ms, res = float(ms), {}
    for n, (sets, K, _) in C.items():
        o = []
        for p in sets:
            S, m, k = runs(p, K, kinds)
            names = [q for q, _ in p]
            tie = (names.index("8"), names.index("W")) if "8" in names and "35 values" in n else None
            ends = (7., 18.) if K[1] == 2 else (15., 32.)
            g = lambda c, S=S, m=m, k=k, tie=tie, ends=ends: free(functools.partial(miss, S, m, k, ms, up=np.exp(c), down=np.exp(c), tie=tie, high=cf.high), *ends)[0]       # noqa: E731
            lo, hi = 0., np.log(1e6)
            for _ in range(11):
                c = (lo + hi) / 2
                lo, hi = (lo, c) if g(c) <= .5 else (c, hi)
            o.append(float(f"{np.exp(hi):.3g}"))
        res[n] = o
        print(n, "| least factor for a miss of 0.5:", o, flush=True)
    store(factor=res)


# ---------------------------------------------------------------- the other strings


def order3():
    """the 14 strings with the third alone, every distinct reading"""
    out = []
    for n, s in enumerate(pickle.load(open(TMP / "strings.pkl", "rb"))):
        for m, r in enumerate(s["reads"]):
            b = both(s["P"], s["al"], *r["place"], r["Y"], s["roots"], 3)
            out.append([s["lattice"], list(map(int, s["v"])), m, b["level"], b["flat"], b["exact"]])
            print(n, *out[-1], flush=True)
    store(order3={"columns": ["lattice", "shift", "reading", "level", "flat", "exact"], "rows": out})


def symmetries(kind="triality", part="0", of="1"):
    """M60 (string 2, reading 0): every use of `level` in core_third.py, one part of the matter parities or of the baryon trialities"""
    import core_third as T
    C, flat = tools()
    s, r = T.one(2, 0)
    ms, _ = T.multiplets(s, r)
    P, a, c = s["P"], T.at(s, r), Counter()
    z = whole_numbers(P, s["roots"])
    A = [~o[a["N"]] for _, o in T.parities(s, r, ms)] if kind == "parity" else [q[a["N"]] == 0 for _, q in T.triality(s, r, ms)]
    for keep in A[int(part)::int(of)]:
        N = a["N"][keep]
        if len(N):
            u, v, w = C.level(P[N], 3 * P.sum(0)), flat(P[N], 3 * P.sum(0)), largest(z[N], 3 * z.sum(0))
            c[" | ".join(f"{n} {'no' if x is None else 'yes'}" for n, x in (("level", u), ("flat", v), ("exact", w)))] += 1
            if w is not None:
                c["yes: level lets the same fields on"] += u is not None and (u == w).all()
                c["yes: flat lets the same fields on"] += v is not None and (v == w).all()
    print("M60", kind, "part", part, "of", of, ":", len(A), dict(c), flush=True)
    (TMP / f"sym_{kind}_{part}.json").write_text(json.dumps({k: int(v) for k, v in c.items()}))


def masses60(which="three", *a):
    """core_third.parity, pairs, three or deep for M60 with the exact answer in place of `level`"""
    import core_third as T
    s, _ = T.one(2, 0)
    z = whole_numbers(s["P"], s["roots"])
    key = lambda p: tuple(np.round(p, 3) + 0.)                          # noqa: E731
    at = {key(p): q for p, q in zip(s["P"], z, strict=True)}

    def level(N, t):
        assert np.abs(t - 3 * s["P"].sum(0)).max() < 1e-6
        return largest(np.array([at[key(p)] for p in N]), 3 * z.sum(0))
    T.D.level = level
    getattr(T, which)(2, 0, *a)


def gather():
    """adds the parts of `symmetries` to the json"""
    o = {}
    for k in ("parity", "triality"):
        c = Counter()
        for f in sorted(TMP.glob(f"sym_{k}_*.json")):
            c.update(json.loads(f.read_text()))
        o[k] = dict(c)
    print(o)
    store(**{"M60 symmetries": o})


def m58():
    import core_filter70 as F
    d = json.loads((DATA / "core_direct.json").read_text())["A11 D7 E6-E6"]
    F.HERE = TMP / "m58"
    F.HERE.mkdir(exist_ok=True)
    (F.HERE / "core_direct.json").write_text(json.dumps({"A11 D7 E6-E6": {"one": {"readings": [r for r in d["one"]["readings"] if r["small"] == [200, 41, 12, 19]]}}}))
    if not (F.HERE / "scan").exists():
        (F.HERE / "scan").symlink_to(TMP / "scan")
    F.build(F.HERE)
    return F, F.get(json.loads((F.HERE / "readings.json").read_text())[0])


def parities(only="M56"):
    """each different set of even neutral fields once, counted with the number of parities that have it"""
    from core_forces import Group
    from sixth_susy_parity import Even
    from sixth_susy_parity import parities as every
    from sixth_susy_vacuum import centre
    C, flat = tools()
    F, M58 = m58()
    for nm, M in (("M56", F.m56()), ("M58", M58)):
        if nm != only:
            continue
        N, t = M.at["N"], M.P.sum(0)
        whole = whole_numbers(M.P, M.g)
        on, w = flat(M.P[N], t), largest(whole[N], whole.sum(0))
        u = C.level(M.P[N], t)
        print(nm, "neutral", len(N), "| level lets on", None if u is None else int(u.sum()), "flat", None if on is None else int(on.sum()), "exact", None if w is None else int(w.sum()), "| error, least size, condition", sure(M.P[N], t))
        G = Group(M)
        e, z = G.solve(N[on], tries=2)
        n = G.left(z)[0]
        print("   whole group, all of them on: violation", f"{e:.0e}", "forces left", int(n), "of", G.dim)
        names, c, seen = (centre(M) or [([], 0)])[0][0], Counter(), {}             # M56: its half charges are free, nothing to keep whole
        _, X, Z = every(M)
        for q in Z:
            odd = (X @ q % 2).astype(bool)
            seen.setdefault(odd[N].tobytes(), [odd, set()])[1].add(odd.tobytes())
        for odd, same in seen.values():
            for tag, h in (("free", []), ("binding forces whole", names))[:1 + bool(names)]:
                v = Even(M, odd, h)
                a = bool(len(v.p) and v.solvable())
                b = bool(len(v.p) and largest(whole[[k[0] for k in v.kinds]], whole.sum(0)) is not None)
                l = bool(len(v.p) and C.level(v.p, t) is not None)
                c[tag, "Vac " + "ny"[a], "level " + "ny"[l], "exact " + "ny"[b]] += len(same)
        print("   parities", len(Z), "different", len(seen), {" | ".join(k): v for k, v in c.items()}, flush=True)
        store(**{nm: {"D = 0 of the whole group, violation": float(e), "forces left": int(n), "parities": {" | ".join(k): v for k, v in c.items()}}})


def field25():
    import core_filter70 as F
    from sixth_susy_parity import parities as every
    C, flat = tools()
    M = F.m56()
    X, d4 = every(M)[1], M.al[next(i for i, (n, _) in enumerate(M.al) if n == "D4")][1]
    for q in json.loads((DATA / "core_forces_51.json").read_text())["sets"]:
        if q["deg"] != 3:
            continue
        o = (X @ np.array(q["z"]) % 2).astype(bool)
        E = np.array([n for n in M.at["N"] if not o[n] and np.abs(d4 @ M.P[n]).max() < 1e-6])
        r = [f(M.P[E], M.P.sum(0)) for f in (C.level, flat)]
        print("parity", "".join(map(str, q["z"])), "fields", len(E), "| on: level, flat", [None if x is None else int(x.sum()) for x in r], "| field 25 on", [None if x is None else bool(x[E == 25].any()) for x in r])


def m60():
    """point Azc of M60: pairs of core_forces56.m60 (CORE_TMP/m60_pairs.pkl), same conventions as core_forces56.forces60"""
    import core_forces56 as F
    p = pickle.load(open(TMP / "m60_pairs.pkl", "rb"))
    res = {}
    for ms in (1e8, 1e9, 1e10, 1e11, 1e12):
        row = {}
        for nm, u, d in (("1", 1, 1), ("3", 3, 3), ("3 above, 10 below", 3, 10)):
            f = lambda x, u=u, d=d, ms=ms: float(F.miss60(p, ms, x, u, d)[0])       # noqa: E731
            v, x = free(f, 2., 50.)
            row[nm] = {"old": round(min(f(x) for x in np.arange(4, 32, .5)), 2), "new": round(v, 2), "strength": round(x, 1)}
        res[f"M60, Azc | {ms:.0e}"] = row
        print(f"M60 at Azc, m_S {ms:.0e}", row, flush=True)
    store(m60=res)


def m62():
    """masses of the eight repaired points of M62 (core_pairtest.json), two draws each, as in core_m62.scatter -> CORE_TMP/m62_repaired.json; then `forces "" repaired`"""
    import core_m62 as c
    d = json.loads((DATA / "core_pairtest.json").read_text())["repaired"]
    F, s, out = c.fair("M62"), None, []
    for k, p in enumerate(d["points"]):
        y = np.array(p["log values, phases"], float)
        s = s or c.At(F, "M62", d["on"], y, 7, 12)
        s.char = 72
        s.move(y)
        for i in (0, 1):
            r = s.draw(100 + i)
            print(k, i, "miss at factor 3 as stored", [c.fit(r, ms)[0] for ms in (1e7, 1e8, 1e9)], "lightest doublets", [f"{q:.0e}" for q in sorted(r["L"])[:2]], flush=True)
            out.append({a: list(map(float, v)) for a, v in r.items() if a in ("Q", "d", "e", "L", "8", "W", "tuned")})
    (TMP / "m62_repaired.json").write_text(json.dumps(out))


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    globals()[sys.argv[1]](*sys.argv[2:])

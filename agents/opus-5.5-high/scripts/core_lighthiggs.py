# ruff: noqa: B023, E501, E731, E741
r"""core-lighthiggs: is the Higgs of M1 (551D40AD725A) light because its mass needs many values multiplied?  (report core-lighthiggs.md, R14900 to R14919)

orders TAG     : least number of values, of ANY length, in every mass and Yukawa entry (integer programme over the charges, then the full selection rules); cheapest matchings
bounds TAG     : what the identity of core-best says about it, for each of the nine pairs (Hu, Hd):   m(down + 3 octets) - n(lepton)  <=  n(Higgs)  <=  n(down) + 3 n(octet) + m(- lepton)
                 m(q) = least number of values of any product with charge q; also: is every value of the set part of a neutral product?  (if so no mass allowed by charges is lost)
sizes TAGS     : the same matchings with the stored values, coefficients one:  mass = M_S / 2.5 x product of (2.5 v)
cases KIND     : the 1636 cases of core-fair1 (stored set + one field) or its 6611 supports (WORK/clean.pkl of `core_fair1.py osc`, `search 5`, a minute and a half): Higgs beyond five values, extra pairs within?
last KIND MISS A B : exact Higgs order of those sets, places A to B
passing KIND M : those with at most M extra pairs beyond five values that keep D = 0, only our forces and an octet mass -> pass.pkl
every, survivors, whole A : one after another: first one-term equation to seven fields; Higgs order; every other mass by charges -> whole.json
solve A B, spread A B N, sheet I W : zeros of D and F (exact, four fields) of the sets of whole.json, size of the Higgs there, all masses with coefficients one
tie W N        : the identity in sizes;   control I TOP : Higgs block by direct listing;   zero KIND A B : the thirteen sets of `last supports 0`;   store : data/core_lighthiggs.json
closing pass (criterion: reports/core-lighthiggs-criterion.md), after `cases supports`, `passing supports 99` and `every` until all are done:
closing, third  : top at 0 or 1 value and Higgs at 25 or more among the 514 stored supports; then zeros and extra pairs;   store2 : data/core_lighthiggs_closing.json
restore I ..., induced I W LEAST : worst case of the small values that switched-off fields get (I = P1 is the control, where the true values are known)
TAG = 37 (P1, P2) | 40 (with the three small values) | 41 (with 104.0 too)
SCRATCH = folder of task m1-joint (L.pkl, parts.json); WORK = class*.pkl, terms.pkl, clean.pkl of core_fair1.py; OUT = folder for orders*.pkl
Run: SCRATCH=... WORK=... OUT=... PYTHONPATH=src:agents/opus-5.5-high/scripts python core_lighthiggs.py <command>
"""
import itertools
import json
import os
import pickle
import sys
import time
from collections import Counter
from pathlib import Path

import core_fair1 as c
import numpy as np
from core_octet import solve as ilp
from generic_count_lib import hnf, inside
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.optimize import linear_sum_assignment as lsa

OUT = Path(os.environ.get("OUT", "."))
BIG = 1e4
EVEN_H, EVEN_L = ("14.0", "37.0", "51.0"), ("39.1", "53.0", "103.0")            # the three even pairs: Higgs and two extra ones
j37 = lambda: json.loads((c.HERE / "core_m1sheet.json").read_text())
jd = lambda: json.loads((c.HERE / "core_dpair.json").read_text())


def names(tag):
    return j37()["P1"]["names"][:37] if tag == "37" else j37()["P1"]["names"] if tag == "40" else jd()["P1+0.05"]["names"]


class Charges:
    """products of values of ON by charge"""
    def __init__(s, on):
        import m4_exact_scale as sl
        s.on, s.ids = list(on), [int(c.ct.neu[i]) for i in on]
        s.L, s.g, s.n, s.open, s.most, s.long = sl.Least(c.m, s.ids), c.gr.Terms(str(c.SCR / "L.pkl"), 0, [c.nm[i] for i in on]), len(on), 0, 99, 0

    def entry(s, f, b=None, tries=12, secs=20):
        """cheapest allowed product with the fields f: (cost, places in ON) or (None, reason); b = cost of each value, 1 if absent"""
        r, got = (c.m.t - sum(c.m.x[j] for j in f)).astype(float), []
        co = np.ones(s.n) if b is None else np.asarray(b, float)
        for _ in range(tries):
            e, st = ilp(s.L, co + (1e-5 if b is None else 2e-3), r, s.n, got, 60, secs)
            if e is None:
                return None, "none" if st == 2 and not got else f"stop {st} after {len(got)}"
            s.open += st != 0               # stopped by the clock: the product exists, its being the cheapest is not proved
            w = [i for i, k in enumerate(e) for _ in range(k)]
            full = [*f, *(s.ids[i] for i in w)]
            if len(w) > s.most and s.g.c.allowed(full):                 # hidden invariants of very long products do not fit in memory: selection rules only
                s.long += 1
                return float(co @ e), w
            if len(w) <= s.most and s.g.ok(full):
                return float(co @ e), w
            got.append(e)
        return None, f"{tries} products fail the full rules, the last with {int(got[-1].sum())} values"

    def least(s, r, low=None, secs=4):
        """least number of values with charge r (python integers), by charges only"""
        L, r, lo = s.L, np.array(r, float), np.zeros(s.n)
        if low is not None:
            lo[low] = 1
        z = milp(np.r_[np.ones(s.n), np.zeros(L.k)], constraints=LinearConstraint(L.a, r, r), integrality=np.ones(s.n + L.k),
                 bounds=Bounds(np.r_[lo, np.full(L.k, -1e4)], np.r_[np.full(s.n, 80), np.full(L.k, 1e4)]), options={"time_limit": secs})
        return ("none" if z.status == 2 else f"stop, at least {np.ceil((z.mip_dual_bound or 0) - 1e-6):.0f}, at most {round(z.fun) if z.x is not None else '?'}") if z.status else round(z.fun)


def match(M):
    """cost of the cheapest matching with 0, 1, ... rows and its steps"""
    n, l = M.shape
    w = []
    for q in range(n + 1):
        K = n - q
        X = np.full((n + K, l + K), BIG)
        X[:n, :l], X[:n, l:], X[n:, :l] = M, 0, 0
        i, j = lsa(X)
        w.append(X[i, j].sum())
    return [round(float(b - a), 2) if b < BIG else None for a, b in itertools.pairwise(w)]


def matrices(on, b=None, tags="QdeL8W", quiet=False):
    q = Charges(on)
    lat = c.m.lattice(c.ct.neu[list(on)])
    red = lambda v: c.reduce(lat, v)
    w, out, bad = red(c.m.t), {}, Counter()
    for k in ([*tags, "yu", "yd", "ye"] if tags == "QdeL8W" else tags):
        sh = [c.T[t] for t in c.B[k]]
        M, P = np.full([len(v) for v in sh], BIG), {}
        for f in itertools.product(*sh):
            if red(sum(c.m.x[j] for j in f)) != w:
                continue
            v, p = q.entry(f, b)
            i = tuple(a.index(j) for a, j in zip(sh, f, strict=True))
            if v is None:
                bad[k, p] += 1
            else:
                M[i], P[i] = v, p
        out[k] = M, P
    if not quiet:
        print("entries allowed by charges without a product found:", dict(bad) or "none", "| not proved cheapest:", q.open)
    return out


pos = lambda k, n: [next(i for i, j in enumerate(c.T[k]) if c.m.c.name[j] == x) for x in n]


def summary(M):
    U, D = pos("H", EVEN_H), pos("L", EVEN_L)
    ho, lep = [i for i in range(len(c.T["H"])) if i not in U], [i for i in range(len(c.T["L"])) if i not in D]
    E = M["L"][0][np.ix_(U, D)]
    r = {"even block (rows 14.0 37.0 51.0, columns 39.1 53.0 103.0)": E.tolist(), "even pairs, the last is the Higgs": match(E), "odd L": match(M["L"][0][np.ix_(ho, lep)])}
    return r | {k: match(M[k][0]) for k in M if k in "QdeL8W" and k != "L"}


def orders(tag, tags="QdeL8W"):
    """TAGS = QdeL8W: all entries (a minute); L, Qde8W: only those (seconds)"""
    on, t0 = [c.at[n] for n in names(tag)], time.time()
    M = matrices(on, tags=tags)
    if "L" not in tags:
        print(tag, {k: match(v[0]) for k, v in M.items()}, round(time.time() - t0), "s")
        return
    r = summary(M)
    if tags == "QdeL8W":
        (OUT / f"orders{tag}.pkl").write_bytes(pickle.dumps((on, M)))
        O, m = c.Orders.__new__(c.Orders), {k: np.where(v[0] < BIG, v[0], c.BIG) for k, v in M.items()}
        r |= {"light masses, heaviest first (values beyond the cheapest heavy masses)": O.one(m, pos("H", EVEN_H), pos("L", EVEN_L))}
    for k, v in r.items():
        print(tag, k, v)
    for i, p in M["L"][1].items():
        a, b = c.m.c.name[c.T["H"][i[0]]], c.m.c.name[c.T["L"][i[1]]]
        if a in EVEN_H:
            print("   Higgs entry", a, b, len(p), "values:", " ".join(c.nm[on[x]] for x in p))
    print(round(time.time() - t0), "s")


def bounds(tag):
    on, M = pickle.loads((OUT / f"orders{tag}.pkl").read_bytes())
    q, x, t = Charges(on), c.m.x.astype(object), c.m.t.astype(object)
    s = lambda k: sum(x[j] for j in c.T[k])
    zero, z0 = hnf(c.m.mods), 0 * t
    m = {k: v[0] for k, v in M.items()}
    free = [c.nm[i] for a, i in enumerate(on) if not isinstance(q.least(z0, low=a), int)]
    print(tag, "values that are in no neutral product:", free or "none")
    no = int(m["8"][0, 0])
    for a, b in itertools.product(EVEN_H, EVEN_L):
        (u,), (d,) = pos("H", [a]), pos("L", [b])
        hu, hd = x[c.T["H"][u]], x[c.T["L"][d]]
        full = np.full((12, 12), BIG)
        full[:4, :11], full[:4, 11:], full[4:, :11] = m["yd"][:, :, d], m["Q"].T, m["d"]
        i, j = lsa(full)
        nd = full[i, j].sum()
        H, L = [i for i in range(6) if i != u], [i for i in range(9) if i != d]
        lept = np.full((10, 10), BIG)
        lept[:8, :5], lept[:8, 5:], lept[8:, :5] = np.minimum(m["ye"][L, :, d], np.swapaxes(m["ye"], 0, 2)[L, :, d]), m["L"][np.ix_(H, L)].T, m["e"]
        i, j = lsa(lept)
        nl = lept[i, j].sum()
        rd, ro, rl = 12 * t - s("Q") - s("Qb") - s("d") - s("db") - 3 * hd, t - 2 * x[c.T["T1,1,0,0"][0]], 10 * t - s("L") - s("H") - s("e") - s("eb") + hu + hd - 3 * hd
        assert inside(zero, rd + 3 * ro - rl - (t - hu - hd))
        up, down = q.least(-rl), q.least(rd + 3 * ro)
        lo = [f"{down - nl:.0f}"] if isinstance(down, int) else [down, "minus", nl]
        hi = f"{nd + 3 * no + up:.0f}" if isinstance(up, int) else up
        print(f"  ({a}, {b}) Higgs entry {m['L'][u, d]:.0f} | down {nd:.0f}, octet {no}, leptons with the other extra pairs {nl:.0f} | m(down + 3 octets) {down}, m(- lepton) {up} | identity: from", *lo, "to", hi, flush=True)


def points():
    return {**{t: j37()[t] for t in ("P1", "P2")}, **{t: z for t, z in jd().items() if isinstance(z, dict) and "draws" in z}}


def sizes(*tags):
    """TAGS of points(), all if none: the nine even entries with the values of the point (four seconds each at most: a product found and not proved largest is a floor for the mass)"""
    Z = points()
    for t in tags or Z:
        z = Z[t]
        on = [c.at[n] for n in z["names"]]
        v = np.exp(np.array(z["log values"], float)[:, 0])
        b, q = np.maximum(-np.log10(2.5 * v), 0), Charges(on)            # a value over 0.4 costs nothing: without this the largest product does not exist
        gev = lambda s: float(f"{c.MS / 2.5 * 10**-s:.1e}")
        A = [[q.entry((c.T["H"][u], c.T["L"][d]), b, secs=4) for d in pos("L", EVEN_L)] for u in pos("H", EVEN_H)]
        r = match(np.array([[BIG if x is None else x for x, _ in y] for y in A]))
        print(t, len(on), "values", f"{v.min():.0e} to {v.max():.2f} | two extra pairs and Higgs, coefficients one, GeV", [gev(x) for x in r], "| Higgs, stored draws", c.rng2([d["tuned"][0] for d in z["draws"]]),
              "| entries (values, GeV)", [[(len(p), gev(x)) if x is not None else p for x, p in y] for y in A], "| stopped by the clock", q.open, flush=True)


def cases(kind="cases"):
    """KIND = cases or supports.  terms.pkl: every product of up to five of the 128 values.  For each set, the class of (Hu, Hd) with as many H as L, and its last pair = the Higgs."""
    O, T0, n, keep, seen = c.Orders(c.get("terms.pkl")), time.time(), Counter(), [], {}
    S = [sorted({c.at[x] for x in c.P[i]["names"]} | {f}) for i, f in c.cases()] if kind == "cases" else [on for on, _ in c.get("clean.pkl")]
    H, L = c.T["H"], c.T["L"]
    for on in S:
        out, mat = np.array([~x & (2**64 - 1) for x in c.bits(on)], np.uint64), {}
        for k in "QdeL":
            i, v, w = O.o[k]
            g = ~(w & out).any(1)
            mat[k] = np.full([len(c.T[x]) for x in c.B[k]], BIG)
            np.minimum.at(mat[k], tuple(x[g] for x in i), v[g])
        lat = c.m.lattice(c.ct.neu[on])
        cH, cL = [c.reduce(lat, c.m.x[j]) for j in H], [c.reduce(lat, c.m.t - c.m.x[j]) for j in L]
        part = tuple(tuple(z == h for z in cH + cL) for h in dict.fromkeys(cH))
        rest = sum((match(mat[q]) for q in "Qde"), [])
        best = None
        for p in part:
            U, D = np.flatnonzero(p[:6]), np.flatnonzero(p[6:])
            if len(U) != len(D):
                continue
            seen[tuple(U), tuple(D)] = seen.get((tuple(U), tuple(D)), 0) + 1
            ho, lep = np.setdiff1d(range(6), U), np.setdiff1d(range(9), D)
            e = match(mat["L"][np.ix_(U, D)])
            ex = rest + e[:-1] + (match(mat["L"][np.ix_(ho, lep)]) if len(ho) else [])
            y = sum(x is None for x in ex), -(e[-1] or 99), max((x for x in ex if x is not None), default=0), tuple(U), tuple(D)
            best = min(best or y, y)
        n[-best[1], best[0]] += 1
        keep.append((on, best))
    print(kind, len(S), "| {(values in the Higgs mass, 99 = more than 5; extra pairs with no product to 5 values): number}", sorted(n.items()), "| (Hu type, Hd type) blocks", {str(([c.m.c.name[H[i]] for i in k[0]], [c.m.c.name[L[i]] for i in k[1]])): v for k, v in seen.items()}, round(time.time() - T0), "s", flush=True)
    (OUT / f"{kind}.pkl").write_bytes(pickle.dumps(keep))


def last(kind="cases", miss="0", a="0", b="999999"):
    """exact Higgs order, any length, for the sets of cases() whose Higgs has no product to 5 values and with MISS extra pairs without one; places A to B of that list"""
    todo, T0, res, H, L = [z for z in pickle.loads((OUT / f"{kind}.pkl").read_bytes()) if z[1][1] == -99 and z[1][0] == int(miss)], time.time(), [], c.T["H"], c.T["L"]
    for on, (_, _, top, U, D) in todo[int(a):int(b)]:
        q = Charges(on)
        A = [[q.entry((H[u], L[d]), secs=3) for d in D] for u in U]
        e = match(np.array([[BIG if x is None else x for x, _ in y] for y in A]))
        res.append((e[-1] or 99, top, e, q.open, sum(x is None for y in A for x, _ in y), on, U, D))
    n = Counter(z[0] for z in res)
    print(kind, "missing", miss, "| places", a, b, "of", len(todo), "| {values in the Higgs mass: sets}", sorted(n.items()), "| products not proved cheapest", sum(z[3] for z in res), "| entries without product", sum(z[4] for z in res), round(time.time() - T0), "s")
    for z in sorted(res, key=lambda z: -z[0])[:4]:
        print("   ", z[:5], len(z[5]), "values on:", " ".join(c.nm[i] for i in z[5]))
    (OUT / f"last_{kind}_{miss}_{a}.pkl").write_bytes(pickle.dumps(res))


def passing(kind="supports", most="3"):
    """of the sets with at most MOST extra pairs beyond 5 values and the Higgs beyond 5: D = 0 with every value on, no extra U(1) on matter, all 22 hidden generators broken, octet and triplet allowed"""
    n, out, r_, T0 = Counter(), [], np.random.default_rng(5), time.time()
    o8, tr = (sum(c.m.x[j] for j in 2 * c.T[k]) for k in ("T1,1,0,0", "T0,0,2,0"))
    for on, best in pickle.loads((OUT / f"{kind}.pkl").read_bytes()):
        if int(most) < 99 and (best[1] != -99 or best[0] > int(most)):                       # MOST = 99: every set, whatever its Higgs
            continue
        k, lat, x = c.ct.cone(on), c.m.lattice(c.ct.neu[on]), np.zeros(len(c.FL), complex)
        ok = [k is not None and len(k) == len(on), c.ct.leftover(on)[0] == 0, all(i in c.back for i in on)]
        if ok[2]:
            x[[c.back[i] for i in on]] = r_.normal(size=(len(on), 2)) @ (1, 1j)
            s = np.linalg.svd(np.array(c.moved(x)), compute_uv=False)
            ok[2] = int((s > 1e-9 * s[0]).sum()) == 22
        ok += [c.reduce(lat, o8) == c.reduce(lat, c.m.t) == c.reduce(lat, tr)]
        n[best[0], *map(int, ok)] += 1
        if all(ok):
            out.append((on, best))
    print(kind, "| {(extra pairs beyond 5 values, D = 0, no extra U(1), 22 broken, octet and triplet): sets}", sorted(n.items()), "| pass", len(out), round(time.time() - T0), "s")
    (OUT / "pass.pkl").write_bytes(pickle.dumps(out))


def lone(on, top=7):
    """first number of fields at which an equation F = 0 has one product only, and those equations"""
    q, n = Charges(on), Counter()
    w = c.reduce(lat := c.m.lattice(c.ct.neu[on]), c.m.t)
    use = [(i, j) for i, j in enumerate(c.ct.neu) if c.reduce(lat, c.m.x[j]) == w]
    for d in range(3, top + 1):
        for i, j in use:
            n[i] += len(q.g.rows([j], d - 1)) if n[i] < 2 else 0
        if d > 3 and (one := [c.nm[i] for i in n if n[i] == 1]):
            return d, one
    return None, []


def zero(kind="supports", a="0", b="99", secs="4"):
    """sets of `last KIND 0`: one-term equations to seven fields, zeros of D and F (exact, four fields) and the size of the Higgs mass there, coefficients one"""
    for z in pickle.loads((OUT / f"last_{kind}_0_0.pkl").read_bytes())[int(a):int(b)]:
        on, U, D = z[5:]
        s, st = c.Point([c.back[i] for i in on]).solve(40, float(secs), 1e-5)
        print(f"Higgs {z[0]:.0f} values, {len(on)} on | first one-term equation", *lone(on), "| zeros", len(s), "of", len(st), f"least cost {min(st)[0]:.0e}", flush=True)
        for y in s[:3]:
            v = np.exp(y[:len(on)])
            b_, q = np.maximum(-np.log10(2.5 * v), 0), Charges(on)
            A = [[q.entry((c.T["H"][u], c.T["L"][d]), b_, secs=2) for d in D] for u in U]
            r = match(np.array([[BIG if x is None else x for x, _ in w] for w in A]))
            print("     values", f"{v.min():.0e} to {v.max():.2f} | even pairs, the last is the Higgs, GeV", [f"{c.MS / 2.5 * 10**-x:.1e}" for x in r], "| stopped", q.open, flush=True)


def every(secs="50"):
    """pass.pkl: first one-term equation to seven fields of every set, resumable -> OUT/every.json"""
    f, T0 = OUT / "every.json", time.time()
    done = json.loads(f.read_text()) if f.exists() else []
    S = pickle.loads((OUT / "pass.pkl").read_bytes())
    for on, (miss, *_) in S[len(done):]:
        if time.time() - T0 > float(secs):
            break
        done.append([[c.nm[i] for i in on], miss, *lone(on)])
    f.write_text(json.dumps(done))
    print(len(done), "of", len(S), "| {(extra pairs beyond 5 values, first one-term equation, None = none to seven fields): sets}", sorted(Counter((z[1], str(z[2])) for z in done).items()))


def survivors(secs="50"):
    """Higgs order by charges of the sets without a one-term equation, resumable -> OUT/survivors.json"""
    f, T0, H, L = OUT / "survivors.json", time.time(), c.T["H"], c.T["L"]
    done = json.loads(f.read_text()) if f.exists() else []
    S = [(p, z) for p, z in zip(pickle.loads((OUT / "pass.pkl").read_bytes()), json.loads((OUT / "every.json").read_text()), strict=False) if z[2] is None]
    for (on, (miss, _, _, U, D)), _ in S[len(done):]:
        if time.time() - T0 > float(secs):
            break
        q, lo, hi = Charges(on), np.full((len(U), len(D)), BIG), np.full((len(U), len(D)), BIG)
        for i, u in enumerate(U):
            for j, d in enumerate(D):
                r = q.least(c.m.t - c.m.x[H[u]] - c.m.x[L[d]], secs=1.5)              # by charges: the full rules can only make it longer
                if isinstance(r, str) and r != "none":
                    x = r.replace(",", "").split()
                    lo[i, j], hi[i, j] = float(x[3]), BIG if x[-1] == "?" else float(x[-1])
                elif r != "none":
                    lo[i, j] = hi[i, j] = r
        done.append([[c.nm[i] for i in on], miss, match(lo), match(hi), lo.tolist()])
        f.write_text(json.dumps(done))
    print(len(done), "of", len(S), "| {(extra pairs beyond 5 values, least and most values in the Higgs mass, by charges): sets}", sorted(Counter((z[1], str(z[2][-1]), str(z[3][-1])) for z in done).items()))


def charge_orders(on, U, D, secs=1.):
    """every mass of a set, least number of values by charges; {entry kind: matrix}, entries stopped by the clock, values that no neutral product contains"""
    q, lat, M, stop = Charges(on), c.m.lattice(c.ct.neu[on]), {}, 0
    w = c.reduce(lat, c.m.t)
    for k in ("Q", "d", "e", "L", "8", "W", "yu", "yd", "ye"):
        sh = [c.T[t] for t in c.B[k]]
        M[k], memo = np.full([len(v) for v in sh], BIG), {}
        for i in itertools.product(*[range(len(v)) for v in sh]):
            f = [v[a] for v, a in zip(sh, i, strict=True)]
            if (k == "yu" and i[2] not in U) or (k in ("yd", "ye") and i[2] not in D) or (k == "ye" and i[0] in D) or c.reduce(lat, sum(c.m.x[j] for j in f)) != w:
                continue
            r = c.m.t - sum(c.m.x[j] for j in f)
            key = tuple(r.tolist())
            if key not in memo:
                memo[key] = q.least(r, secs=secs)
            v = memo[key]
            if isinstance(v, str) and v != "none":
                stop += 1
                v = v.replace(",", "").split()[3]
            if v != "none":
                M[k][i] = float(v)
    alone = [c.nm[i] for a, i in enumerate(on) if q.least(0 * c.m.t, low=a, secs=secs) == "none"]
    return M, stop, alone


def whole(a="0", secs="50"):
    """from place A on: all masses of the sets of survivors(), resumable -> OUT/whole.json"""
    f, T0 = OUT / "whole.json", time.time()
    done, S = json.loads(f.read_text()) if f.exists() else {}, json.loads((OUT / "survivors.json").read_text())
    blocks = {tuple(on): (U, D) for on, (_, _, _, U, D) in pickle.loads((OUT / "pass.pkl").read_bytes())}
    for i, z in list(enumerate(S))[int(a):]:
        if str(i) in done or time.time() - T0 > float(secs):
            continue
        on = [c.at[n] for n in z[0]]
        U, D = map(list, blocks[tuple(on)])
        M, stop, alone = charge_orders(on, U, D)
        ho, lep = [j for j in range(6) if j not in U], [j for j in range(9) if j not in D]
        O, m = c.Orders.__new__(c.Orders), {k: np.where(v < BIG, v, c.BIG) for k, v in M.items()}
        r = {"Higgs block": match(M["L"][np.ix_(U, D)]), "odd L": match(M["L"][np.ix_(ho, lep)]) if ho else []} | {k: match(M[k]) for k in "Qde8W"} | {"light": O.one(m, U, D), "stopped": stop, "in no neutral product": alone, "names": z[0], "hu": U, "hd": D}
        done[str(i)] = r
        f.write_text(json.dumps(done, default=int))
        print(i, len(on), {k: v for k, v in r.items() if k not in ("names", "hu", "hd")}, round(time.time() - T0), "s", flush=True)


def largest(q, f, b, secs=2.):
    """cheapest cost of a product with the fields f by charges alone, a floor (dual bound): the mass is at most this size"""
    r = (c.m.t - sum(c.m.x[j] for j in f)).astype(float)
    z = milp(np.r_[b + 1e-4, np.zeros(q.L.k)], constraints=LinearConstraint(q.L.a, r, r), integrality=np.ones(q.n + q.L.k),
             bounds=Bounds(np.r_[np.zeros(q.n), np.full(q.L.k, -1e4)], np.r_[np.full(q.n, 80), np.full(q.L.k, 1e4)]), options={"time_limit": secs, "mip_rel_gap": .02})
    return BIG if z.status == 2 else max(z.mip_dual_bound or 0., 0.)


def block(on, y, H, L):
    b, q = np.maximum(-np.log10(2.5 * np.exp(y[:len(on)])), 0), Charges(on)
    return match(np.array([[largest(q, (u, d), b) for d in L] for u in H]))


gev = lambda x: None if x is None else f"{c.MS / 2.5 * 10**-x:.1e}"


def solve(a, b, show="1", secs="3", low="1e-5"):
    """zeros of D and F (exact, four fields) for the sets A to B - 1 of whole.json, and the Higgs block there, coefficients one, largest sizes that the charges allow"""
    W = json.loads((OUT / "whole.json").read_text())
    for i in range(int(a), int(b)):
        if str(i) not in W:
            continue
        w = W[str(i)]
        on = [c.at[n] for n in w["names"]]
        p = c.Point([c.back[j] for j in on])
        s, st = p.solve(60, float(secs), float(low))
        cost, small = min(st)
        print(i, len(on), "on, Higgs", w["Higgs block"][-1], "values | equations", len(p.eq), "| fewest terms", min(Counter(p.r.tolist()).values()), "| zeros", len(s), "of", len(st), f"| least cost {cost:.0e} with smallest value {small:.0e}", flush=True)
        s = sorted(s, key=lambda y: np.ptp(y[:len(on)]))[:int(show)]
        (OUT / f"zeros{i}.pkl").write_bytes(pickle.dumps((on, s)))
        for y in s:
            v = np.exp(y[:len(on)])
            print("     values", f"{v.min():.0e} to {v.max():.2f}, middle {np.median(v):.2f} | Higgs block, GeV", [gev(x) for x in block(on, y, [c.T["H"][u] for u in w["hu"]], [c.T["L"][d] for d in w["hd"]])], flush=True)


def spread(a, b, n="40"):
    """Higgs size over all zeros found from N random starts, sets A to B - 1; the lightest zero is kept in OUT/best<i>.pkl"""
    W = json.loads((OUT / "whole.json").read_text())
    for i in range(int(a), int(b)):
        w = W.get(str(i))
        if w is None or w["Higgs block"][-1] is None:
            continue
        on = [c.at[x] for x in w["names"]]
        s, st = c.Point([c.back[j] for j in on]).solve(int(n), 4, 1e-3)
        H, L = [c.T["H"][u] for u in w["hu"]], [c.T["L"][d] for d in w["hd"]]
        h = sorted((block(on, y, H, L)[-1], k) for k, y in enumerate(s))
        print(i, len(on), "on, Higgs", w["Higgs block"][-1], "values, light", w["light"], "| zeros", len(s), "of", len(st), "| Higgs, GeV", (gev(h[-1][0]), "to", gev(h[0][0]), "middle", gev(h[len(h) // 2][0])) if h else None, flush=True)
        if h:
            (OUT / f"best{i}.pkl").write_bytes(pickle.dumps((on, w["hu"], w["hd"], s[h[-1][1]], s[h[len(h) // 2][1]])))


def sheet(i, which="1", kinds="Q d e L 8 W yu yd ye"):
    """all masses of set I at a stored zero (0 = lightest Higgs, 1 = middle), coefficients one, products that the full rules allow"""
    on, U, D, *y = pickle.loads((OUT / f"best{i}.pkl").read_bytes())
    y, T0, lat = y[int(which)], time.time(), c.m.lattice(c.ct.neu[on])
    b, q, w, M, lost = np.maximum(-np.log10(2.5 * np.exp(y[:len(on)])), 0), Charges(on), c.reduce(lat, c.m.t), {}, Counter()
    q.most = 10
    for k in kinds.split():
        sh = [c.T[t] for t in c.B[k]]
        M[k] = np.full([len(v) for v in sh], BIG)
        for j in itertools.product(*[range(len(v)) for v in sh]):
            f = [v[a] for v, a in zip(sh, j, strict=True)]
            if (k == "yu" and j[2] not in U) or (k in ("yd", "ye") and j[2] not in D) or (k == "ye" and j[0] in D) or c.reduce(lat, sum(c.m.x[a] for a in f)) != w:
                continue
            v, p = q.entry(f, b, tries=4, secs=1)
            if v is None:
                lost[k, p.split()[0]] += 1
            else:
                M[k][j] = v
    v = np.exp(y[:len(on)])
    ho, lep = [j for j in range(6) if j not in U], [j for j in range(9) if j not in D]
    print(i, len(on), "on", f"values {v.min():.0e} to {v.max():.2f} | entries without a product found", dict(lost) or "none", "| stopped", q.open, "| products over 10 values, selection rules only", q.long, round(time.time() - T0), "s")
    for k, X in {"Higgs block": M["L"][np.ix_(U, D)], "odd L": M["L"][np.ix_(ho, lep)] if ho else np.zeros((0, 1))} .items() if "L" in M else []:
        print("  ", k, [gev(x) for x in match(X)])
    for k in M:
        if k in "Qde8W":
            print("  ", k, [gev(x) for x in match(M[k])])
    if all(k in M for k in ("L", "Q", "d", "e", "yu", "yd", "ye")):
        r = c.Orders.__new__(c.Orders).one({k: np.where(v < BIG, 5 * v, c.BIG) for k, v in M.items()}, U, D)                  # in fifths of a power of ten
        print("   light couplings, coefficients one", {k: [None if x is None else f"{10**(-x / 5):.0e}" for x in v] for k, v in r.items()})


def tie(which, n="6"):
    """the identity in sizes:  Higgs x other even pairs x odd pairs x e pairs x lepton couplings  =  d pairs x Q pair x down couplings x octet^3,  up to neutral products
    WHICH = P1, P2 or a place of whole.json with N zeros (random starts); decimal logarithms of the largest products, coefficients one, charges only"""
    if which in ("P1", "P2"):
        z = j37()[which]
        on, U, D = [c.at[x] for x in z["names"]], pos("H", EVEN_H), pos("L", EVEN_L)
        Y = [np.array(z["log values"], float)[:, 0]]
    else:
        w = json.loads((OUT / "whole.json").read_text())[which]
        on, U, D = [c.at[x] for x in w["names"]], w["hu"], w["hd"]
        Y = c.Point([c.back[j] for j in on]).solve(int(n), 4, 1e-3)[0]
    lat, q = c.m.lattice(c.ct.neu[on]), Charges(on)
    w, ho, lep = c.reduce(lat, c.m.t), [j for j in range(6) if j not in U], [j for j in range(9) if j not in D]
    T, out = c.T, []
    for y in Y:
        b, memo = np.maximum(-np.log10(2.5 * np.exp(y[:len(on)])), 0), {}
        def cost(*f):
            r = c.m.t - sum(c.m.x[j] for j in f)
            if c.reduce(lat, r) != c.reduce(lat, 0 * r):
                return BIG
            k = tuple(r.tolist())
            if k not in memo:
                memo[k] = largest(q, f, b, 1.)
            return memo[k]
        mat = lambda A, C, *x: np.array([[min([cost(i, j, *z) for z in x] or [cost(i, j)]) for j in C] for i in A])
        full = lambda M: M[lsa(M)].sum()
        Hd = [(T["L"][d],) for d in D]
        E = match(mat([T["H"][u] for u in U], [T["L"][d] for d in D]))
        down = np.block([[mat(T["Q"], T["d"], *Hd), mat(T["Q"], T["Qb"])], [mat(T["db"], T["d"]), np.full((8, 1), BIG)]])
        nl = len(lep)
        lept = np.block([[mat([T["L"][i] for i in lep], T["e"], *Hd), mat([T["L"][i] for i in lep], [T["H"][i] for i in ho])], [mat(T["eb"], T["e"]), np.full((2, nl - 3), BIG)]]) if ho else np.block([[mat([T["L"][i] for i in lep], T["e"], *Hd)], [mat(T["eb"], T["e"])]])
        o, dn, le = cost(*2 * T["T1,1,0,0"]), full(down), full(lept) + sum(E[:-1])
        d = match(down[4:, :11])
        out.append((-E[-1], -dn - 3 * o + le))
        print(which, "| Higgs", gev(E[-1]), "| lightest d pair", gev(d[-1]), "| octet", gev(o), f"| logarithms: Higgs {-E[-1]:.1f}, down {-dn:.1f}, 3 octets {-3 * o:.1f}, leptons and other pairs {-le:.1f} | identity without neutral products: Higgs {-dn - 3 * o + le:.1f}", flush=True)
    if len(out) > 3:
        x = np.array(out)
        print("   correlation", round(float(np.corrcoef(x.T)[0, 1]), 2), "| Higgs minus identity", x[:, 0].round(1).tolist(), "-", x[:, 1].round(1).tolist())


def control(i, top="9"):
    """Higgs block of set I by direct listing with the full rules, to TOP values, against the integer programme"""
    w, T0 = json.loads((OUT / "whole.json").read_text())[i], time.time()
    q, same = Charges([c.at[x] for x in w["names"]]), 0
    R, P = np.full((len(w["hu"]), len(w["hd"])), BIG), np.full((len(w["hu"]), len(w["hd"])), BIG)
    for a, u in enumerate(w["hu"]):
        for b, d in enumerate(w["hd"]):
            f = [c.T["H"][u], c.T["L"][d]]
            R[a, b] = next((k for k in range(int(top) + 1) if len(q.g.rows(f, k))), BIG)
            v = q.least(c.m.t - c.m.x[f[0]] - c.m.x[f[1]])
            P[a, b] = v if isinstance(v, int) else BIG
            same += R[a, b] == (P[a, b] if P[a, b] <= int(top) else BIG)
    print(i, "listing", R.tolist(), "| programme", P.tolist(), "| agree", same, "of", R.size, round(time.time() - T0), "s")


def closing(secs="50"):
    """closing pass (criterion: reports/core-lighthiggs-criterion.md) on the sets of pass.pkl (`passing supports 99`) without a one-term equation, resumable -> OUT/closing.json
    Cost of the top = values of the direct coupling Q u H + excess of keeping that H light + excess of keeping that Q light, none negative; so a top at 0 or 1 value uses one of the couplings
    of 0 or 1 value, which are listed without a programme, and only the Higgs block and the masses of Q have to be computed."""
    f, T0, H, L, T, x = OUT / "closing.json", time.time(), c.T["H"], c.T["L"], c.T, c.m.x
    done, zero = json.loads(f.read_text()) if f.exists() else {}, hnf(c.m.mods)
    short = [(a, b, h, i) for a in T["Q"] for b in T["u"] for h in H for i in [None, *range(len(c.nm))] if inside(zero, c.m.t - x[a] - x[b] - x[h] - (0 if i is None else x[c.ct.neu[i]]))]
    S = [p for p, z in zip(pickle.loads((OUT / "pass.pkl").read_bytes()), json.loads((OUT / "every.json").read_text()), strict=True) if z[2] is None]
    C = [(k, on, U, D) for k, (on, (_, _, _, U, D)) in enumerate(S) if any((i is None or i in on) and H.index(h) in U for _, _, h, i in short)]
    print("direct top couplings of 0 or 1 value:", [(c.m.c.name[a], c.m.c.name[b], c.m.c.name[h], "" if i is None else c.nm[i]) for a, b, h, i in short], "| sets", len(S), "| with one", len(C))
    for k, on, U, D in C:
        if str(k) in done:
            continue
        if time.time() - T0 > float(secs):
            break
        q, lat, memo, stop = Charges(on), c.m.lattice(c.ct.neu[on]), {}, [0]
        w = c.reduce(lat, c.m.t)
        def cost(*g):
            v = sum(x[j] for j in g)
            if c.reduce(lat, v) != w:
                return BIG
            r = c.m.t - v
            t = tuple(r.tolist())
            if t not in memo:
                z = q.least(r, secs=1.)
                stop[0] += isinstance(z, str) and z != "none"
                memo[t] = BIG if z == "none" else float(z.replace(",", "").split()[3]) if isinstance(z, str) else z
            return memo[t]
        E = np.array([[cost(H[u], L[d]) for d in D] for u in U])
        less = [(lambda m: m[lsa(m)].sum())(np.delete(E, a, 0)) for a in range(len(U))]                    # Hu = u: the others must pair up
        less = [z - min(less) if z < BIG else BIG for z in less]
        q4 = [cost(T["Qb"][0], a) for a in T["Q"]]
        way = []
        for a, _, h, i in short:
            if H.index(h) in U and (i is None or i in on):
                eh, eq = less[list(U).index(H.index(h))], min(z for a2, z in zip(T["Q"], q4, strict=True) if a2 != a) - min(q4)
                way.append([c.m.c.name[h], int(i is not None), None if eh >= BIG else float(eh), None if eq >= BIG / 2 else float(eq)])
        X = min([sum(z[1:]) for z in way if None not in z] or [BIG])
        done[str(k)] = [[c.nm[i] for i in on], match(E), None if X >= BIG else float(X), stop[0], list(map(int, U)), list(map(int, D)), way]
    f.write_text(json.dumps(done))
    band = lambda h: "no product" if h is None else "25 or more" if h >= 25 else "11 to 24" if h >= 11 else "under 11"
    n = Counter(("top 0 or 1" if z[2] is not None and z[2] <= 1 else "top 2 or more", band(z[1][-1])) for z in done.values())
    print(len(done), "of", len(C), "| {(top, values in the Higgs mass): sets}", sorted(n.items(), key=str), "| sets with an entry stopped by the clock (least bound used)", sum(z[3] > 0 for z in done.values()), round(time.time() - T0), "s")


def third(secs="50"):
    """criterion 3 for the sets of closing.json that pass 1 and 2: zeros of D and F (exact, four fields), then every extra pair, octet and triplet at up to four of them, the least spread values first:
    largest size that the charges allow, coefficients one, so a failure is a failure; resumable -> OUT/third.json, zeros in OUT/best<k>.pkl"""
    f, T0, T = OUT / "third.json", time.time(), c.T
    done, Z = json.loads(f.read_text()) if f.exists() else {}, json.loads((OUT / "closing.json").read_text())
    todo = [k for k, z in Z.items() if z[2] is not None and z[2] <= 1 and (z[1][-1] is None or z[1][-1] >= 25)]
    for k in todo:
        if k in done:
            continue
        if time.time() - T0 > float(secs):
            break
        f.write_text(json.dumps(done))
        z = Z[k]
        on, U, D = [c.at[n] for n in z[0]], z[4], z[5]
        for starts in (30, 15, 8, 4, 2, 1):                                  # a start on which numpy fails ends the run: fewer starts (same seed)
            try:
                s, st = c.Point([c.back[j] for j in on]).solve(starts, 2, 1e-5)
                break
            except np.linalg.LinAlgError:
                s, st = [], [(np.inf, 0.)]
        r = {"Higgs values": z[1][-1], "top values": z[2], "zeros": [len(s), len(st)], "least cost": float(f"{min(st)[0]:.0e}"), "tried": []}
        lat, q = c.m.lattice(c.ct.neu[on]), Charges(on)
        w, ho, lep = c.reduce(lat, c.m.t), [j for j in range(6) if j not in U], [j for j in range(9) if j not in D]
        for y in sorted(s, key=lambda y: np.ptp(y[:len(on)]))[:4]:
            b, memo = np.maximum(-np.log10(2.5 * np.exp(y[:len(on)])), 0), {}
            def cost(i, j):
                v = c.m.x[i] + c.m.x[j]
                t = tuple(v.tolist())
                if t not in memo:
                    memo[t] = largest(q, (i, j), b, 1.) if c.reduce(lat, v) == w else BIG
                return memo[t]
            mat = lambda A, C: match(np.array([[cost(i, j) for j in C] for i in A])) if len(A) else []
            X, h = {}, mat([T["H"][u] for u in U], [T["L"][d] for d in D])
            X["Higgs block"] = h[:-1]
            for n, A, C in (("odd L", [T["H"][i] for i in ho], [T["L"][i] for i in lep]), ("Q", T["Qb"], T["Q"]), ("e", T["eb"], T["e"]), ("8", *[T["T1,1,0,0"]] * 2), ("W", *[T["T0,0,2,0"]] * 2), ("d", T["db"], T["d"])):
                X[n] = mat(A, C)
            bad_ = [n for n, v in X.items() if any(x is None or x > np.log10(c.MS / 2.5 / 1e12) for x in v)]
            r["tried"].append({"Higgs": gev(h[-1]), "lightest": {n: gev(None if None in v else max(v)) for n, v in X.items() if v}, "fail": bad_})
            if not bad_:
                (OUT / f"best{k}.pkl").write_bytes(pickle.dumps((on, U, D, y, y)))
                break
        done[k] = r
    f.write_text(json.dumps(done))
    print(len(done), "of", len(todo), "| with zeros", sum(r["zeros"][0] > 0 for r in done.values()), "| pass 3", [k for k, r in done.items() if r["tried"] and not r["tried"][-1]["fail"]], "| failing kinds at the last zero tried", Counter(n for r in done.values() if r["tried"] for n in r["tried"][-1]["fail"]), round(time.time() - T0), "s")
    for k, r in done.items():
        print("  ", k, r["Higgs values"], r["top values"], "zeros", r["zeros"], r["least cost"], r["tried"][-1] if r["tried"] else "")


def restore(*I):
    """best<i>.pkl of the first pass, from data/core_lighthiggs.json"""
    Z = json.loads((c.HERE / "core_lighthiggs.json").read_text())["sets"]
    for i in I:
        if i == "P1":                                                      # control of induced(): the 37 values solved to eight fields
            z, on = j37()["P1"], [c.at[x] for x in names("37")]
            y = np.array(z["log values"], float)[:37].T.ravel()
            (OUT / "bestP1.pkl").write_bytes(pickle.dumps((on, pos("H", EVEN_H), pos("L", EVEN_L), y, y)))
            continue
        z = Z[i]
        y = [np.array(z["zeros, log values and phases"][k]).T.ravel() for k in ("lightest Higgs", "middle")]
        on = [c.at[x] for x in z["names"]]
        r = np.abs(c.Point([c.back[j] for j in on]).every(y[1])[0]).max()
        (OUT / f"best{i}.pkl").write_bytes(pickle.dumps((on, pos("H", z["Hu type"]), pos("L", z["Hd type"]), *y)))
        print(i, len(on), f"largest residual of D and F {r:.0e}")


def induced(i, which="0", least="4"):
    """small values that fields switched off get: push (products of LEAST or more values in F of the partner, taken as not cancelled) divided by the mass with that partner, both at their largest size;
    then the Higgs block and the direct top coupling with those values added.  zero WHICH of best<i>.pkl; sizes only, one step, no iteration"""
    on, U, D, *y = pickle.loads((OUT / f"best{i}.pkl").read_bytes())
    y, T0, lat, q = y[int(which)], time.time(), c.m.lattice(c.ct.neu[on]), Charges(on)
    b, w, z0 = np.maximum(-np.log10(2.5 * np.exp(y[:len(on)])), 0), c.reduce(lat, c.m.t), c.reduce(lat, 0 * c.m.t)
    x = [c.m.x[j] for j in c.ct.neu]
    V = [k for k in range(len(x)) if k not in on and c.reduce(lat, x[k]) == z0]                                     # fields that no unbroken symmetry protects
    def low(r, least=0, secs=.3):
        r = r.astype(float)
        z = milp(np.r_[b + 1e-4, np.zeros(q.L.k)], constraints=[LinearConstraint(q.L.a, r, r), LinearConstraint(np.r_[np.ones(q.n), np.zeros(q.L.k)], least, np.inf)], integrality=np.ones(q.n + q.L.k),
                 bounds=Bounds(np.r_[np.zeros(q.n), np.full(q.L.k, -1e4)], np.r_[np.full(q.n, 80), np.full(q.L.k, 1e4)]), options={"time_limit": secs, "mip_rel_gap": .02})
        return BIG if z.status == 2 else max(z.mip_dual_bound or 0., 0.)
    if w != z0:
        print(i, "W is charged: no push on these fields")
        return
    M = np.full((len(V), len(V)), BIG)
    for a in range(len(V)):
        for e in range(a + 1):
            M[a, e] = M[e, a] = low(c.m.t - x[V[a]] - x[V[e]])
    push = [low(c.m.t - x[k], int(least)) for k in V]
    r, s = lsa(M)
    new = {V[a]: max(push[e] - M[a, e], 0.) for a, e in zip(r, s, strict=True) if M[a, e] < BIG and push[e] < BIG}
    loose = [c.nm[V[a]] for a, e in zip(r, s, strict=True) if M[a, e] >= BIG]
    size = {c.nm[k]: 10**-v / 2.5 for k, v in new.items()}
    print(i, len(on), "on | off and unprotected", len(V), "| no mass with any partner", loose or "none", f"| induced values over 1e-3: {({k: float(f'{v:.0e}') for k, v in size.items() if v > 1e-3})}", f"| {sum(v <= 1e-3 for v in size.values())} smaller", round(time.time() - T0), "s", flush=True)
    on2 = [*on, *new]
    q2, b2 = Charges(on2), np.r_[b, list(new.values())]
    H, L = [c.T["H"][u] for u in U], [c.T["L"][d] for d in D]
    old, now, prod = [np.array([[largest(qq, (u, d), bb, 1.) for d in L] for u in H]) for qq, bb in ((q, b), (q2, b2))] + [None]
    g, h = lsa(now)
    print("   Higgs block before", [gev(v) for v in match(old)], "| with the induced values", [gev(v) for v in match(now)], round(time.time() - T0), "s")
    q2.most = 6
    for a, d in zip(g, h, strict=True):
        v, prod = q2.entry((H[a], L[d]), b2, tries=2, secs=2)
        print("      ", c.m.c.name[H[a]], c.m.c.name[L[d]], gev(v), " ".join(c.nm[on2[k]] + ("*" if k >= len(on) else "") for k in prod) if v is not None else prod)
    return


def store():
    W, o = json.loads((OUT / "whole.json").read_text()), {}
    for i, w in W.items():
        w["Hu type"], w["Hd type"] = [c.m.c.name[c.T["H"][u]] for u in w.pop("hu")], [c.m.c.name[c.T["L"][d]] for d in w.pop("hd")]
        f = OUT / f"best{i}.pkl"
        if f.exists():
            y, n = pickle.loads(f.read_bytes())[3:], len(w["names"])
            w["zeros, log values and phases"] = {k: [[round(float(a), 12), round(float(b), 12)] for a, b in zip(v[:n], v[n:], strict=True)] for k, v in zip(("lightest Higgs", "middle"), y, strict=True)}
        o[i] = w
    (c.HERE / "core_lighthiggs.json").write_text(json.dumps({"what": "24 supports of M1 (551D40AD725A) without a one-term equation to seven fields, Higgs beyond five values and at most three extra pairs beyond five; orders = least number of values, by charges", "sets": o}, indent=None) + "\n")


def store2():
    Z, R, o = json.loads((OUT / "closing.json").read_text()), json.loads((OUT / "third.json").read_text()), {}
    for k, z in Z.items():
        o[k] = {"on": " ".join(z[0]), "Higgs block": z[1], "top": z[2]}
        f = OUT / f"best{k}.pkl"
        if k in R:
            o[k] |= R[k]
            if f.exists():
                y, n = pickle.loads(f.read_bytes())[3], len(z[0])
                o[k]["zero, log values and phases"] = [[round(float(a), 12), round(float(b), 12)] for a, b in zip(y[:n], y[n:], strict=True)]
    (c.HERE / "core_lighthiggs_closing.json").write_text(json.dumps({"what": "the 514 stored supports of M1 without a one-term equation to seven fields (R12904): least number of values by charges in the pairs of the Higgs block (the last is the Higgs, null = no product) and in the top; criterion 3 for the 30 that pass 1 and 2", "sets": o}) + "\n")


if __name__ == "__main__":
    c.load()
    globals()[sys.argv[1]](*sys.argv[2:])

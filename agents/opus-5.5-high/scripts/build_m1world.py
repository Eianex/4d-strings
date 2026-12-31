# ruff: noqa: B007, B023, E501, E701, E702, E731, E741
"""build-m1world: the two best points of M1 with SU(3) whole (parity 79) taken to the end (report build-m1world.md).

which : what a factor of ten in each mass does to the four 1/alpha asked, and the fewest masses that close the spread
longer 27|25 d|L : products of nine values or more, by whole-number programme (needs build_longweak.py of branch build-phase3 on the path); run before which and light
light : one tuned number makes one Higgs pair light: which pair, top, bottom and V_tb at the twelve points
bottom : by charges, which down-type Higgs gives a bottom to the doublet of the top, in the nine parities
way, reach : is there a set with that Higgs (whole-number programme), and exact zeros with the condition built in (random starts)
Needs the WORK files of build_m1su3.py (terms 6, exact, walk 79 with seeds 0 and 1000, zeros).  Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python agents/opus-5.5-high/scripts/build_m1world.py COMMAND
"""
import itertools
import sys
from collections import Counter

import build_m1su3 as M
import numpy as np

POINTS = {"27": ("walk.79.1000", 0), "25": ("walk.79.0", 0)}


class Point:
    def __init__(s, nm):
        s.cm, s.l = M.tools(); s.nm = nm; f, k = POINTS[nm]; s.d, s.x = M.alive(s.cm), s.cm.get("exact.pkl"); s.on, s.v, *_ = s.cm.get(f + ".pkl")[k]
        s.after = s.cm.get(f"after.{f}.{k}.pkl")
        for b in "dL":
            if (s.cm.WORK / f"longer.{nm}.{b}.pkl").exists(): s.after[b] = s.after[b] + s.cm.get(f"longer.{nm}.{b}.pkl")
        s.w = M.Walk(s.l, s.d | {"blocks": s.after}, s.x, 79); s.n = s.d["names"]; s.c = s.l.c
        s.ask, _, s.y = M.at_point(s.w, s.v); w = s.w
        s.phi = dict(zip(w.ev, w_c(w, s.v), strict=True)); s.X = {k: 4 * abs(p) * np.sqrt(np.pi / s.y) for k, p in s.phi.items()}
        s.Ms = 5.27e17 * np.sqrt(4 * np.pi / s.y)

    def pairs(s):
        """[block, ln(M/m), fields, values] of the assignment that rules"""
        from scipy.optimize import linear_sum_assignment
        out = []
        for b in ("X", "Q", "8", "W", "e", "d", "L"):
            U, V = (s.l.T["X"], s.l.T["Y"]) if b == "X" else [s.l.T[t] for t in __import__("core_m62").B[b]]; best = {}
            for f, r in s.after[b]:
                z = -sum(np.log(s.X[k]) for k in r)
                if f not in best or z < best[f][0]: best[f] = (z, r)
            A = np.array([[best.get((a, q), (60.,))[0] for q in V] for a in U]); i, j = linear_sum_assignment(A); g = [(b, A[p, q], (U[p], V[q]), best.get((U[p], V[q]), (0, ()))[1]) for p, q in zip(i, j, strict=True)]
            if b == "L": g.remove(max(g, key=lambda t: t[1]))
            out += g
        return out


def w_c(w, v): return v[:w.n] + 1j * v[w.n:]


def effect(b):
    """change of what (hypercharge, weak, colour, brake) ask when one mass of block b goes UP by ten"""
    t = np.log(10) / 2 / np.pi
    return np.r_[0, 0, 0, 2 * t] if b == "X" else np.r_[np.array(M.Sizes.B3[b]) * t, 0]


def which():
    from scipy.optimize import linprog
    for nm in POINTS:
        p = Point(nm); g = p.pairs(); print(nm, "fields: asked", np.round(p.ask, 1), "spread", round(np.ptp(p.ask), 1), "| M", f"{p.Ms:.1e}")
        for b, z, f, r in sorted(g, key=lambda t: -t[1]):
            print(f"  {b} {p.c.name[f[0]]} {p.c.name[f[1]]}  mass {p.Ms * np.exp(-z):.0e}  values", len(r), " ".join(p.n[k] for k in r), "| per factor ten", np.round(effect(b), 2))
        # fewest masses within a factor F that bring the spread under 1 and under 0.1
        for goal, F in itertools.product((1., .1), (3., 10., 30.)):
            for n in (1, 2, 3, 4):
                best = None
                for c in itertools.combinations_with_replacement(("X", "Q", "8", "W", "e", "d", "L"), n):
                    if any(c.count(b) > len([1 for q in g if q[0] == b]) for b in c): continue
                    E = np.array([effect(b) for b in c]).T; u = np.log10(F)
                    o = linprog(np.r_[np.zeros(n), -1, 1], A_ub=np.r_[np.c_[E, np.zeros(4), -np.ones(4)], np.c_[-E, np.ones(4), np.zeros(4)]], b_ub=np.r_[-p.ask, p.ask], bounds=[(-u, u)] * n + [(None, None)] * 2)
                    if best is None or o.fun < best[0] - 1e-9: best = (o.fun, c, np.round(10**o.x[:n], 2))
                if best[0] <= goal: print("   spread under", goal, "with every factor under", F, ":", n, "masses", best[1], best[2], "spread", round(best[0], 2)); break
            else: print("   spread under", goal, "with every factor under", F, ": not with four masses; best", round(best[0], 2), best[1], best[2])


def longer(nm="27", block="d", low=9, top=30, secs=80):
    """products of LOW values or more for the pairs of BLOCK (whole-number programme of build_longweak.Rule with the two charged fields put in once each): the largest product of values for every pair; -> WORK/longer.<nm>.<block>.pkl"""
    import os
    import time
    from pathlib import Path

    import build_longweak as lw
    from e62f_set_rules import Content
    from scipy.optimize import Bounds, LinearConstraint, milp
    p = Point(nm); c = Content(str(Path(os.environ["CORE_TMP"]) / "M1.pkl"), 0); t0 = time.time(); neu = np.array(p.l.neu); on = sorted(p.on); out = {}
    U, V = [p.l.T[t] for t in __import__("core_m62").B[block]]; lg = np.log([p.X[k] for k in on])
    for a, b in itertools.product(U, V):
        if time.time() - t0 > float(secs): print("not all looked at"); break
        F = [*neu[on], a] + ([b] if a != b else []); R = lw.Rule(c, np.array(F)); n = len(on); lo, hi = R.lo.copy(), R.hi.copy(); lo[n:R.k] = hi[n:R.k] = 2 if a == b else 1; cost = np.r_[-lg, np.zeros(R.k - n + R.e)]; cut = []
        for _ in range(6):
            z = milp(cost, integrality=np.ones(R.k + R.e), bounds=Bounds(lo, hi), constraints=[LinearConstraint(R.A, R.b, R.b), LinearConstraint(R.G, 0, np.inf), LinearConstraint(np.r_[np.ones(n), np.zeros(len(lo) - n)][None], int(low), int(top)), *cut], options={"time_limit": 10})
            if z.x is None: break
            m = np.round(z.x[:n]).astype(int); r = tuple(on[k] for k, q in enumerate(m) for _ in range(q))
            if c.allowed([a, b, *(int(neu[k]) for k in r)]): out[a, b] = [((a, b), r)]; break
            w = np.ones(len(lo)); w[n:] = 0; w[np.flatnonzero(m)] = 0; cut.append(LinearConstraint(w[None], 1, np.inf))
    print(nm, block, "pairs of fields", len(U) * len(V), "with a product", len(out), "| shortest lengths", sorted(len(v[0][1]) for v in out.values())[:12], round(time.time() - t0), "s")
    for a in U: print("  ", p.c.name[a], {p.c.name[b]: (len(out[a, b][0][1]), f"{p.Ms * np.exp(sum(np.log(p.X[k]) for k in out[a, b][0][1])):.0e}") for b in V if (a, b) in out})
    p.cm.keep(f"longer.{nm}.{block}.pkl", [t for v in out.values() for t in v])


def matrix(p, b, U, V, X, rng, blocks):
    A = np.zeros((len(U), len(V)))
    for f, r in blocks[b]:
        if f[0] in U and f[1] in V: A[U.index(f[0]), V.index(f[1])] += np.prod([X[k] for k in r]) * rng.uniform(.5, 1.5) * rng.choice([-1, 1])
    return A


def light(draws=5):
    """at each of the twelve points: every way of making ONE Higgs pair light by tuning one entry of its mass matrix (to a value not above twice the drawn one); then the light Q, u, d, the Yukawas of that pair (coefficients: 1 for direct ones, times 0.5 to 1.5 for the others) and V_tb.  Entries to 6 values (longer ones of `longer` for points 25 and 27)"""
    cm, l = M.tools(); d, x = M.alive(cm), cm.get("exact.pkl"); ph = l.c.d["chars"]; T = l.T; name = l.c.name
    for fn in sorted(cm.WORK.glob("walk.*.pkl")):
        i = int(fn.name.split(".")[1]); w = M.Walk(l, d, x, i); z = ph[i]["phases"]; F = [int(q) for q in ph[i]["field"]]
        for k, (on, v, *_) in enumerate(cm.get(fn.name)):
            s = set(on); y = M.at_point(w, v)[2]; X = dict(zip(w.ev, 4 * abs(w_c(w, v)) * np.sqrt(np.pi / y), strict=True)); af = cm.WORK / f"after.{fn.stem}.{k}.pkl"
            bl = {b: [t for t in q if set(t[1]) <= s] for b, q in d["blocks"].items()}
            if af.exists(): bl |= {b: q for b, q in cm.get(af.name).items() if b in ("Q", "d", "L")}
            for nm, (f, n) in POINTS.items():
                if (f, n) == (fn.stem, k): bl["L"] = bl["L"] + cm.get(f"longer.{nm}.L.pkl"); bl["d"] = bl["d"] + cm.get(f"longer.{nm}.d.pkl")
            HU, HD = [j for j in T["H"] if F[j] == z["Hu"]], [j for j in T["L"] if F[j] == z["Hd"]]; Q, u, dd = [j for j in T["Q"] if F[j] == z["Q"]], [j for j in T["u"] if F[j] == z["u"]], [j for j in T["d"] if F[j] == z["d"]]; Qb, db = [j for j in T["Qb"] if (F[j] + z["Q"]) % 2 == 0], [j for j in T["db"] if (F[j] + z["d"]) % 2 == 0]
            best = {}
            for q in range(int(draws)):
                rng = np.random.default_rng(q); A = matrix(None, "L", HU, HD, X, rng, bl); C = {}
                for b, H in (("yu", HU), ("yd", HD)):
                    R3 = u if b == "yu" else dd; Y = np.zeros((len(Q), len(R3), len(H)))
                    for f, r in bl[b]:
                        if f[0] in Q and f[1] in R3 and f[2] in H: Y[Q.index(f[0]), R3.index(f[1]), H.index(f[2])] += np.prod([X[t] for t in r]) * (rng.uniform(.5, 1.5) * rng.choice([-1, 1]) if r else 1)
                    C[b] = Y
                def null(A): return np.linalg.svd(A)[2][A.shape[0]:]
                lQ = null(matrix(None, "Q", Qb, Q, X, rng, bl)) if Qb else np.eye(len(Q)); ld = null(matrix(None, "d", db, dd, X, rng, bl)) if db else np.eye(len(dd))
                for a, b in itertools.product(range(len(HU)), range(len(HD))):
                    if not A[a, b]: continue
                    B = np.delete(np.delete(A, a, 0), b, 1); m = np.linalg.svd(B, compute_uv=False)
                    if not len(m) or m[-1] < 1e-12: continue                  # another pair would be light too
                    # tuned entry: A' = A with A[a, b] such that det = 0; null vectors
                    hu = np.zeros(len(HU)); hu[a] = 1; o = [t for t in range(len(HU)) if t != a]; o2 = [t for t in range(len(HD)) if t != b]; hu[o] = -np.linalg.solve(B.T, A[a, o2]); hd = np.zeros(len(HD)); hd[b] = 1; hd[o2] = -np.linalg.solve(B, A[o, b])
                    if abs(A[a, o2] @ hd[o2]) > 2 * abs(A[a, b]): continue            # the tuned entry would have to be larger than its products allow
                    hu, hd = hu / np.linalg.norm(hu), hd / np.linalg.norm(hd)
                    yu, yd = lQ @ (C["yu"] @ hu), lQ @ (C["yd"] @ hd) @ ld.T; uu, su, _ = np.linalg.svd(yu); ud, sd, _ = np.linalg.svd(yd)
                    best.setdefault((name[HU[int(np.argmax(abs(hu)))]], name[HD[int(np.argmax(abs(hd)))]]), []).append((su[0], sd[0], abs(uu[:, 0] @ ud[:, 0]), m[-1]))
            print("parity", i, len(on), "on | light pair: top, bottom / g, |V_tb|, lightest other Higgs pair / M (medians)", {f"{a}-{b}": tuple(float(f"{t:.1e}") for t in np.median(np.array(q)[:, :4], 0)) for (a, b), q in best.items()}, flush=True)


def bottom(most=5):
    """by charges, for the nine parities, all even fields allowed: with the up-type doublet 51.0 (the only one with a direct top, 34.0 98.0 51.0) and each down-type Higgs h: products of least values for the down quarks with the doublet of the top (Q 34.0) and with the other two; and the values of the mass 51.0 h"""
    cm, l = M.tools(); d = M.alive(cm); T, N, ph = l.T, l.c.name, l.c.d["chars"]; n = d["names"]
    for i in (2, 3, 12, 72, 76, 77, 78, 79, 92):
        z, F = ph[i]["phases"], [int(q) for q in ph[i]["field"]]; even = {k for k, j in enumerate(l.neu) if F[j] == 0}; jt = {N[j]: j for t in ("Q", "u", "H") for j in T[t]}
        ok = F[jt["34.0"]] == z["Q"] and F[jt["98.0"]] == z["u"] and F[jt["51.0"]] == z["Hu"]; print("parity", i, "phases", z, "direct top allowed" if ok else "NO direct top")
        if not ok: continue
        for h in T["L"]:
            if F[h] != z["Hd"]: continue
            out = {}
            for f, r in d["blocks"]["yd"]:
                if h == f[2] and F[f[0]] == z["Q"] and F[f[1]] == z["d"] and set(r) <= even and len(r) <= int(most):
                    a = out.setdefault((N[f[0]], N[f[1]]), []); a.append(r)
            mm = Counter(len(r) for f, r in d["blocks"]["L"] if f == (jt["51.0"], h) and set(r) <= even)
            print("   h", N[h], "| mass 51.0 h, products by values", dict(sorted(mm.items())), "|", {f"{a} {b}": (min(map(len, r)), [" ".join(n[k] for k in q) for q in r if len(q) == min(map(len, r))][:3]) for (a, b), r in sorted(out.items(), key=lambda t: min(map(len, t[1])))[:7]})


WAYS = ((79, "53.0"), (3, "15.0"), (3, "53.0"), (12, "15.0"), (2, "39.0"), (76, "82.0"), (72, "82.0"), (78, "15.0"), (78, "53.0"), (92, "15.0"), (77, "39.1"))


def way(first=0, last=99, secs=25, blocks="XL", low=1, most=3):
    """is there, by charges, a set of fields where the light pair is 51.0 with a Higgs h that gives the bottom to the doublet of the top?  Asked: D = 0 with only our forces and SU(3), no F equation with one product to four fields, the pairs of BLOCKS with a mass at six values or fewer (one Higgs pair free),
    no product of up to six values between 51.0 and the other down-type Higgs, and one product 34.0 d h with LOW to MOST values.  Programme core_m62.Set without its rule 'one component of a doublet' (the stored points break it) and values from X = 0.001.  First a control: the stored 27 fields without the two conditions"""
    import time
    cm, l = M.tools(); full, N, B = M.alive(cm), l.c.name, dict(cm.B); at = {N[j]: j for t in ("Q", "H", "L") for j in l.T[t]}; pt = set(cm.get("walk.79.1000.pkl")[0][0])
    d = full | {"blocks": {b: v for b, v in full["blocks"].items() if b in blocks or b[0] == "y"}}
    for i, h in ((79, None), *WAYS[int(first):int(last)]):
        for b in B:
            if b[0] != "y" and b not in (blocks if h else "X"): del cm.B[b]
        t = time.time(); z, F = l.c.d["chars"][i]["phases"], l.c.d["chars"][i]["field"]; s = cm.Set("M1", i, 4, 6, {}, l=l, d=d, least=.001); ev = set(s.even)
        s.rows = [q for q in s.rows if not (len(q[0]) > 1 and set(q[0].values()) == {1.} and q[1] == -np.inf and q[2] == 1. and max(q[0]) < s.n and len({l.c.comp[l.neu[s.even[a]]][0] for a in q[0]}) == 1)]
        if h:
            for r in {frozenset(r) for f, r in full["blocks"]["L"] if f[0] == at["51.0"] and f[1] != at[h] and F[f[1]] == z["Hd"] and set(r) <= ev}: s.rows.append(({s.at[k]: 1. for k in r}, -np.inf, len(r) - 1.))
            g = {frozenset(r) for f, r in full["blocks"]["yd"] if f[0] == at["34.0"] and f[2] == at[h] and F[f[1]] == z["d"] and set(r) <= ev and int(low) <= len(r) <= int(most)}; s.rows.append(({s.y(p): 1. for p in g}, 1., np.inf))
        else: s.rows += [({s.at[k]: 1.}, float(k in pt), float(k in pt)) for k in s.even]
        r = s.solve(float(secs)); cm.B.clear(); cm.B.update(B)
        print("parity", i, "h", h or "control", "|", s.status, "|", (len(r[0]), " ".join(full["names"][k] for k in r[0]), {b: "".join(str(int(x)) if x < 1e3 else "-" for x in v) for b, v in M.cost(l, full, r[0]).items()}) if r else "", round(time.time() - t), "s", flush=True)


def reach(i=2, h="39.0", secs=45, most=3, small=3e-3):
    """exact D = F = 0 (to four fields) from random starts with the condition of `way` built in: a random set of even fields as large as possible without any product (to six values) between 51.0 and another down-type Higgs, and with a product 34.0 d h of at most MOST values; fields under SMALL switched off and solved again.  How many leave only our forces and SU(3), and which pairs lack a mass"""
    import time
    cm, l = M.tools(); d, x, N, i = M.alive(cm), cm.get("exact.pkl"), l.c.name, int(i); w = M.Walk(l, d, x, i); at = {N[j]: j for t in ("Q", "H", "L") for j in l.T[t]}; z, F = l.c.d["chars"][i]["phases"], l.c.d["chars"][i]["field"]; ev = set(w.ev)
    kill = {frozenset(r) for f, r in d["blocks"]["L"] if f[0] == at["51.0"] and f[1] != at[h] and F[f[1]] == z["Hd"] and set(r) <= ev}; kill = [k for k in kill if not any(q < k for q in kill)]
    good = sorted({tuple(sorted(set(r))) for f, r in d["blocks"]["yd"] if f[0] == at["34.0"] and f[2] == at[h] and F[f[1]] == z["d"] and set(r) <= ev and 0 < len(r) <= int(most)}); good = [g for g in good if not any(k <= set(g) for k in kill)]
    st, t0, n, out = Counter(), time.time(), 0, []; print("parity", i, "h", h, "| products to keep off", len(kill), "| products for the bottom", len(good))
    while time.time() - t0 < float(secs) and good:
        rng = np.random.default_rng(n); n += 1; on = set(good[rng.integers(len(good))])
        for k in rng.permutation(w.ev):
            if not any(int(k) in q and q <= on | {int(k)} for q in kill): on.add(int(k))
        a = np.isin(w.ev, list(on)); v = (rng.normal(size=(2, w.n)) * rng.choice([.05, .1]) * (a & (rng.random(w.n) < rng.uniform(.4, .9)))).ravel()
        try: v, r = w.polish(v, a)
        except np.linalg.LinAlgError: continue
        for _ in range(8):
            q = abs(w_c(w, v)); tiny = (q > 0) & (q < small)
            if not tiny.any(): break
            v, r = w.polish(v, q >= small)
        q = abs(w_c(w, v))
        if r > 1e-9: st["no zero"] += 1; continue
        s = [k for k, b in zip(w.ev, q, strict=True) if b > small]
        if int(np.linalg.matrix_rank(w.z.D[:, q > small], tol=1e-5)) < 12: st["zero, a force left"] += 1; continue
        c = M.cost(l, d, s); miss = " ".join(f"{b}{sum(u > 1e3 for u in q)}" for b, q in c.items() if any(u > 1e3 for u in q)); has = any(set(g) <= set(s) for g in good)
        st[f"only our forces and SU(3); bottom product {'on' if has else 'off'}; pairs without mass: {miss or 'none'}"] += 1; out.append((s, v, miss, has))
    print("   starts", n, dict(st.most_common(14))); cm.keep(f"reach.{i}.{h}.pkl", out)
    for s, v, miss, has in [o for o in out if o[3] and "X" not in o[2]][:3]: print("   ", len(s), "on", " ".join(d["names"][k] for k in s), "| without mass", miss or "none", "| asked", np.round(M.at_point(w, v)[0], 1).tolist())


if __name__ == "__main__": globals()[sys.argv[1]](*sys.argv[2:])

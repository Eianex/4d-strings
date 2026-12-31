# ruff: noqa: E501, E701, E702, E731, E741
"""build-m1p76: M1 with SU(3) whole, parity 76 (or 72), light Higgs 51.0 with 82.0, bottom in the doublet of the top (report build-m1p76.md)

count PARITY SECS STEP ... : whole-number programme (core_m62.Set as in build_m1world.way: D = 0 with only our forces and SU(3), no F equation with one product to four fields), conditions one by one; letters:
   X hidden pairs, L Higgs and lepton pairs but one, d, e, Q, 8 (octet), W (triplet): a mass at K values or fewer (default six);
   m : no product to six values of 51.0 with a down-type Higgs other than 82.0;  n : also none of 82.0 with another up-type one;
   a digit q (not 8) : 51.0 tied to a down-type Higgs other than 82.0 only by products of q values or more, and the other three up-type Higgs paired with the other three down-type ones by products of fewer than q;
   b : a product 34.0 d 82.0 with one to three values, d not 74.0;  h : 74.0 is in the matching of the heavy d
Needs what build_m1world.py needs.
"""
import sys
import time

import build_m1su3 as M
import numpy as np


def programme(cm, l, full, i, ask, K=6, N=4, pt=None):
    B = dict(cm.B); T = {l.c.name[j]: j for t in ("Q", "H", "L", "d", "db") for j in l.T[t]}; blocks = [b for b in ("X", "L", "d", "e", "Q", "8", "W") if b in ask]
    d = full | {"blocks": {b: [t for t in v if len(t[1]) <= K] for b, v in full["blocks"].items() if b in blocks or b[0] == "y"}}
    for b in B:
        if b[0] != "y" and b not in blocks: del cm.B[b]
    try: s = cm.Set("M1", i, N, K, {}, l=l, d=d, least=.001)
    finally: cm.B.clear(); cm.B.update(B)
    z, F, ev = l.c.d["chars"][i]["phases"], l.c.d["chars"][i]["field"], set(s.even)
    s.rows = [q for q in s.rows if not (len(q[0]) > 1 and set(q[0].values()) == {1.} and q[1] == -np.inf and q[2] == 1. and max(q[0]) < s.n and len({l.c.comp[l.neu[s.even[a]]][0] for a in q[0]}) == 1)]
    off = lambda R: [s.rows.append(({s.at[k]: 1. for k in r}, -np.inf, len(r) - 1.)) for r in {frozenset(r) for r in R if set(r) <= ev}]
    if "m" in ask or "n" in ask: off([r for f, r in full["blocks"]["L"] if f[0] == T["51.0"] and f[1] != T["82.0"] and F[f[1]] == z["Hd"]])
    if "n" in ask: off([r for f, r in full["blocks"]["L"] if f[1] == T["82.0"] and f[0] != T["51.0"] and F[f[0]] == z["Hu"]])
    if "b" in ask: g = {frozenset(r) for f, r in full["blocks"]["yd"] if f[0] == T["34.0"] and f[2] == T["82.0"] and F[f[1]] == z["d"] and f[1] != T["74.0"] and set(r) <= ev and len(r) <= 3}; s.rows.append(({s.y(p): 1. for p in g}, 1., np.inf))
    if "h" in ask:
        row, col = {}, {}
        for f, r in full["blocks"]["d"]:
            if F[f[1]] == z["d"] and set(r) <= ev and len(r) <= K: row.setdefault(f, set()).add(frozenset(r))
        for f, ps in row.items(): w = s.var(0, 1, 0); s.rows.append(({w: 1.} | {s.y(p): -1. for p in ps}, -np.inf, 0.)); col.setdefault(f[0], {})[w] = 1.; col.setdefault(f[1], {})[w] = 1.
        for j, q in col.items(): need = 1. if j == T["74.0"] or j in l.T["db"] else 0.; s.rows.append((q, need, 1.))
    if any(q.isdigit() for q in ask.replace("8", "")):                                 # r: 51.0 tied to 128.0 etc. only with q values or more, and the other up-type Higgs paired with fewer
        q0 = int(next(c for c in ask.replace("8", "") if c.isdigit())); off([r for f, r in full["blocks"]["L"] if f[0] == T["51.0"] and f[1] != T["82.0"] and F[f[1]] == z["Hd"] and len(r) < q0]); row, col = {}, {}
        for f, r in full["blocks"]["L"]:
            if F[f[0]] == z["Hu"] and F[f[1]] == z["Hd"] and f[0] != T["51.0"] and f[1] != T["82.0"] and len(r) < q0 and set(r) <= ev: row.setdefault(f, set()).add(frozenset(r))
        for f, ps in row.items(): w = s.var(0, 1, 0); s.rows.append(({w: 1.} | {s.y(p): -1. for p in ps}, -np.inf, 0.)); col.setdefault(f[0], {})[w] = 1.; col.setdefault(f[1], {})[w] = 1.
        ends = [j for j in l.T["H"] if F[j] == z["Hu"] and j != T["51.0"]] + [j for j in l.T["L"] if F[j] == z["Hd"] and j != T["82.0"]]
        for j in ends: s.rows.append((col.get(j, {0: 0.}), 1., 1.))
    if pt is not None: s.rows += [({s.at[k]: 1.}, float(k in pt), float(k in pt)) for k in s.even]
    return s


def twins():
    """pairs of ours whose neutral products are the same list at every order: equal sums of the charges that neutral fields can cancel and of the sector and right-moving labels (all that Content.allowed reads); and the lists compared to six values"""
    cm, l = M.tools(); full = M.alive(cm); c, n = l.c, l.c.name; T = {n[j]: j for t in ("Q", "Qb", "d", "db", "H", "L") for j in l.T[t]}
    lab = lambda f: tuple(int(v) for v in np.r_[c.p[list(f)].sum(0), c.g[list(f)].sum(0) % (6, 3), c.r[list(f)].sum(0), c.pr[list(f)].sum(0)])
    P = {b: {} for b in ("Q", "d", "L")}
    for b in P:
        for f, r in full["blocks"][b]: P[b].setdefault(f, set()).add(r)
    q = (T["49.0"], T["126.0"]); print("Q pair 49.0 126.0:", len(P["Q"][q]), "products to six values")
    for b in ("d", "L"):
        for f in [(x, y) for x in l.T["db" if b == "d" else "H"] for y in l.T[b]]:
            if lab(f) == lab(q) or P[b].get(f, set()) == P["Q"][q]: print("  ", b, n[f[0]], n[f[1]], "| labels equal", lab(f) == lab(q), "| charges equal", lab(f)[:22] == lab(q)[:22], "| lists equal", P[b].get(f, set()) == P["Q"][q])


def count(i=76, secs=25, *steps):
    cm, l = M.tools(); full = M.alive(cm); keep = {}
    for st in steps:
        a, _, K = st.partition(":"); t = time.time(); s = programme(cm, l, full, int(i), a, int(K or 6)); r = s.solve(float(secs)); keep[st] = r and r[0]
        print("parity", i, "asked", st, "|", s.status, "|", f"{len(r[0])} on: " + " ".join(full["names"][k] for k in r[0]) + " " + str({b: "".join(str(int(x)) if x < 1e3 else "-" for x in v) for b, v in M.cost(l, full, r[0]).items()}) if r else "", round(time.time() - t), "s", flush=True)
        if r: cm.keep(f"p76.{i}.{a}.pkl", r[0])


def sets(i=76, ask="XLdeQ86Wbh", many=20, secs=80):
    """MANY different sets of the full programme (each new one leaves out the ones before)"""
    cm, l = M.tools(); full = M.alive(cm); s = programme(cm, l, full, int(i), ask); out, t = [], time.time()
    while len(out) < int(many) and time.time() - t < float(secs):
        r = s.solve(20.)
        if not r: print("no more:", s.status); break
        out.append(r[0]); s.ban(r[0]); print(len(r[0]), " ".join(full["names"][k] for k in r[0]), round(time.time() - t), "s", flush=True)
    cm.keep(f"p76.sets.{i}.pkl", out)


def starts(i=76, first=0, last=400, ask="XLdeQ86Wbh", secs=100, small=3e-3):
    """starts number FIRST to LAST of the exact D = F = 0 to four fields.  Even numbers: only the fields of one set of the programme; odd: the set and as many other even fields as enter without tying 51.0 to 15.0, 103.0 or 128.0 with fewer than six values.  Complete: the fields left on pass the whole programme"""
    from collections import Counter
    cm, l = M.tools(); d, x, N, i = M.alive(cm), cm.get("exact.pkl"), l.c.name, int(i); w = M.Walk(l, d, x, i); S = cm.get(f"p76.sets.{i}.pkl"); z, F = l.c.d["chars"][i]["phases"], l.c.d["chars"][i]["field"]; st, out, t0 = Counter(), [], time.time()
    kill = {frozenset(r) for f, r in d["blocks"]["L"] if N[f[0]] == "51.0" and N[f[1]] != "82.0" and F[f[1]] == z["Hd"] and set(r) <= set(w.ev) and len(r) < 6}; kill = [k for k in kill if not any(q < k for q in kill)]
    for n in range(int(first), int(last)):
        if time.time() - t0 > float(secs): print("stopped at start", n); break
        rng = np.random.default_rng(n); on = set(S[(n // 2) % len(S)]); kind = "set and more" if n % 2 else "set"
        if n % 2:
            for k in rng.permutation(w.ev):
                if not any(int(k) in q and q <= on | {int(k)} for q in kill): on.add(int(k))
        a = np.isin(w.ev, list(on)); v = (rng.normal(size=(2, w.n)) * rng.choice([.05, .1]) * (a & (rng.random(w.n) < (1.1 if not n % 2 else rng.uniform(.5, 1))))).ravel()
        try: v, r = w.polish(v, a)
        except np.linalg.LinAlgError: st[kind, "failed"] += 1; continue
        for _ in range(8):
            q = abs(v[:w.n] + 1j * v[w.n:]); tiny = (q > 0) & (q < small)
            if not tiny.any(): break
            v, r = w.polish(v, q >= small)
        q = abs(v[:w.n] + 1j * v[w.n:]); s = [k for k, b in zip(w.ev, q, strict=True) if b > small]
        if r > 1e-9: st[kind, "no zero"] += 1; continue
        rk = int(np.linalg.matrix_rank(w.z.D[:, q > small], tol=1e-5)) if s else 0
        if rk < 12: st[kind, f"zero, {12 - rk} forces left"] += 1; continue
        c = M.cost(l, d, s); miss = " ".join(f"{b}{sum(u > 1e3 for u in q)}" for b, q in c.items() if any(u > 1e3 for u in q)); lost = [] if miss else [b for b in ("6", "b", "h") if not programme(cm, l, d, i, b, pt=set(s)).solve(10.)]
        st[kind, "only our forces and SU(3); without mass: " + (miss or "none") + ("" if miss else "; condition lost: " + (" ".join(lost) or "none, COMPLETE"))] += 1; out.append((s, v, miss, lost))
    print("starts", first, "to", n + 1 if time.time() - t0 <= float(secs) else n); [print("  ", *k, q) for k, q in st.most_common()]; cm.keep(f"p76.starts.{i}.{first}.pkl", out)


if __name__ == "__main__": globals()[sys.argv[1]](*sys.argv[2:])

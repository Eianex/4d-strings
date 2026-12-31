# ruff: noqa: E501, E701, E702, E731, E741
r"""build-m1late: which fields of M1 (hidden SU(3) whole) keep W = 0 the longest, and at what price in masses (report agents/opus-5.5-high/reports/build-m1late.md)

late TARGET BLOCKS K N TOP SECS PARITY... : for each parity one integer programme: D = 0 (48 pi^2 |value|^2 = 12 X under TOP), the twelve directions broken, no F equation with one product to N fields, the blocks (letters of XQdeL8W, - for none) with a mass at K values or fewer,
                  and one weight per field that gives 1 to every product on with fewer than TARGET fields (r = r').  Longer products are added when a solution has them.  Result: a set with its orders, or "impossible"
equal FILE N    : F equations against free combinations, by length
inside N GAP    : is there one product balanced by several slightly longer ones made of the same fields?
output FILE...  : W that the balance of those collisions gives with strengths one
price FILE      : for the sets stored by `late`: first and second order, what every pair costs, values by D = 0
Needs WORK and CORE_TMP with the files of build_m1su3.py (branch build-m56brake).  Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python agents/opus-5.5-high/scripts/build_m1late.py <command>
"""
import os
import sys
import time

import build_longweak as LW
import build_m1su3 as M
import numpy as np

QM = 30.


def longer(l, full, i, top):
    """all neutral products to `top` fields among the even fields of parity i (complete list, hash join, full rules); kept in WORK"""
    import build_m1su3 as M_
    cm = M_.sys.modules["core_m62"]; f = cm.WORK / f"W.{i}.{top}.pkl"
    if top <= 6: return full
    if not f.exists():
        ph = l.c.d["chars"][i]["field"]; ev = np.array([k for k, j in enumerate(l.neu) if ph[j] == 0]); old = l.neu, l.h, l.tab; l.neu, l.h, l.tab = l.neu[ev], l.h[ev], {}; out = set()
        for k in range(7, top + 1): out |= {tuple(sorted(int(ev[a]) for a in x)) for x in l.rows([], k)}
        l.neu, l.h, l.tab = old; cm.keep(f.name, sorted(out, key=lambda x: (len(x), x)))
    return full | {"W": [*full["W"], *cm.get(f.name)]}


class Late:
    """core_m62.Set (D, F, masses) with the weights q"""

    def __init__(s, cm, l, full, i, blocks, K, N, top):
        B = dict(cm.B); keep = {b: v for b, v in B.items() if b in blocks or b[0] == "y"}
        d = full | {"blocks": {b: [(f, r) for f, r in v if len(r) <= K] for b, v in full["blocks"].items()}}
        cm.B.clear(); cm.B.update(keep)
        try: s.s = cm.Set("M1", i, N, K, {}, l=l, d=d, top=top, least=.02)
        finally: cm.B.clear(); cm.B.update(B)
        s.l, s.full, s.q, s.have, s.cuts = l, full, {k: s.s.var(-QM, QM, 0) for k in s.s.even}, set(), 0
        ev = set(s.s.even); s.pool = [t for t in full["W"] if set(t) <= ev]

    def weigh(s, t):
        """product t on => its weight is one"""
        t = tuple(sorted(t))
        if t in s.have: return False
        s.have.add(t); y = s.s.y(frozenset(t)); big = 1 + QM * len(t); c = {}
        for k in t: c[s.q[k]] = c.get(s.q[k], 0) + 1.
        s.s.rows += [(c | {y: big}, -np.inf, 1 + big), (c | {y: -big}, 1 - big, np.inf)]; return True

    def solve(s, target, secs, clock):
        t0 = time.time()
        for t in s.pool:
            if len(t) < target: s.weigh(t)
        while time.time() - t0 < clock:
            r = s.s.solve(secs)
            if not r and s.s.status == "found": continue                        # a direction was left whole: its rows are in, ask again
            if not r: return None, s.s.status
            on = r[0]; F = [int(s.l.neu[k]) for k in on]; R = LW.Rule(s.l.c, F); o = R.chain(target - 1)
            if o[1] is None and o[3]: return (on, r[1]), "found"
            new = [s.weigh([on[j] for j, m in enumerate(n) for _ in range(int(m))]) for n in o[5]]
            if not any(new): return (on, r[1]), f"not decided ({o[4]})"
            s.cuts += 1
        return None, "clock"


def late(target="8", blocks="-", K="4", N="4", top="100", secs="10", *par):
    cm, l = M.tools(); full = M.alive(cm); target, K, N = int(target), int(K), int(N); out = {}; t = time.time(); clock = float(os.environ.get("CLOCK", "25")); fn = f"late.{target}.{blocks}.{K}.{N}.{top}.pkl"
    if (cm.WORK / fn).exists(): out = cm.get(fn)
    for i in map(int, par) if par else M.todo(l):
        if i in out: continue
        if time.time() - t > 50: print("to be continued"); break
        z = Late(cm, l, longer(l, full, i, N), i, blocks, K, N, float(top)); r, st = z.solve(target, float(secs), clock); out[i] = (r, st)
        print(i, "even", len(z.s.even), "|", st, "| products added", len(z.have) - sum(len(x) < target for x in z.pool), "| on", len(r[0]) if r else "-", f"largest X {max(r[1]) / 12:.2f}" if r else "", round(time.time() - t), "s", flush=True); cm.keep(fn, out)
    print(fn, {q: sum(v[1] == q for v in out.values()) for q in {v[1] for v in out.values()}})


def equal(fn, N="10", *par):
    """for the stored sets: F equations to N fields, on fields and off fields apart, against the free combinations (fields on less twelve); products of the fields on that no other can balance (coloops of the table product x field)"""
    cm, l = M.tools(); full = M.alive(cm)
    for i, (r, _) in cm.get(fn).items():
        if not r or (par and str(i) not in par): continue
        on = r[0]; O = set(on); d = longer(l, full, i, int(N))
        for n in range(4, int(N) + 1):
            e = M.equations(d, on, n); a, b = [f for f in e if f in O], [f for f in e if f not in O]; P = [t for t in d["W"] if len(t) <= n and set(t) <= O]; A = np.array([[t.count(k) for k in on] for t in P], float).reshape(len(P), len(on)); rk = np.linalg.matrix_rank(A) if len(P) else 0
            alone = sum(np.linalg.matrix_rank(np.delete(A, j, 0)) < rk for j in range(len(P))) if len(P) else 0
            print(i, "to", n, "fields | on", len(on), "free combinations", len(on) - 12, "| equations of fields on", len(a), "off", len(b), "with one product", sum(len(v) == 1 for v in e.values()), "| products of the fields on", len(P), "rank", rk, "that nothing balances", alone)


def output(*files):
    """W asked by the balance itself: the products up to the break have one combination c without fields; F = 0 gives T_j = c_j t, and with strengths one (unit: the edge) prod |T_j|^c_j = 1 fixes t; W = t sum c.  Also what the strengths must give for W = 1e-10 .. 1e-8"""
    cm, l = M.tools()
    for fn in files:
        for i, (r, _) in cm.get(fn).items():
            if not r: continue
            on = r[0]; R = LW.Rule(l.c, [int(l.neu[k]) for k in on]); o = R.broken(40, 5, 25)
            if o[1] is None: print(fn, i, "on", len(on), "never to 40 fields", o[4], "proved", o[3]); continue
            A = R.rows[:, :-1]; c = np.linalg.svd(A.T)[2][-1]; c = c / abs(c[abs(c) > 1e-9]).min(); c = np.where(abs(c) < 1e-9, 0, c); S = c.sum(); j = c != 0; lt = -(c[j] * np.log(abs(c[j]))).sum() / S; n = A.sum(1)
            print(fn, i, "on", len(on), "| lengths in the balance", n[j].astype(int).tolist(), "c", np.round(c[j], 2).tolist(), "sum", round(S, 2), f"| W with strengths one {abs(S) * np.exp(lt):.2g} (edge units) | left out of it (must vanish)", n[~j].astype(int).tolist(), "| second", o[2], "proved", o[3])


def inside(N="9", gap="3", *par):
    """the simplest balance that gives a small W with strengths one: one product of n1 fields against several of n1 + 1 .. n1 + gap, all made of ITS OWN fields: n2 times the exponents of the first = n1 times an average of the others.  Every product to N fields of each parity, exact list, linear programme"""
    from collections import Counter

    from scipy.optimize import linprog
    cm, l = M.tools(); full = M.alive(cm); t0 = time.time()
    for i in map(int, par) if par else M.todo(l):
        if time.time() - t0 > 50: print("clock"); break
        W = longer(l, full, i, int(N))["W"]; ph = l.c.d["chars"][i]["field"]; W = [t for t in W if all(ph[l.neu[k]] == 0 for k in t)]; S = [frozenset(t) for t in W]; have = Counter(); best = []
        for t, s in zip(W, S, strict=True):
            for d in range(1, int(gap) + 1):
                J = [u for u, z in zip(W, S, strict=True) if len(u) == len(t) + d and z <= s]
                if not J: continue
                have[d] += 1; ks = sorted(s); a = np.array([t.count(k) for k in ks], float) / len(t); B = np.array([[u.count(k) for u in J] for k in ks], float) / (len(t) + d); r = linprog(np.zeros(len(J)), A_eq=B, b_eq=a, bounds=(0, None))
                if r.status == 0: best.append((len(t), len(t) + d, len(J), int((r.x > 1e-9).sum())))
        print("parity", i, "products to", N, "fields", len(W), "| with longer ones made of their own fields, by gap", dict(have), "| balances", len(best), Counter(best).most_common(4), round(time.time() - t0), "s", flush=True)


def price(fn, top="40"):
    cm, l = M.tools(); full = M.alive(cm); t = time.time()
    for i, (r, _) in cm.get(fn).items():
        if not r: continue
        if time.time() - t > 55: print("clock"); break
        on, X = r; o = LW.Rule(l.c, [int(l.neu[k]) for k in on]).broken(int(top), 5, 25); c = M.cost(l, full, on); e = M.equations(full, on, 6)
        print(i, len(on), "on | orders", o[0], "| breaks", o[1], "second", o[2], o[4], "proved", o[3], "| F equations to 6 fields", len(e), "with one product", sum(len(v) == 1 for v in e.values()), "| pairs", {b: "".join(str(int(x)) if x < 1e3 else "-" for x in v) for b, v in c.items()}, "| X", np.round(np.sort(X)[::-1][:8] / 12, 2).tolist(), flush=True)


if __name__ == "__main__": globals()[sys.argv[1]](*sys.argv[2:])

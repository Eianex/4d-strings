# ruff: noqa: E501, E731, E741
r"""The half turn g together with one gauge element of order m = 2 or 3 that protects the proton, D = 0 and all masses allowed  (task asym-planes, part 5)

Gauge element h of order m, classes modulo m with Q at 0 (hypercharge freedom), W at 0: u = -hu, d = -hd, e = -l - hd, hu + hd = 0 (one light pair, mass allowed by h).
  m = 3, hu = 1, l = 1 ("T"): u d d, Q L d, L L e, L H_u, Q Q Q L, u u d e all forbidden.
  m = 3, hu = 1, l = 2 ("B3", baryon triality): u d d, Q Q Q L, u u d e forbidden; Q L d and L L e allowed; L H_u is left to g.
  m = 2: matter parity, written with Q at 1.
g: order 2, W class 1, every pattern (q, hu, hd, l) with mu and L H_u forbidden.
Joint net numbers by (class of g, class of h) must be three families and one Higgs pair.
Run: python FILE SCAN.json OUT.json [CASE KIND]
"""
import json
import sys
from collections import Counter

import numpy as np
from asym_planes_classes import items, search_colour, start, table
from asym_planes_flat import flat
from asym_planes_turn import half_turn

GAUGE = {"g alone": (1, dict(Q=0, u=0, d=0, L=0, e=0, hu=0, hd=0)), "T": (3, dict(Q=0, u=2, d=1, L=1, e=0, hu=1, hd=2)), "B3": (3, dict(Q=0, u=2, d=1, L=2, e=2, hu=1, hd=2)), "P": (2, dict(Q=1, u=1, d=1, L=1, e=1, hu=0, hd=0))}


def state_items(rows, sp):
    return [(i, 1) for i in rows.get("L or H_d", [])] + [(i, -1) for i in rows.get("H_u", [])] if sp == "L" else items(rows, sp)


def target(sp, c, m):
    n = Counter({c[sp] % m: 3})
    if sp == "L":
        n[c["hd"] % m] += 1
        n[-c["hu"] % m] -= 1
    return n


def assign(sy, todo, need, m):
    if not todo:
        if not any(need.values()):
            yield sy
        return
    if sum(abs(v) for v in need.values()) > sum(len(i[0][1]) for i in todo):
        return
    j = next((j for j, i in enumerate(todo) if sy.value(i[0][0]) is not None), 0)
    (n, spread, _), sg = todo[j]
    v = sy.value(n)
    for a in ([v] if v is not None else range(m)):
        s2 = sy.impose(n, a)
        if s2 is not None:
            nd = Counter(need)
            nd[a * sg % m] -= sg * len(spread)
            yield from assign(s2, todo[:j] + todo[j + 1:], nd, m)


def gauge(rows, f, m, c, species=("Q", "u", "d", "L")):
    sy = [start(rows, f, m)]
    for sp in species:
        sy = [b for a in sy for b in assign(a, state_items(rows, sp), target(sp, c, m), m)]
    return sy


def two_flat(g, h, rows, vec, A, fixed=(), out=()):
    """g or h may be None."""
    can = []
    for i, (n, spread, _) in enumerate(rows["N"]):
        if i in out or (h is not None and h.value(n) not in (None, 0)):
            continue
        v = None if g is None else g.value(n)
        if v is None or any((1 + v + e) % 2 == 0 for e in spread):
            can.append(i)
    own = [i for i in can for _ in vec["N"][i]]
    yes, sup = flat(np.array([v for i in can for v in vec["N"][i]]), A, few=True)
    if not yes:
        return
    S = [i for i in dict.fromkeys(own[k] for k in sup) if i not in fixed]
    if not S:
        yield g, h, sorted(set(fixed))
        return
    r = switch(g, h, rows["N"][S[0]])
    if r:
        yield from two_flat(*r, rows, vec, A, (*fixed, S[0]), out)
    yield from two_flat(g, h, rows, vec, A, fixed, (*out, S[0]))


def switch(g, h, row):
    n, spread, _ = row
    if h is not None:
        h = h.impose(n, 0)
        if h is None:
            return None
    if g is not None and len(set(spread)) == 1:
        g = g.impose(n, 1)
        if g is None:
            return None
    return g, h


def joint(g, h, rows, sp, want):
    """True, False or None (not fixed yet)."""
    n = Counter()
    m = h.N
    for (row, spread, _), sg in state_items(rows, sp):
        a, b = g.value(row), h.value(row)
        if a is None or b is None:
            return None
        for e in spread:
            n[(1 + a + e) % 2 if sg > 0 else (a + e) % 2, b * sg % m] += sg
    return {k: v for k, v in n.items() if v} == want


def wants(gc, c, m):
    q, hu, hd, l = gc
    k = dict(Q=q, u=(1 - q - hu) % 2, d=(1 - q - hd) % 2, L=l, e=(1 - l - hd) % 2)
    out = {}
    for sp, x in k.items():
        n = Counter({(x, c[sp] % m): 3})
        if sp == "L":
            n[hd, c["hd"] % m] += 1
            n[(1 - hu) % 2, -c["hu"] % m] -= 1
        out[sp] = {a: b for a, b in n.items() if b}
    return out


def span(sy):
    """Every solution of an affine system."""
    out = sy.p[None] % sy.N
    for g in sy.G:
        o = next(k for k in range(1, sy.N + 1) if not (k * g % sy.N).any())
        out = np.vstack([(out + k * g) % sy.N for k in range(o)])
    return np.unique(out, axis=0)


def tables(rows, sp, X, m, turn):
    """Signed numbers of copies of every state of a species in every class: array (class, solution, state)."""
    E = state_items(rows, sp)
    R, sg = np.array([i[0][0] for i in E]).reshape(-1, X.shape[1]), np.array([i[1] for i in E])
    a = X @ R.T % m
    if not turn:
        return np.stack([(a * sg % m == r) for r in range(m)]).astype(int)
    size, half = np.array([len(i[0][1]) for i in E]), np.array([sum(i[0][1]) for i in E])
    cl = np.where(sg > 0, 1 - a, a)
    return np.stack([np.where(cl == c, size - half, half) * sg for c in (0, 1)])


class Flat:
    """D = 0 for a set of neutral states, with monotone memory."""

    def __init__(self, rows, vec, A):
        self.own = np.array([i for i in range(len(rows["N"])) for _ in vec["N"][i]])
        self.q, self.A, self.yes, self.no = np.array([v for i in range(len(rows["N"])) for v in vec["N"][i]]), A, [], []

    def __call__(self, on):
        if any((y <= on).all() for y in self.yes):
            return True
        if any((on <= n).all() for n in self.no):
            return False
        k = np.flatnonzero(on[self.own])
        r, sup = flat(self.q[k], self.A, few=True)
        if r:
            m = np.zeros(len(on), bool)
            m[self.own[k[sup]]] = True
            self.yes.append(m)
        else:
            self.no.append(on)
        return r


def study(case, s, z, names=GAUGE, limit=200):
    """Complete unless `limit` solutions are found: every g and h for the coloured states and doublets, every completion on the rest of the charges, then D = 0."""
    rows, f, vec, A = table(case, s, z, full=True)
    gs = list(search_colour(rows, f, 2))
    solvable = Flat(rows, vec, A)
    NR = np.array([n for n, _, _ in rows["N"]])
    mixed = np.array([len(set(x)) == 2 for _, x, _ in rows["N"]])
    out, line = [], {"g": len(gs)}
    if not gs:
        return rows, vec, A, line, out
    Xg = np.array([g[4].p for g in gs])
    Tg = {sp: tables(rows, sp, Xg, 2, True) for sp in "QudL"}
    for nm in names:
        m, c = GAUGE[nm]
        hs = gauge(rows, f, m, c)
        if not hs:
            line[nm] = {"h": 0}
            continue
        Xh = np.array([h.p for h in hs])
        ok = np.ones((len(gs), len(hs)), bool)
        Wt = [wants(g[:4], c, m) for g in gs]
        for sp in "QudL":
            Th = tables(rows, sp, Xh, m, False)
            for a in (0, 1):
                for r in range(m):
                    ok &= Tg[sp][a] @ Th[r].T == np.array([w[sp].get((a, r), 0) for w in Wt])[:, None]
        pairs = np.argwhere(ok)
        full, least, pats, tried = 0, Counter(), Counter(), 0
        cg, ch = {}, {}
        for i, j in pairs:
            if i not in cg:
                X = span(gs[i][4])
                cg[i] = X, tables(rows, "e", X, 2, True), mixed | (X @ NR.T % 2 == 1)
            if j not in ch:
                Y = span(hs[j])
                ch[j] = Y, tables(rows, "e", Y, m, False), Y @ NR.T % m == 0
            X, Eg, og = cg[i]
            Y, Eh, oh = ch[j]
            w = Wt[i]["e"]
            dev = sum(np.abs(Eg[a] @ Eh[r].T - w.get((a, r), 0)) for a in (0, 1) for r in range(m))
            least[int(dev.min()) // 2] += 1
            for x, y in np.argwhere(dev == 0):
                tried += 1
                if solvable(og[x] & oh[y]):
                    full += 1
                    pats[gs[i][:4]] += 1
                    out.append((nm, gs[i][:4], X[x], Y[y], og[x] & oh[y]))
            if full >= limit:
                break
        line[nm] = {"h": len(hs), "pairs (g, h)": len(pairs), "fewest extra pairs of charged singlets: pairs": dict(sorted(least.items())), "class patterns complete": tried, "and D = 0": full, "patterns": {str(k): v for k, v in pats.items()}}
        print("  ", case, nm, line[nm], flush=True)
    return rows, vec, A, line, out


if __name__ == "__main__":
    d = json.loads(open(sys.argv[1]).read())
    todo = [(sys.argv[3], int(sys.argv[4]))] if len(sys.argv) > 3 else [(c, j) for c in d for j in range(len(d[c]))]
    res = []
    for case, j in todo:
        s = d[case][j]
        for z in s["sol"]:
            if z["miss"] or half_turn(case, [np.array(v) for v in s["x"]], np.array(z["w"])) is None:
                continue
            *_, line, out = study(case, s, z)
            print(case, j, z["kY"], line, flush=True)
            res.append({"case": case, "kind": j, "kY": z["kY"], "algebra": s["algebra"], "counts": line, "solutions": [(a, b, g.tolist(), h.tolist(), np.flatnonzero(on).tolist()) for a, b, g, h, on in out[:200]]})
    with open(sys.argv[2], "w") as fh:
        json.dump(res, fh)

# ruff: noqa: E501
"""All sets of neutral fields that keep an exact R symmetry of order 3 (W = 0 on them at every degree), with no coefficient (task generic-count).

The neutral fields of the A2^3 models generate Z^14 x Z3 and only the Z3 sees W, so every set with W = 0 at every degree sits in the kernel of an R character of order 3,
or of an ordinary character of order 3 and then an R one (order 9, ...).  Level 1 = all 3^14 R characters; level 2 = `children`.
For each: massless pairs of every kind counted class by class (Goldstones out), D = 0 (cone of the Cartan charges), leftover U(1), F conditions minus gauge relations.
Run: python FILE LABELS.pkl OUT.pkl [WORST]     WORST = most massless pairs kept besides one Higgs pair
"""

import itertools
import pickle
import sys
import time
from collections import Counter

import numpy as np
from generic_count_lib import Model, hnf, reduce
from scipy.optimize import linprog


def names(m):
    """Mass blocks of the model: known pairs and every other type with its conjugate."""
    from e62f_set_rules import pairs

    st = {t: [j for j, x in enumerate(m.type) if x == t] for t in set(m.type) if t != "1"}
    return {(b if b in "QudeL" else {"T1,1,0,0": "8", "T0,0,2,0": "W"}.get(b, b)): (st[a], st[b]) for a, b in pairs(st)}


SMY = {"e": (0, 0, 0), "L": (0, 0, 1), "Q": (0, 1, 1), "u": (1, 0, 0), "d": (1, 0, 0)}


class Count:
    def __init__(self, m):
        self.m = m
        self.blocks = names(m)
        self.neu = np.array(m.one)
        self.q = m.gauge[self.neu].astype(float)
        self.xi = m.c.d["trace"]
        # D = 0 in the gauge charges orthogonal to the Standard Model: sum |v|^2 q = -trace, both projected
        u = float(m.c.d["U"])
        self.dq, self.dt = m.c.q[self.neu].astype(float) / u, -np.array(m.c.d["trace"], float) / u
        # Goldstones with Standard Model charge: broken roots seen as rows of a chiral field of type T
        self.gold = {}
        for r in m.roots:
            if min(r["sm"]) >= 0 and (any(r["sm"]) or r["y"]) and any(r["row"]):
                self.gold.setdefault(self.kind(r), []).append(r["row"])
        self.weyl = self.reflections()

    def reflections(self):
        """Hidden Weyl group as permutations of the neutral components."""
        m, c = self.m, self.m.c
        at = {(c.comp[j][0], tuple(c.q[j].tolist())): i for i, j in enumerate(self.neu)}
        gm = np.rint(c.d["gram"]).astype(np.int64)
        gen = []
        for r in m.roots:  # neutral hidden roots (some hidden groups also have roots with hypercharge)
            if not any(r["sm"]) and not r["y"]:
                s = r["r"]
                n = 2 * (c.q[self.neu] @ gm @ s) // int(s @ gm @ s)
                gen.append(tuple(at[c.comp[j][0], tuple((c.q[j] - k * s).tolist())] for j, k in zip(self.neu, n, strict=True)))
        one = tuple(range(len(self.neu)))
        out, new = {one}, [one]
        while new:
            new = [z for z in {tuple(g[i] for i in p) for p in new for g in gen} if z not in out]
            out |= set(new)
        return np.array(sorted(out))

    def canon(self, on):
        z = np.zeros(len(self.neu), bool)
        z[list(on)] = True
        return min(map(bytes, np.packbits(z[self.weyl], 1)))

    def kind(self, r):
        from e62f_set_rules import tname

        y = r["r"] @ self.m.c.d["gram"] @ np.array(self.m.c.d["y"], float)
        # hypercharge unit: that of the fields of type e
        e = next(j for j, t in enumerate(self.m.type) if t == "e")
        ye = self.m.c.q[e] @ self.m.c.d["gram"] @ np.array(self.m.c.d["y"], float)
        return tname((*r["sm"], int(round(6 * y / ye))))

    def cone(self, on):
        """Largest subset of ON that can be on with D = 0 (Cartan), or None."""
        on = list(on)
        a = self.dq[on].T
        # maximise sum of min(z, 1): z = x + s ... two-step: LP with y_i <= x_i, y_i <= 1 finds one full support if it exists
        n = len(on)
        c = np.r_[np.zeros(n), -np.ones(n)]
        aeq = np.c_[a, np.zeros_like(a), -self.dt]
        o = linprog(np.r_[c, 0], A_eq=aeq, b_eq=np.zeros(22), A_ub=np.c_[-np.eye(n), np.eye(n), np.zeros(n)], b_ub=np.zeros(n), bounds=[*[(0, None)] * n, *[(0, 1)] * n, (1, None)], method="highs")
        # homogeneous in (x, scale): scale >= 1 keeps the Fayet-Iliopoulos term on
        if o.status != 0:
            return None
        return [on[i] for i in range(n) if o.x[n + i] > 1e-7]

    def leftover(self, on):
        """Number of U(1) not broken by ON that act on fields with Standard Model charge (hypercharge not counted), and all of them."""
        g = self.m.gauge.astype(float)
        r = np.linalg.matrix_rank(g[self.neu[list(on)]], tol=1e-6)
        ch = [j for j, t in enumerate(self.m.type) if t != "1"]
        r2 = np.linalg.matrix_rank(np.r_[g[self.neu[list(on)]], g[ch]], tol=1e-6)
        return int(r2 - r - 1), int(np.linalg.matrix_rank(g, tol=1e-6) - 1 - r)

    def massless(self, b):
        """{kind: massless pairs to every degree}, and the classes of the light fields {kind: [(class, number)]} for Q, u, d, e, L and H."""
        m, out, light = self.m, {}, {}
        red = lambda v: reduce(b, v)  # noqa: E731
        for k, (a, c) in self.blocks.items():
            ca, cc = Counter(red(m.x[j]) for j in a), Counter(red(m.x[j]) for j in c)
            ta, tc = m.type[a[0]], m.type[c[0]]
            ga, gc = Counter(red(r) for r in self.gold.get(ta, [])), Counter(red(r) for r in self.gold.get(tc, []))
            rank, la, lc = 0, Counter(), Counter()
            for v in ca:
                w = red(m.t - np.array(v))
                x, y = max(ca[v] - ga[v], 0), max(cc[w] - gc[w], 0)
                rank += min(x, y)
                la[v] = x - min(x, y)
            for w in cc:
                v = red(m.t - np.array(w))
                x, y = max(ca[v] - ga[v], 0), max(cc[w] - gc[w], 0)
                lc[w] = y - min(x, y)
            out[k] = sum(la.values())
            light[ta], light[tc] = +la, +lc
        for k in ("Q", "u", "d", "e", "L", "H"):  # no extra pair of this kind: all are light
            if k not in light:
                light[k] = Counter(red(m.x[j]) for j, z in enumerate(m.type) if z == k)
        return out, light

    def top(self, b, light):
        """Number of light H classes with a coupling to light Q and u: [(copies of H, copies Q, copies u)]."""
        m = self.m
        red = lambda v: reduce(b, v)  # noqa: E731
        return [(n, a, c) for h, n in light["H"].items() for q, a in light["Q"].items() for u, c in light["u"].items() if red(m.t - np.array(h) - np.array(q) - np.array(u)) == red([0] * len(m.t))]

    def generators(self):
        """Matrices of the neutral hidden roots on all neutral components: {root weight: matrix}, from the raising matrices of the simple roots and their commutators."""
        m, c = self.m, self.m.c
        n = len(c.comp)
        simple = []
        for r in range(len(c.raising(0))):
            e = np.zeros((n, n))
            for i in range(len(c.d["mult"])):
                for a, b in zip(*np.nonzero(c.raising(i)[r]), strict=True):
                    e[c.at[i, int(a)], c.at[i, int(b)]] = c.raising(i)[r][a, b]
            simple.append(e)

        def weight(e):
            a, b = np.argwhere(np.abs(e) > 1e-9)[0]
            return tuple((c.q[a] - c.q[b]).tolist())

        out = {}
        for e in simple:
            if e.any():
                out[weight(e)], out[weight(e.T)] = e, e.T
        for _ in range(4):
            for x, y in itertools.product(list(out.values()), repeat=2):
                k = x @ y - y @ x
                if np.abs(k).max() > 1e-9 and (w := weight(k)) not in out and any(w) and (np.abs(k - np.diag(np.diag(k))).max() > 1e-9):
                    out[w] = k
        neu, res = self.neu, []
        for r in m.roots:
            if not any(r["sm"]) and not r["y"]:
                w = tuple(r["r"].tolist())
                w = w if w in out else tuple((-r["r"]).tolist())
                res.append((r["row"], out[tuple(r["r"].tolist())][np.ix_(neu, neu)] if tuple(r["r"].tolist()) in out else np.zeros((len(neu), len(neu)))))
        return res

    def vevs(self, on, charge):
        """Lower bound for the number of vevs of ON in a product with this gauge charge added (positive powers only), or None: never, although the classes may allow it.
        The anomalous U(1) makes the difference: vevs with D = 0 carry it with one sign."""
        g = self.m.gauge[self.neu[list(on)]].astype(float)
        s = np.abs(g).max()
        o = linprog(np.ones(len(g)), A_eq=g.T / s, b_eq=-np.asarray(charge, float) / s, bounds=[(0, None)] * len(g), method="highs")
        return round(float(o.fun), 3) if o.status == 0 else None

    def count(self, on, b, seed=0, positive=False):
        """Conditions and unknowns at a generic point of the set: {F: conditions in the class of W, relations: how many the gauge invariance of W makes automatic (broken roots of
        that class, and the ones that an unbroken hidden group forces), D-flat: dimension of the set over the gauge group, W: may W itself be on, unbroken: hidden generators left}."""
        m = self.m
        if not hasattr(self, "gen"):
            self.gen = self.generators()
        red = lambda v: reduce(b, v)  # noqa: E731
        z, t = red([0] * len(m.t)), red(m.t)
        cls = [red(m.x[j]) for j in self.neu]
        rng = np.random.default_rng(seed)
        x = np.zeros(len(self.neu), complex)
        x[list(on)] = np.exp(rng.normal(0, 0.3, len(on)) + 1j * rng.uniform(-np.pi, np.pi, len(on)))
        g = m.gauge[self.neu].astype(float)
        g = g[:, np.abs(g).any(0)]
        g = g / np.abs(g).max()
        by = {}
        for i in range(g.shape[1]):
            by.setdefault(z, []).append(np.diag(g[:, i]).astype(complex))
        for row, e in self.gen:
            by.setdefault(red(row), []).append(e.astype(complex))
        rank0 = left = 0
        vt = np.array([k == t for k in cls])
        span = [np.zeros((1, int(vt.sum())), complex)]
        for k, es in by.items():
            v = np.array([e @ x for e in es])
            u, s, _ = np.linalg.svd(v, full_matrices=True)
            r = int((s > 1e-8).sum())
            if k == z:
                rank0 = r
            if k == t:
                span.append(v[:, vt])
            for q in u[:, r:].T.conj():  # combinations that do not move the point
                e = sum(a * y for a, y in zip(q, es, strict=True))
                if np.abs(e).max() > 1e-7:
                    left += 1
                    span.append((e / np.abs(e).max()).T[:, vt])
        n = int(vt.sum())
        if positive:  # equations that no product of vevs can feed drop out
            keep = np.array([self.vevs(on, m.gauge[self.neu[i]]) is not None for i in np.flatnonzero(vt)], bool)
            span, n = [z[:, keep] for z in span], int(keep.sum())
        rel = int(np.linalg.matrix_rank(np.vstack(span), tol=1e-7)) if n else 0
        return {"F": n, "relations": rel, "D-flat": len(on) - rank0, "W": z == t, "unbroken": left}


def level1(ct, worst, log=True, neu=None, p=3, plain=False, bulk=False):  # noqa: C901
    """All characters of order p of the group generated by the fields NEU (default: every neutral field) and W, with W charged (or not: PLAIN), that pass the mass filter.
    Yields the positions in ct.neu of the fields they leave on, the massless pairs, and a label."""
    m = ct.m
    pos = np.arange(len(ct.neu)) if neu is None else np.array(neu)
    base = hnf([*m.x[ct.neu[pos]].tolist(), m.t.tolist(), *m.mods])

    def coord(v):
        v, out = [int(z) for z in v], []
        for col, r in base:
            f, z = divmod(v[col], r[col])
            if z:
                return None
            out.append(f)
            v = [s - f * y for s, y in zip(v, r, strict=True)]
        return None if any(v) else out

    # characters: rows e of F_p^k with e . (moduli) = 0
    ker = null(np.array([coord(v) for v in m.mods]) % p, p)
    tv = np.array(coord(m.t)) @ ker.T % p
    ch0 = next((i for i in range(len(ker)) if tv[i]), None)  # basis: one R character, the others ordinary
    if ch0 is None and not plain:
        return
    shift = 0 if plain else 1
    if ch0 is not None:
        ker = np.array([ker[i] if i == ch0 else (ker[i] - tv[i] * pow(int(tv[ch0]), -1, p) * ker[ch0]) % p for i in range(len(ker))])
        ker[ch0] = ker[ch0] * pow(int(tv[ch0]), -1, p) % p
    order = [i for i in range(len(ker)) if i != ch0]
    val = lambda v: np.array(coord(v)) @ ker.T % p  # noqa: E731
    vn = np.array([val(m.x[j]) for j in ct.neu[pos]])
    # mass blocks: (list of alpha rows, list of beta rows, goldstones) by coset of the neutral lattice
    blk = []
    for k, (a, c) in ct.blocks.items():
        ta, tc = m.type[a[0]], m.type[c[0]]
        cos = {}
        ga, gc = ct.gold.get(ta, []), ct.gold.get(tc, [])
        for side, vs in ((1, [m.x[j] for j in c]), (3, gc), (0, [m.t - m.x[j] for j in a]), (2, [m.t - g for g in ga])):
            for v in vs:
                r = reduce(base, v)
                cos.setdefault(r, [np.array(v), [], [], [], []])
                cos[r][1 + side].append(val(np.array(v) - cos[r][0]))
        blk.append((k, len(a) - len(ga), list(cos.values())))
    lo, hi = order[: len(order) // 2], order[len(order) // 2 :]
    lo_e = np.array(list(itertools.product(range(p), repeat=len(lo))), np.int16).reshape(-1, len(lo))
    hi_e = np.array(list(itertools.product(range(p), repeat=len(hi))), np.int16).reshape(-1, len(hi))

    low = {}  # part of each list of charges that does not depend on h

    def values(rows, h, use=slice(None)):
        if id(rows) not in low:
            r = np.asarray(rows, np.int16).reshape(-1, len(ker))
            low[id(rows)] = rows, r, ((lo_e @ r[:, lo].T) % p).astype(np.uint8)
        _, r, z = low[id(rows)]
        c = r[:, hi] @ hi_e[h]
        z = z[use] + ((c + r[:, ch0]) % p if shift else c % p).astype(np.uint8)
        return np.where(z >= p, z - p, z)

    # fewer fields than broken U(1) leave a U(1) that acts on the matter
    least = int(np.linalg.matrix_rank(m.gauge[[j for j, t in enumerate(m.type) if t != "1"]].astype(float), tol=1e-6)) - 1
    for h in range(len(hi_e)):
        z = values(vn, h)
        use = np.flatnonzero((z == 0).sum(1) >= least)
        if not len(use):
            continue
        z = z[use]
        lost = np.zeros(len(use), np.int64)
        hig = np.zeros(len(use), np.int64)
        per = {}
        for k, na, cos in blk:
            rank = np.zeros(len(use), np.int64)
            for _, al, be, g1, g2 in cos:
                if not al or not be:
                    continue
                va, vb = values(al, h, use), values(be, h, use)
                xa = values(g1, h, use) if g1 else None
                xb = values(g2, h, use) if g2 else None
                for v in range(p):
                    x, y = (va == v).sum(1), (vb == v).sum(1)
                    if xa is not None:
                        x = np.maximum(x - (xa == v).sum(1), 0)
                    if xb is not None:
                        y = np.maximum(y - (xb == v).sum(1), 0)
                    rank += np.minimum(x, y)
            per[k] = na - rank
            if k == "L":
                hig += na - rank
            else:
                lost += na - rank
        good = np.flatnonzero(lost + np.maximum(hig - 1, 0) <= worst)
        if bulk:  # (positions, table of the fields left on) of all of them at once
            if len(good):
                yield pos, z[good] == 0
            continue
        for i in good:
            yield pos[np.flatnonzero(z[i] == 0)], {k: int(v[i]) for k, v in per.items()}, (h, int(use[i]))
        if log and h % 200 == 0:
            print("   ", h, len(hi_e), flush=True)


def null(a, p):
    """Basis of {e : a e = 0 mod p}."""
    a, n, r, piv = a.copy() % p, a.shape[1], 0, []
    for c in range(n):
        i = next((i for i in range(r, len(a)) if a[i, c]), None)
        if i is None:
            continue
        a[[r, i]] = a[[i, r]]
        a[r] = a[r] * pow(int(a[r, c]), -1, p) % p
        for z in range(len(a)):
            if z != r and a[z, c]:
                a[z] = (a[z] - a[z, c] * a[r]) % p
        piv.append(c)
        r += 1
    out = []
    for f in range(n):
        if f not in piv:
            v = np.zeros(n, np.int64)
            v[f] = 1
            for i, c in enumerate(piv):
                v[c] = -a[i, f] % p
            out.append(v)
    return np.array(out)


def main(path, out, worst=6):
    t0 = time.time()
    ct = Count(Model(path))
    print(ct.m.d["key"], "blocks", {k: (len(a), len(b)) for k, (a, b) in ct.blocks.items()}, "Goldstones", {k: len(v) for k, v in ct.gold.items()}, "hidden Weyl group", len(ct.weyl), flush=True)
    hist, kept, seen, st = Counter(), [], {}, Counter()
    for on, per, _ in level1(ct, int(worst)):
        lost = sum(v for k, v in per.items() if k != "L") + max(per["L"] - 1, 0)
        hist[lost] += 1
        st["pass the mass count"] += 1
        st["different under the hidden Weyl group"] = len(seen)
        key = ct.canon(on)
        if key in seen:
            continue
        seen[key] = 1
        if ct.leftover(on)[0]:
            st["leftover U(1)"] += 1
            continue
        s = ct.cone(on)
        if s is None:
            st["no D = 0"] += 1
            continue
        if len(s) < len(on) and ct.leftover(s)[0]:
            st["leftover U(1) on the flat part"] += 1
            continue
        st["D = 0 and no U(1)"] += 1
        key = ct.canon(s)
        if len(s) < len(on) and key in seen and seen[key] == 2:
            continue
        seen[key] = 2
        kept.append((s, per, lost))
        st["different flat parts"] = len(kept)
        if st["D = 0 and no U(1)"] % 2000 == 0:
            print("  ", dict(st), f"{time.time() - t0:.0f} s", flush=True)
    print("massless pairs beside one Higgs pair, number of characters:", dict(sorted(hist.items())), dict(st), f"{time.time() - t0:.0f} s", flush=True)
    with open(out + ".kept", "wb") as h:
        pickle.dump(kept, h)
    res = []
    for s, _, _ in kept:
        if len(res) % 1000 == 0:
            print("   counted", len(res), "of", len(kept), "best excess", max((x["excess"] for x in res), default=None), f"{time.time() - t0:.0f} s", flush=True)
        b = ct.m.lattice(ct.neu[s])
        lost, light = ct.massless(b)
        k = ct.count(s, b)
        res.append({"on": [int(i) for i in s], "massless": lost, **k, "excess": k["D-flat"] - k["F"] + k["relations"], "top": ct.top(b, light), "U1": ct.leftover(s)})
    with open(out, "wb") as h:
        pickle.dump(res, h)
    tab = Counter((x["excess"] >= 0, sum(v for k, v in x["massless"].items() if k != "L"), x["massless"]["L"], bool(x["top"])) for x in res)
    print("(excess >= 0, massless extra pairs, massless doublet pairs, top with a light H_u): sets")
    for k, v in sorted(tab.items(), key=lambda t: (not t[0][0], t[0][1] + abs(t[0][2] - 1))):
        print("  ", k, v)
    print("excess", dict(sorted(Counter(x["excess"] for x in res).items())), dict(st), f"{time.time() - t0:.0f} s")


if __name__ == "__main__":
    main(*sys.argv[1:])

# ruff: noqa: E501
"""Bounds for every set of vevs with a matter parity (parity-ceiling): how much of each mass matrix and Yukawa matrix can never be filled.

All invariant neutral components are on. Two kinds of entries: `real`, a term with all selection rules and at most K vevs exists (protected_two_all_on.First); `any`, no covector
forbids it (charges and the three H-momentum conditions, any number of vevs; a necessary condition). `missing` = wanted rank minus largest matching, with the pairs eaten by the
broken vectors taken off. For Yukawas the matrices are enlarged with the heavy pairs of the same type and the light Higgs may be any mixture of the components of its phase.
For `any`, a deficit is certified: the largest matching equals a cover by rows and columns, and every entry outside the cover gets an exact integer covector (y, n):
>= 0 on every invariant vev, > 0 on the entry. So the deficit is exact, at every order. Run with K = 0 for `any` only.
Run: python FILE DEFS.json a2cubed_wide.json CLASSES.jsonl OUT.jsonl K WHAT KEY:POINT ...     WHAT: comma list of up,down,lepton,mass or all
"""

import itertools
import json
import sys
import time
import types

import a2cubed_51_cone as co
import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import a2cubed_rank_fields as rf
import a2cubed_rank_tests as rt
import numpy as np
import protected_two_all_on as ao
import wide_proton_scan as ws
import wide_proton_set as st
from scipy.optimize import linprog

Q, U, D, L, E, HU = ps.Q, ps.U, ps.D, ps.L, ps.E, ps.HU


def monomials(self, base, goal, kmax=4, kmin=0, block=1 << 15):
    """rt.Study.monomials in blocks: same answer, small peak memory."""
    with np.errstate(over="ignore"):
        t = int(np.asarray(goal, np.int64) @ self.h)
        out = []
        for k in range(kmin, kmax + 1):
            (sa, ia), (sb, ib), o = self.S[k // 2], self.S[k - k // 2], self.O[k - k // 2]
            so, got = sb[o], set()
            for z in range(0, len(sa), block):
                s = sa[z : z + block]
                lo, hi = np.searchsorted(so, t - s), np.searchsorted(so, t - s, "right")
                for a in np.flatnonzero(hi > lo):
                    x = np.unique(np.sort(np.hstack([np.repeat(ia[z + a][None], hi[a] - lo[a], 0), ib[o[lo[a] : hi[a]]]]), 1), axis=0)
                    x = x[[tuple(v) not in got for v in x.tolist()]] if got else x
                    if len(x):
                        got |= {tuple(v) for v in x[self.srp(base, x)].tolist()}
            out += sorted(got)
    return out


def longer(self, base, goal, k, plain=monomials):
    """Same with more than eight vevs: k - 8 of them are fixed in turn, the rest joined as before."""
    if k <= 8:
        return plain(self, base, goal, k, k)
    got, n = [], len(self.v)
    o = self.O[4]
    so, io = self.S[4][0][o], self.S[4][1][o]
    for x in itertools.combinations_with_replacement(range(n), k - 8):
        with np.errstate(over="ignore"):
            t = int((np.asarray(goal, np.int64) - sum(self.vq[i] for i in x)) @ self.h)
            want = (t - so)[::-1]
        lo = np.minimum(np.searchsorted(so, want), len(so) - 1)
        hit = np.flatnonzero(so[lo] == want)
        if len(hit):
            num = np.searchsorted(so, want[hit], "right") - lo[hit]
            a = np.repeat(len(so) - 1 - hit, num)
            c = np.repeat(lo[hit], num) + np.arange(num.sum()) - np.repeat(np.cumsum(num) - num, num)
            for z in range(0, len(a), 1 << 16):
                y = np.hstack([io[a[z : z + (1 << 16)]], io[c[z : z + (1 << 16)]]])
                y = np.hstack([y, np.repeat(np.array(x, y.dtype)[None], len(y), 0)])
                y = y[y.reshape(len(y), -1)[:, 8:].max(1) <= y[:, :8].min(1)]  # the fixed vevs are the first ones
                y = np.unique(np.sort(y, 1), axis=0)
                got += [tuple(v) for v in y[self.srp(base, y)].tolist()]
    got = set(got)
    return sorted(got)


def step(self, base, goal, kmax=4, kmin=0):
    return [t for k in range(kmin, kmax + 1) for t in longer(self, base, goal, k)]


rt.Study.monomials = step


def cone(m, ids):
    """Can vevs in any number complete the entry? (charges cancel, the three picture numbers >= 0)"""
    a = np.vstack([m.qf[m.vev].T])
    b = -m.qf[list(ids)].sum(0)
    z = linprog(np.zeros(a.shape[1]), A_eq=a, b_eq=b, A_ub=m.rf[m.vev].T, b_ub=-m.rf[list(ids)].sum(0) - 1, bounds=(0, None), method="highs")
    return z.status == 0


def exact(m, ids):
    """Integer covector >= 0 on every invariant vev, > 0 on the entry."""
    shim = types.SimpleNamespace(q=np.vstack([m.q, sum(m.q[i] for i in ids[:-1])[None]]), r=np.vstack([m.r, sum(m.r[i] for i in ids[:-1])[None]]), g=types.SimpleNamespace(s=m.vev))
    return st.certificate(shim, range(len(m.vev)), [(len(m.q), ids[-1])])


def cover(rows, cols, ok):
    """(size of the largest matching, rows and columns of a cover of that size)."""
    at = {}

    def go(a, seen):
        for b in cols:
            if ok[a, b] and b not in seen:
                seen.add(b)
                if b not in at or go(at[b], seen):
                    at[b] = a
                    return True
        return False

    n = sum(go(a, set()) for a in rows)
    z, free = set(rows) - set(at.values()), set()
    todo = list(z)
    while todo:
        a = todo.pop()
        for b in cols:
            if ok[a, b] and b not in free:
                free.add(b)
                if at[b] not in z:
                    z.add(at[b])
                    todo.append(at[b])
    cr, cc = set(rows) - z, free
    assert len(cr) + len(cc) == n
    return n, cr, cc


def matrices(m, h, what):
    """{name: (rows, columns, entries(a, b) = alternatives, wanted rank)}."""
    s, eat, out = (lambda t: co.sets(m, t)), m.g.eat_type, {}
    if "mass" in what:
        for a, b in m.g.pairs():
            ra, rb = s(a), s(b)
            if ra and rb:
                e = eat.count(a) if a != b else 0
                out["mass " + rt.name(b)] = ra, rb, lambda x, y: [(x, y)], min(len(ra), len(rb)) - e - (HU in (a, b))
    qb, hus = s(ps.bar(Q)), [x for x in s(HU) if m.ph[x] == m.ph[h]]
    hds = [x for x in s(L) if m.ok(h, x)]

    def big(top, bars, left, right, pool, want):
        bs, cs = set(bars), set(right)
        return [*top, *bars], [*left, *right], lambda a, b: ([] if b in cs else [(a, b)]) if a in bs else ([(a, b)] if b in cs else [(a, b, c) for c in pool if c not in (a, b)]), want

    if "up" in what:
        b = s(ps.bar(U))
        for n, pool in (("up, H_u of the top", [h]), ("up, any mixture", hus)):
            out[n] = big(s(Q), b, s(U), qb, pool, len(s(Q)) + len(b) - eat.count(U) - eat.count(Q))
    if "down" in what:
        b = s(ps.bar(D))
        out["down, any mixture"] = big(s(Q), b, s(D), qb, hds, len(s(Q)) + len(b) - eat.count(D) - eat.count(Q))
    if "lepton" in what:
        b = s(ps.bar(E))
        out["lepton, any mixture"] = big(s(L), b, s(E), s(HU), hds, len(s(L)) - 1 + len(b) - eat.count(E) - eat.count(L))
    return out


def parity_term(real, m, ids, k):
    """Is there a term with exactly k vevs for the entry?"""
    v, f = real.v, m.f
    c = [m.g.comp[i] for i in ids]
    base, hs, q = tuple(a for a, _ in c), tuple(h for _, h in c), None
    if len(ids) == 2:
        q = [f.mult[c[0][0]]["high"][c[0][1]], f.mult[c[1][0]]["low"][c[1][1]]]
        goal = -(q[0] + q[1])
    else:
        p = sum(f.mult[a]["perp"][h] for a, h in c)
        if (p % 6).any():
            return False
        goal = -(p // 6)
    return any(v.term(base, hs, t, q) for t in longer(v.st, base, goal, k))


def main(defs, wide, classes, out, kmax, what, *which):
    kmax, what = int(kmax), {"up", "down", "lepton", "mass"} if what == "all" else set(what.split(","))
    known = {x["key"]: (n, x) for n, x in enumerate(ws.definitions(wide, defs))}
    rows = {r["key"]: r for r in map(json.loads, open(classes, encoding="utf8"))}
    for w in which:
        key, point = w.split(":")
        t0 = time.time()
        n, x = known[key]
        f = rf.load(defs, n, *x["engine (order of planes, torsion)"])
        g = ps.Group(f)
        m = st.model(f, g, key)
        p = rows[key]["points"][int(point)]
        m.symmetry([(np.array(p["chi"]), p.get("n", 2))])
        rf.FULL, rf.EVEN, rf.ODD = rf.sums()
        cub = m.cubic_up()
        real = None
        if kmax:
            real = ao.First(m, min(kmax, 4))
            ao.deeper(real.v.st, min(kmax, 8))
        rec = {"key": key, "class": p["class"], "parity": p["chi"], "invariant": len(m.vev), "K": kmax, "H_u of a cubic top": {}}
        for h in sorted({c[2] for c in cub}):
            c = next(c for c in cub if c[2] == h)
            val = g.test([(np.array(p["chi"]), 2)])
            o = {"cubic": [m.name(i) for i in c], "phases of Q, u, H_u": [m.ph[i][0] for i in c], "light Q, u, H_u": sorted({(q["phases"]["Q"][0][0], q["phases"]["u"][0][0], q["phases"]["Hu"][0]) for q in val if q["mu"]})}
            o["the top is light"] = tuple(o["phases of Q, u, H_u"]) in o["light Q, u, H_u"]
            for name, (r, k, terms, want) in matrices(m, h, what).items():
                ent = {(a, b): [ids for ids in terms(a, b) if m.ok(*ids)] for a in r for b in k}
                ok = {ab: any(cone(m, ids) for ids in t) for ab, t in ent.items()}
                size, cr, cc = cover(r, k, ok)
                z = {"wanted": want, "missing at every order": max(0, want - size)}
                if size < want:
                    bad = [ids for (a, b), t in ent.items() if a not in cr and b not in cc for ids in t]
                    cert = [exact(m, ids) for ids in bad]
                    z |= {"entries to certify": len(bad), "exact covectors": sum(c is not None for c in cert), "zero block": [[m.name(a) for a in r if a not in cr], [m.name(b) for b in k if b not in cc]]}
                if real:
                    low = {}
                    for ab, t in ent.items():
                        if ok[ab]:
                            low[ab] = min((v[0][0] for ids in t if (v := real(ids, min(kmax, 8)))), default=99)
                    for q in range(9, kmax + 1):  # only the entries that can still raise the rank: outside a cover of the matching found so far
                        got, cr, cc = cover(r, k, {ab: low.get(ab, 99) < q for ab in ent})
                        if got >= want:
                            break
                        for (a, b), t in ent.items():
                            if a not in cr and b not in cc and ok[a, b]:
                                for ids in t:
                                    real.memo.pop(tuple(ids), None)
                                    if parity_term(real, m, ids, q):
                                        low[a, b] = q
                                        break
                                    if cm.memory() > 2300:
                                        sys.exit("over 2300 MB")
                    z["missing with <= k vevs"] = [max(0, want - ps.rank(r, k, lambda a, b, q=q, low=low: low.get((a, b), 99) <= q)) for q in range(kmax + 1)]
                o[name] = z
                print(key, "class", p["class"], "H_u", m.name(h), name, z, f"{time.time() - t0:.0f} s {cm.memory():.0f} MB", flush=True)
                if cm.memory() > 2300:
                    sys.exit("over 2300 MB")
            rec["H_u of a cubic top"][m.name(h)] = o
            print("   ", {a: b for a, b in o.items() if not isinstance(b, dict)}, flush=True)
        with open(out, "a", encoding="utf8", newline="\n") as fo:
            fo.write(json.dumps(rec, separators=(",", ":"), default=lambda v: v.item() if hasattr(v, "item") else str(v)) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])

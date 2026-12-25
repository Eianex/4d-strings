# ruff: noqa: E501
"""Upper bounds valid for EVERY set of vevs with a given symmetry (protected-two): all invariant neutral components on at once, real terms with at most K vevs.

For each class of characters: largest matching of each mass matrix, and of the enlarged up, down and lepton matrices for each H_u with a cubic coupling and each H_d.
No set can have more, whatever its vevs and coefficients. No D = 0 and no condition on mu here.
Run: python FILE DEFS.json a2cubed_wide.json SCAN.jsonl K KEY:POINT ...
"""

import itertools
import json
import sys
import time

import a2cubed_51_cone as co
import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import a2cubed_proton_vacuum as pv
import a2cubed_rank_fields as rf
import numpy as np
import protected_two_real as re2
import wide_proton_scan as ws
import wide_proton_set as st

Q, U, D, L, E, HU = ps.Q, ps.U, ps.D, ps.L, ps.E, ps.HU


def deeper(st, kmax, top=14):
    """More than seven picture changes in one plane and more than six vevs: larger tables for the rules of a2cubed_rank_tests.Study."""
    rf.FULL, rf.EVEN, rf.ODD = rf.sums(top - 1)
    st.ev, st.fu = np.zeros((2 * st.off, top), bool), np.zeros((2 * st.off, 2 * st.off, top), bool)
    for a, k in rf.EVEN:
        st.ev[a + st.off, k] = True
    for a, b, k in rf.FULL:
        st.fu[a + st.off, b + st.off, k] = True

    def srp(base, x):
        base = list(base)
        ids = st.vi[x] if x.shape[1] else np.zeros((len(x), 0), int)
        g = st.G[base].sum(0) + st.G[ids].sum(1)
        s = -(st.RB[base].sum(0) + st.RB[ids].sum(1)) - 6
        k = s // 6
        ok = (g[:, 0] % 6 == 0) & (g[:, 1] % 3 == 0) & ~(s % 6).any(1) & (s.min(1) >= 0) & (k.max(1) < top)
        k = np.clip(k, 0, top - 1)
        p = st.PR[base].sum(0) + st.PR[ids].sum(1)
        for i in (0, 1):
            t = p[:, 2 * i] + p[:, 2 * i + 1]
            ok &= (t % rf.UR == 0) & (np.abs(t // rf.UR) < st.off)
            ok &= st.ev[np.clip(t // rf.UR, -st.off, st.off - 1) + st.off, k[:, i]]
        q = -p[:, 4:]
        ok &= ~(q % rf.UR).any(1) & (np.abs(q // rf.UR) < st.off).all(1)
        q = np.clip(q // rf.UR, -st.off, st.off - 1) + st.off
        return ok & st.fu[q[:, 0], q[:, 1], k[:, 2]]

    st.srp = srp
    h, n = st.S[1][0], len(st.v)
    for r in range(len(st.S), (kmax + 1) // 2 + 1):
        i = np.array(list(itertools.combinations_with_replacement(range(n), r)), np.int16)
        with np.errstate(over="ignore"):
            st.S.append((h[i].sum(1), i.astype(np.int32)))
        st.O.append(np.argsort(st.S[r][0], kind="stable"))


class First(re2.Terms):
    """The lowest order of an entry only: [(order, a support)] or []."""

    def __call__(self, ids, kmax):
        key = tuple(ids)
        if key in self.memo:
            return self.memo[key]
        v, f, comp = self.v, self.m.f, self.m.g.comp
        c = [comp[i] for i in ids]
        base, hs, q = tuple(a for a, _ in c), tuple(h for _, h in c), None
        self.memo[key] = []
        if len(ids) == 2:
            q = [f.mult[c[0][0]]["high"][c[0][1]], f.mult[c[1][0]]["low"][c[1][1]]]
            goal = -(q[0] + q[1])
        else:
            p = sum(f.mult[a]["perp"][h] for a, h in c)
            if (p % 6).any():
                return []
            goal = -(p // 6)
        for k in range(kmax + 1):
            for t in v.st.monomials(base, goal, k, k):
                if (t or q is not None or v.st.sm_n(base, hs)) and v.term(base, hs, t, q):
                    self.memo[key] = [(k, frozenset(t))]
                    return self.memo[key]
        return []


def least(t, m, rows, cols, terms, kmax):
    """[matching number with entries of order <= k for k = 0 .. K]."""
    o = {}
    for a in rows:
        for b in cols:
            ids = terms(a, b)
            if ids is not None and m.ok(*ids):
                x = t(ids, kmax)
                if x:
                    o[a, b] = x[0][0]
        if cm.memory() > 200:
            sys.exit("over 200 MB")
    return [ps.rank(rows, cols, lambda a, b, k=k: o.get((a, b), 99) <= k) for k in range(kmax + 1)]


def main(defs, wide, scan, kmax, *which):
    kmax = int(kmax)
    known = {x["key"]: (n, x) for n, x in enumerate(ws.definitions(wide, defs))}
    rows = {r["key"]: r for r in map(json.loads, open(scan, encoding="utf8"))}
    last = None
    for w in which:
        key, point = w.split(":")
        t0 = time.time()
        if last != key:
            n, x = known[key]
            f = st.rf.load(defs, n, *x["engine (order of planes, torsion)"])
            g, last = ps.Group(f), key
            m = st.model(f, g, key)
            at = {tuple(c): j for j, c in enumerate(g.comp)}
            rf.FULL, rf.EVEN, rf.ODD = rf.sums()
            cub = m.cubic_up()
        if point == "none":  # no symmetry imposed: all neutral components
            m.symmetry([])
        else:
            m.symmetry(pv.kept(g, [g.s.index(at[tuple(c)]) for c in rows[key]["points"][int(point)]["set"]]))
        rf.FULL, rf.EVEN, rf.ODD = rf.sums()
        t = First(m, min(kmax, 4))
        deeper(t.v.st, kmax)
        s, res = (lambda ty, m=m: co.sets(m, ty)), {}
        for name, ty in re2.MASS.items():
            if s(ty) and s(ps.bar(ty)):
                res[name, min(len(s(ty)), len(s(ps.bar(ty))))] = least(t, m, s(ps.bar(ty)), s(ty), lambda a, b: (a, b), kmax)
        res["L", len(s(HU)) - 1] = least(t, m, s(HU), s(L), lambda a, b: (a, b), kmax)
        print(key, point, "phases" if m.mod else "", m.mod, "invariant", len(m.vev), "| masses (type, wanted): matching with <= k vevs", {f"{a} {b}": v for (a, b), v in res.items()}, flush=True)
        for h in sorted({c[2] for c in cub}):
            bars = set(s(ps.bar(U)))
            qb = set(s(ps.bar(Q)))
            n = len(s(Q)) + len(bars)
            up = least(t, m, [*s(Q), *bars], [*s(U), *qb], lambda a, b, h=h, bars=bars, qb=qb: (None if b in qb else (a, b)) if a in bars else ((a, b) if b in qb else (a, b, h)), kmax)
            mu = {m.name(j): (t((h, j), kmax) or [[None]])[0][0] for j in s(L) if m.ok(h, j)}
            print("   H_u", m.name(h), "cubic", [[m.name(i) for i in c] for c in cub if c[2] == h], "up, missing from rank 3:", [n - v for v in up], "| first order of its mass with each L:", mu, flush=True)
        ob = {m.ph[h] for h in {c[2] for c in cub}}
        for hd in s(L):
            if not any(all((a + b - c) % k == 0 for a, b, c, k in zip(m.ph[hd], o, m.w, m.mod, strict=True)) for o in ob):
                continue
            bars, qb = set(s(ps.bar(D))), set(s(ps.bar(Q)))
            dn = least(t, m, [*s(Q), *bars], [*s(D), *qb], lambda a, b, hd=hd, bars=bars, qb=qb: (None if b in qb else (a, b)) if a in bars else ((a, b) if b in qb else (a, b, hd)), kmax)
            eb, ls, hu = set(s(ps.bar(E))), [x for x in s(L) if x != hd], set(s(HU))
            # one H_u is the light one: at most len(hu) - 1 of them may be used, so the matching is lowered by the spare one when it is used
            le = [min(v, len(ls) + len(eb)) for v in least(t, m, [*ls, *eb], [*s(E), *hu], lambda a, b, hd=hd, eb=eb, hu=hu: (None if b in hu else (a, b)) if a in eb else ((a, b) if b in hu else (a, b, hd)), kmax)]
            print("   H_d", m.name(hd), "down, missing from rank 3:", [len(s(Q)) + len(bars) - v for v in dn], "lepton:", [len(ls) + len(eb) - v for v in le], flush=True)
        # light Higgses that are any mixture: the best order over all H_u (all L) that the symmetry lets couple
        q, bu, bd, be = s(Q), s(ps.bar(U)), s(ps.bar(D)), s(ps.bar(E))
        qb = s(ps.bar(Q))

        def any_of(rows, bars, cols, spare, pool, t=t, m=m):
            """Matchings when the third field may be any of `pool`."""
            o = {}
            for a in [*rows, *bars]:
                for b in [*cols, *spare]:
                    if a in bars and b in spare:
                        continue
                    for ids in [(a, b)] if a in bars or b in spare else [(a, b, c) for c in pool if c not in (a, b)]:
                        x = t(ids, kmax) if m.ok(*ids) else []
                        o[a, b] = min(o.get((a, b), 99), x[0][0] if x else 99)
            n = len(rows) + len(bars)
            return [n - ps.rank([*rows, *bars], [*cols, *spare], lambda a, b, k=k: o.get((a, b), 99) <= k) for k in range(kmax + 1)]

        print("   any mixture of H_u: up", any_of(q, bu, s(U), qb, s(HU)), "any mixture of H_d: down", any_of(q, bd, s(D), qb, s(L)),
              "lepton (one more L than leptons, so 1 is rank 3)", any_of(s(L), be, s(E), s(HU), s(L)), flush=True)
        print("  ", round(time.time() - t0), "s", round(cm.memory()), "MB", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])

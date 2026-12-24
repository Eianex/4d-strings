# ruff: noqa: E501
"""Point 2 of protected-two with REAL terms inside the integer programme: every matched entry of the mass and Yukawa matrices needs a term with at most K vevs that are on
(all selection rules S, G, R, P, N and a hidden invariant), one covector forbids mu of the top's H_u, D = 0 with the Fayet-Iliopoulos term, every hidden root broken.

`impossible` covers every set of invariant neutral components (one component of each multiplet), for that H_u, one covector, H_u and H_d single components, terms up to K vevs;
numerical limits of the programme: |v|^2 within a factor BIG, y.(H_u + L) >= DELTA in the scaled units of a2cubed_51_cone.Programme. The matching of the enlarged matrices is
the generic rank; exact cancellations of the determinant (equal products) are not seen, so a `found` is evaluated again (protected_two_sets.py: st.evaluate).
Run: python FILE DEFS.json a2cubed_wide.json SCAN.jsonl OUT.jsonl KMASS KYUK SECONDS WHAT KEY:POINT:H_u:H_d[:SEED] ...
     WHAT: comma list of L,d,e,Q,u,W (masses), up, down, lepton (up*, down*, lepton* : the light Higgs is any mixture, a weaker condition); `all`; each `+`-separated group is one programme. nomu = without the covector.
"""

import itertools
import json
import sys
import time
from collections import Counter

import a2cubed_51_cone as co
import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import a2cubed_proton_vacuum as pv
import numpy as np
import protected_two_sets as p2
import wide_proton_scan as ws
import wide_proton_set as st

Q, U, D, L, E, HU = ps.Q, ps.U, ps.D, ps.L, ps.E, ps.HU
W3 = (0, 0, 2, 0)
MASS = {"d": D, "e": E, "Q": Q, "u": U, "W": W3, "8": (1, 1, 0, 0)}


class Terms:
    """Supports of the real terms of an entry (tuple of positions of components), from the invariant neutral components of the model m."""

    def __init__(self, m, kmax):
        self.m, g = m, m.g
        self.v = pv.Vacuum(m.f, g, [g.s.index(i) for i in m.vev], np.ones(len(m.vev)), kmax)
        self.mult = [g.comp[i][0] for i in m.vev]
        self.memo = {}

    def __call__(self, ids, kmax):
        """[(order, support)] without the redundant ones: a smaller support at the same or a lower order."""
        key = tuple(ids)
        if key in self.memo:
            return self.memo[key]
        v, f, comp = self.v, self.m.f, self.m.g.comp
        c = [comp[i] for i in ids]
        got = {}
        if len(ids) == 2:
            qa, qb = f.mult[c[0][0]]["high"][c[0][1]], f.mult[c[1][0]]["low"][c[1][1]]
            goal, q = -(qa + qb), [qa, qb]
        else:
            p = sum(f.mult[a]["perp"][h] for a, h in c)
            if (p % 6).any():
                self.memo[key] = []
                return []
            goal, q = -(p // 6), None
        base = tuple(a for a, _ in c)
        for t in v.st.monomials(base, goal, kmax):
            s = frozenset(t)
            if got.get(s, 99) <= len(t) or len({self.mult[n] for n in s}) < len(s):
                continue
            if not t and q is None and not v.st.sm_n(base, tuple(h for _, h in c)):
                continue
            if v.term(base, tuple(h for _, h in c), t, q):
                got[s] = len(t)
        out = []
        for s, k in sorted(got.items(), key=lambda z: (z[1], len(z[0]), sorted(z[0]))):
            if not any(o <= k and r <= s for o, r in out):
                out.append((k, s))
        self.memo[key] = out
        return out


class Real(p2.Programme):
    def matching(self, name, rows, cols, terms, want, kmax):
        """`want` disjoint entries with real terms; cost = order. Returns False if there are not enough entries whatever the vevs."""
        rr, cc, every = {}, {}, []
        top = kmax if callable(kmax) else lambda ids: kmax
        for a, b in itertools.product(rows, cols):
            ids = terms(a, b)
            if ids is None:
                continue
            kk = top(ids)
            if isinstance(ids, list):  # alternatives: any mixture of light Higgses
                t = sorted({x for i in ids if self.m.ok(*i) for x in self.t(i, kk) if x[0] <= kk}, key=lambda x: (x[0], len(x[1]), sorted(x[1])))
                keep = []
                for k, r in t:
                    if not any(o <= k and q <= r for o, q in keep):
                        keep.append((k, r))
                t, ids = keep, (a, b, -1)
            elif self.m.ok(*ids):
                t = [x for x in self.t(ids, kk) if x[0] <= kk]
            else:
                continue
            for k in sorted({k for k, _ in t}):
                e = self.var(1, 0, 1, 1, float(k) if len(ids) == 2 else 0.01 * k)[0]
                w = self.var(sum(j == k for j, _ in t), 0, 1)
                self.add([e, *w], [1, *[-1] * len(w)], -np.inf, 0)
                for x, (_, s) in zip(w, [z for z in t if z[0] == k], strict=True):
                    for n in s:
                        self.add([x, self.s[n]], [1, -1], -np.inf, 0)
                rr.setdefault(a, []).append(e)
                cc.setdefault(b, []).append(e)
                every.append((e, name, k, ids))
        for g in (*rr.values(), *cc.values()):
            self.add(g, 1, 0, 1)
        if want and (len(rr) < want or len(cc) < want):
            return False
        if want:
            self.add([e for e, *_ in every], 1, want, np.inf)
        self.every += every
        return True


def build(m, t, h, hd, what, kmass, kyuk, big=300.0, delta=0.01, more=None):
    """more: {type: larger K for the mass terms of that type}."""
    more = more or {}
    p = Real(m, big=big, delta=delta)
    p.t, p.every = t, []
    ls, hus = co.sets(m, L), co.sets(m, HU)
    for n in p.s:
        p.cost[n] += 1e-3
    if "nomu" not in what:
        p.covector([(h, b) for b in ls if m.ok(h, b)])
    every = "all" in what
    byt = {v: k for k, v in {**MASS, "L": L}.items()}

    def top(ids):
        """K of an entry: kyuk for Yukawas, the K of its type for masses."""
        if isinstance(ids, list) or len(ids) == 3:
            return kyuk
        ty = m.g.type[ids[0]]
        return more.get(byt.get(ty, byt.get(ps.bar(ty))), kmass)

    for name, ty in MASS.items():
        a, b = co.sets(m, ps.bar(ty)), co.sets(m, ty)
        if not (every or name in what) or not a or not b:
            continue
        if ty == ps.bar(ty):
            if not p.matching(name, a, b, lambda x, y: (x, y), len(a), more.get(name, kmass)):
                return name
        elif not p.matching(name, a, b, lambda x, y: (x, y), min(len(a), len(b)), more.get(name, kmass)):
            return name
    if (every or "L" in what) and not p.matching("L", [x for x in hus if x != h], [x for x in ls if x != hd], lambda x, y: (x, y), len(hus) - 1, more.get("L", kmass)):
        return "L"
    if "L*" in what and not p.matching("L", hus, ls, lambda x, y: (x, y), len(hus) - 1, more.get("L", kmass)):
        return "L"
    qb = co.sets(m, ps.bar(Q))
    for name, r1, bars, c1, c2, fam in (("up", co.sets(m, Q), co.sets(m, ps.bar(U)), co.sets(m, U), qb, h), ("down", co.sets(m, Q), co.sets(m, ps.bar(D)), co.sets(m, D), qb, hd),
                                        ("lepton", [x for x in ls if x != hd], co.sets(m, ps.bar(E)), co.sets(m, E), [x for x in hus if x != h], hd)):  # fmt: skip
        if name + "*" in what:  # H_u or H_d any mixture; for leptons all L are rows, one of them may stay out
            pool = hus if name == "up" else ls
            rows, cols = (ls, [*c1, *hus]) if name == "lepton" else (r1, [*c1, *c2])
            bs, cs = set(bars), set(hus if name == "lepton" else c2)
            z = lambda a, b, bs=bs, cs=cs, pool=pool: (None if b in cs else (a, b)) if a in bs else ((a, b) if b in cs else [(a, b, c) for c in pool if c not in (a, b)])  # noqa: E731
            if not p.matching(name, [*rows, *bars], cols, z, len(rows) + len(bars) - (name == "lepton"), top):
                return name
        if every or name in what:
            bs, cs = set(bars), set(c2)
            z = lambda a, b, bs=bs, cs=cs, fam=fam: (None if b in cs else (a, b)) if a in bs else ((a, b) if b in cs else (a, b, fam))  # noqa: E731
            if not p.matching(name, [*r1, *bars], [*c1, *c2], z, len(r1) + len(bars), top):
                return name
    return p


def main(defs, wide, scan, out, kmass, kyuk, seconds, what, *which):
    kmass, kyuk, seconds = int(kmass), int(kyuk), float(seconds)
    known = {x["key"]: (n, x) for n, x in enumerate(ws.definitions(wide, defs))}
    rows = {r["key"]: r for r in map(json.loads, open(scan, encoding="utf8"))}
    last = None
    for w in which:
        key, point, hu, hdn, *seed = w.split(":")
        if last != (key, point):
            n, x = known[key]
            f = st.rf.load(defs, n, *x["engine (order of planes, torsion)"])
            g, last = ps.Group(f), (key, point)
            m = st.model(f, g, key)
            at = {tuple(c): j for j, c in enumerate(g.comp)}
            m.symmetry(pv.kept(g, [g.s.index(at[tuple(c)]) for c in rows[key]["points"][int(point)]["set"]]))
            p2.Programme.roots = p2.breaking(m)
            t = Terms(m, max(kmass, kyuk))
            idx = {m.name(i): i for i in range(len(g.comp))}
        p2.Programme.rng = np.random.default_rng(int(seed[0])) if seed else None
        p2.Programme.gain = 0.5
        h = idx[hu]
        block = [(h, b) for b in co.sets(m, L) if m.ok(h, b)]
        for hd in [idx[hdn]] if hdn != "*" else [b for _, b in block] or co.sets(m, L):
            for group in what.split("+"):
                t0, wh = time.time(), set(group.split(","))
                p = build(m, t, h, hd, wh, kmass, kyuk)
                if isinstance(p, str):
                    print(key, point, "H_u", hu, "H_d", m.name(hd), group, "IMPOSSIBLE: not enough entries of", p, round(time.time() - t0), "s", round(cm.memory()), "MB", flush=True)
                    continue
                z, on = p.solve(seconds, 0.1)
                k = Counter() if on is None else Counter((a, o) for e, a, o, _ in p.every if p.sol[e] > 0.5)
                print(key, point, "H_u", hu, "H_d", m.name(hd), group, "size", len(p.lo), len(p.l), z, None if on is None else (len(on), "vevs"), {a: sorted(o for (b, o), c in k.items() if b == a for _ in range(c)) for a in dict.fromkeys(a for a, _ in k)},
                      round(time.time() - t0), "s", round(cm.memory()), "MB", flush=True)
                if on is None or not wh & {"all"}:
                    continue
                y = np.array([p.sol[i] for i in p.ys[0]]) if p.ys else np.zeros(m.qf.shape[1] + 3)
                pos = {i: j for j, i in enumerate(g.s)}
                small = sorted(pos[i] for i in on)
                for tag, s in (("least", g.flat(small)), ("grown", p2.grow(m, y, on, np.random.default_rng(0)))):
                    if s is None or pv.roots_left(g, s):
                        print("    ", tag, "not usable", flush=True)
                        continue
                    e = st.evaluate(m, s, max(kmass, kyuk), h)
                    c = st.certificate(m, s, block)
                    e |= {"key": key, "point": int(point), "H_u": hu, "H_d asked": m.name(hd), "seed": seed, "tag": tag, "exact covector": c and [str(v) for v in c]}
                    with open(out, "a", encoding="utf8", newline="\n") as fo:
                        fo.write(json.dumps(e, separators=(",", ":"), default=int) + "\n")
                    print("    ", tag, len(s), "vevs, missing", e["pairs without mass"], e["mass ranks by order"], [st.wy.short(q) for q in e["Higgs"]], "group", e["group"], e["grade"], "exact", e["exact D-flat"], c is not None,
                          "weight", e.get("weight of the top's H_u in the massless H_u"), round(time.time() - t0), "s", round(cm.memory()), "MB", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])

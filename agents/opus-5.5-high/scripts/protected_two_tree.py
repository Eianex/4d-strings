# ruff: noqa: E501
"""The main `impossible` of protected-two without a numerical solver: exact search tree over which neutral fields of B8CDD4279DA2 are on (integers only, no D = 0, no size of vevs).

Claim tested: with B + L - 2Y kept, a down matrix of rank 3 with massive d and Q pairs (matching of size 10 in the enlarged matrix, any mixture of doublets as H_d, d masses and Yukawas with at most K vevs, Q masses with
at most KQ) needs an F equation of W, cut at degree DEG, with exactly one term that is on.
Fields are switched off or on one at a time; a branch dies if the entries that can still exist give a smaller matching, or if some F equation has one term fully on and every other one off.
A leaf with every F equation settled is a counterexample (printed). Same rules as protected_two_real.Terms.
Run: python FILE DEFS.json a2cubed_wide.json SCAN.jsonl POINT K KQ DEG [lepton|Q]
"""

import json
import sys
import time

import a2cubed_51_cone as co
import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import a2cubed_proton_vacuum as pv
import protected_two_fzero as fz
import protected_two_real as re2
import wide_proton_scan as ws
import wide_proton_set as st

KEY = "B8CDD4279DA2"
Q, D, L, E, HU = ps.Q, ps.D, ps.L, ps.E, ps.HU


def matching(entry, rows, cols):
    at = {}

    def go(r, seen):
        for c in cols:
            if c not in seen and (r, c) in entry:
                seen.add(c)
                if c not in at or go(at[c], seen):
                    at[c] = r
                    return True
        return False

    return sum(go(r, set()) for r in rows)


def main(defs, wide, scan, point, k, kq, deg, what="down"):
    k, kq, deg = int(k), int(kq), int(deg)
    n, x = next((n, x) for n, x in enumerate(ws.definitions(wide, defs)) if x["key"] == KEY)
    f = st.rf.load(defs, n, *x["engine (order of planes, torsion)"])
    g = ps.Group(f)
    m = st.model(f, g, KEY)
    at = {tuple(c): j for j, c in enumerate(g.comp)}
    r = next(json.loads(v) for v in open(scan, encoding="utf8") if KEY in v)
    m.symmetry(pv.kept(g, [g.s.index(at[tuple(c)]) for c in r["points"][int(point)]["set"]]))
    t = re2.Terms(m, max(k, kq, (deg + 1) // 2))
    t.mult = list(range(len(m.vev)))
    s = lambda ty: co.sets(m, ty)  # noqa: E731
    bit = lambda c: sum(1 << i for i in c)  # noqa: E731
    if what == "down":
        rows, bars, cols, spare = s(Q), s(ps.bar(D)), s(D), s(ps.bar(Q))
    elif what == "lepton":
        rows, bars, cols, spare = s(L), s(ps.bar(E)), s(E), s(HU)
    else:
        rows, bars, cols, spare = s(ps.bar(Q)), [], s(Q), []
    want = len(rows) + len(bars) - (what == "lepton")
    ent = {}
    for a in [*rows, *bars]:
        for b in [*cols, *spare]:
            if a in bars and b in spare:
                continue
            alt = [(a, b)] if a in bars or b in spare or what == "Q" else [(a, b, c) for c in s(L) if c not in (a, b)]
            top = k if a in bars or len(alt[0]) == 3 or what == "lepton" else kq
            z = {bit(q) for ids in alt if m.ok(*ids) for o, q in t(ids, top) if o <= top}
            z = [q for q in z if not any(o != q and o & q == o for o in z)]
            if z:
                ent[a, b] = z
    eq = [[bit(q) for q in v] for v in fz.equations(fz.superpotential(t, deg)).values()]
    weight = {i: sum(q >> i & 1 for v in eq for q in v) for i in range(len(m.vev))}
    stat = {"nodes": 0, "matching": 0, "F": 0}
    t0 = time.time()

    def go(on, off):
        """A counterexample (bit mask of the fields that are on) or None."""
        stat["nodes"] += 1
        while True:  # forced moves of the F equations
            force = None
            for v in eq:
                live = [q for q in v if not q & off]
                full = [q for q in live if q & on == q]
                if len(full) == 1 and len(live) == 1:
                    stat["F"] += 1
                    return None
                if len(live) == 1 and (live[0] & ~on).bit_count() == 1:
                    force = live[0] & ~on  # the only live term lacks one field: that field must stay off
                    break
            if force is None:
                break
            off |= force
        have = {e for e, z in ent.items() if any(not q & off for q in z)}
        if matching(have, [*rows, *bars], [*cols, *spare]) < want:
            stat["matching"] += 1
            return None
        # a broken equation that can still be mended or spoiled: branch on its fields; otherwise on the heaviest open field of any live term
        cand = {}
        for v in eq:
            live = [q for q in v if not q & off]
            if live and not (len(live) > 1 and sum(q & on == q for q in live) > 1):
                for q in live:
                    for i in range(len(m.vev)):
                        if (q & ~on) >> i & 1:
                            cand[i] = weight[i]
        if not cand:
            # all F equations settled; every open field may be put off or on freely: the bound above is reached with all of them on
            return ((1 << len(m.vev)) - 1) & ~off
        i = max(cand, key=lambda j: (cand[j], -j))
        return go(on | 1 << i, off) or go(on, off | 1 << i)

    z = go(0, 0)
    ok = None
    if z is not None:
        ok = all(sum(q & z == q for q in v) != 1 for v in eq)
    print(KEY, point, what, "K", k, "K of Q masses", kq, "W degree", deg, "| entries", len(ent), "supports", sum(map(len, ent.values())), "F equations", len(eq), "|",
          "IMPOSSIBLE" if z is None else f"possible: {[m.name(m.vev[i]) for i in range(len(m.vev)) if z >> i & 1]} F respected {ok}", stat, round(time.time() - t0, 1), "s", round(cm.memory()), "MB", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])

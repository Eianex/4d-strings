# ruff: noqa: E501
"""Point 2 of protected-two with mu only delayed: the largest order M such that ONE set has every pair mass (<= KMASS vevs), rank-3 up, down and lepton matrices with H_u and H_d single components (<= KYUK vevs),
D = 0 with every hidden generator, and no real H_u L_j term with fewer than M vevs for any L_j the symmetry allows. No condition F = 0.

Terms H_u L_j up to KYUK vevs are rows of the programme; longer ones are lazy cuts: the set found is searched up to M - 1 vevs, the supports of the terms seen are forbidden, and it is solved again.
`impossible` holds for every set (all rows are necessary conditions); `found` is checked with the massless states (st.evaluate) and with all generators (pv.solve_d).
Run: python FILE DEFS.json a2cubed_wide.json SCAN.jsonl OUT.json KMASS KYUK MFROM MTO ROUNDS SECONDS KEY:POINT:H_u:H_d ...
"""

import copy
import json
import sys
import time
from collections import Counter

import a2cubed_51_cone as co
import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import a2cubed_proton_vacuum as pv
import a2cubed_rank_fields as rf
import protected_two_fzero as fz
import protected_two_real as re2
import protected_two_sets as p2
import wide_proton_scan as ws
import wide_proton_set as st

ALL = {"d", "e", "Q", "u", "L", "up", "down", "lepton", "nomu"}


def mu_terms(m, on, h, order):
    """[(order, L_j, components)] of the real terms H_u L_j with fewer than `order` vevs on the set `on`, all lowest supports."""
    rf.FULL, rf.EVEN, rf.ODD = rf.sums()
    q = copy.copy(m)
    q.vev = sorted(on)
    t = re2.Terms(q, order - 1)
    t.mult = list(range(len(q.vev)))
    return [(k, m.name(j), frozenset(q.vev[i] for i in s)) for j in co.sets(m, ps.L) if m.ok(h, j) for k, s in t((h, j), order - 1)]


def main(defs, wide, scan, out, kmass, kyuk, m0, m1, rounds, seconds, *which):
    fz.watch()
    kmass, kyuk, m0, m1, rounds, seconds = int(kmass), int(kyuk), int(m0), int(m1), int(rounds), float(seconds)
    known = {x["key"]: (n, x) for n, x in enumerate(ws.definitions(wide, defs))}
    rows = {r["key"]: r for r in map(json.loads, open(scan, encoding="utf8"))}
    for z0 in which:
        key, point, hu, hdn = z0.split(":")
        rf.FULL, rf.EVEN, rf.ODD = rf.sums()
        n, x = known[key]
        f = st.rf.load(defs, n, *x["engine (order of planes, torsion)"])
        g = ps.Group(f)
        m = st.model(f, g, key)
        at = {tuple(c): j for j, c in enumerate(g.comp)}
        m.symmetry(pv.kept(g, [g.s.index(at[tuple(c)]) for c in rows[key]["points"][int(point)]["set"]]))
        p2.Programme.roots, p2.Programme.rng = p2.breaking(m), None
        t = re2.Terms(m, max(kmass, kyuk))
        t.mult = list(range(len(m.vev)))
        idx, pos = {m.name(i): i for i in range(len(g.comp))}, {i: k for k, i in enumerate(m.vev)}
        h, hd = idx[hu], idx[hdn]
        p = re2.build(m, t, h, hd, ALL, kmass, kyuk)
        if isinstance(p, str):
            print(z0, "IMPOSSIBLE: not enough entries of", p, flush=True)
            continue
        fz.free_pairs(p, m)
        fz.add_delay(p, t, m, h, min(m0, kyuk + 1))
        t.v.st.S, t.v.st.O = t.v.st.S[:1], t.v.st.O[:1]
        cuts = set()
        for order in range(m0, m1 + 1):
            t0, z, on = time.time(), None, None
            for r in range(1, rounds + 1):  # noqa: B007
                z, on = p.solve(seconds, 0.02)
                if on is None:
                    break
                bad = {s for _, _, s in mu_terms(m, on, h, order)} - cuts
                if not bad:
                    break
                for s in bad:
                    p.add([p.s[pos[i]] for i in s], 1, -float("inf"), len(s) - 1)
                cuts |= bad
            else:
                z, on = "open: rounds used up", None
            print(z0, "mu with at least", order, "vevs:", z, on and len(on), "rounds", r, "cuts", len(cuts), round(time.time() - t0), "s", round(cm.memory()), "MB", flush=True)
            if on is None:
                break
            k = Counter((a, k) for e, a, k, _ in p.every if p.sol[e] > 0.5)
            e = {"key": key, "point": int(point), "H_u": hu, "H_d": hdn, "KMASS": kmass, "KYUK": kyuk, "no mu term with fewer vevs than": order, "orders": {a: sorted(o for (b, o), c in k.items() if b == a for _ in range(c)) for a in dict.fromkeys(a for a, _ in k)}, "components": sorted(on)}
            with open(out, "a", encoding="utf8", newline="\n") as fo:
                fo.write(json.dumps(e, default=int) + "\n")
            print(json.dumps(e, default=int), flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])

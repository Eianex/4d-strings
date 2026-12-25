# ruff: noqa: E501
"""Many sets of vevs in which the H_u of the cubic top has no mu term at any order, with their real masses (task wide-proton, point 3).

Programme of wide_proton_set.py (one covector, D = 0, all extra U(1)s and roots broken, a mass allowed by charge for every extra pair) with a random reward for every
vev that is on, so that every seed gives another large set. Each set is enlarged with every invariant vev its covector admits and evaluated with all rules up to K vevs.
A sample: what is found holds, what is not found is only not found.
Run: python FILE wide DEFINITIONS.json a2cubed_wide.json SCAN.jsonl OUT.jsonl K SECONDS SEEDS KEY:POINT ...
"""

import json
import sys
import time
from collections import Counter

import a2cubed_51_cone as co
import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import a2cubed_proton_vacuum as pv
import a2cubed_rank_fields as rf
import numpy as np
import wide_proton_scan as ws
import wide_proton_set as wse
import wide_proton_yukawa as wy


class Rewarded(co.Programme):
    seed = 0

    def __init__(self, m):
        super().__init__(m)
        r = np.random.default_rng(Rewarded.seed).random(len(self.s))
        for k, v in zip(self.s, r, strict=True):
            self.cost[k] = -float(v)


def main(mode, defs, table, points, out, kmax, seconds, seeds, *which):
    assert mode == "wide"
    known = {m["key"]: (n, m) for n, m in enumerate(ws.definitions(table, defs))}
    rows = {r["key"]: r["points"] for r in (json.loads(x) for x in open(points, encoding="utf8"))}
    plain = co.Programme
    for w in which:
        key, _, n = w.partition(":")
        f = rf.load(defs, known[key][0], *known[key][1]["engine (order of planes, torsion)"])
        g = ps.Group(f)
        m = wse.model(f, g, key)
        at = {tuple(c): j for j, c in enumerate(g.comp)}
        gens = pv.kept(g, [g.s.index(at[tuple(c)]) for c in rows[key][int(n)]["set"]])
        m.symmetry(gens)
        cub = m.cubic_up()
        for h in sorted({c[2] for c in cub}):
            block = [(h, b) for b in co.sets(m, ps.L) if m.ok(h, b)]
            hds = [j for _, j in block] or co.sets(m, ps.L)
            t0, stat, best, seen = time.time(), Counter(), None, set()
            for seed in range(int(seeds)):
                Rewarded.seed, co.Programme = seed, Rewarded
                try:
                    s, on, y = wse.programme(m, h, hds[seed % len(hds)], float(seconds), True, False)
                finally:
                    co.Programme = plain
                stat[f"programme {s}"] += 1
                if on is None:
                    continue
                fl = wse.grow(m, y, block, on)
                if fl is None or pv.roots_left(g, fl) or tuple(fl) in seen:
                    stat["repeated or not usable"] += 1
                    continue
                seen.add(tuple(fl))
                e = wse.evaluate(m, fl, int(kmax), h)
                miss, hw = e["pairs without mass"], e["Higgs"]
                b = max(hw, key=lambda x: sum(min(3, x[k]["rank up to k vevs"][-1]) for k in ("up", "down", "lepton")), default=None)
                rk = b and [min(3, b[k]["rank up to k vevs"][-1]) for k in ("up", "down", "lepton")]
                stat[f"missing {sum(miss.values())}"] += 1
                sc = (sum(miss.values()), -sum(rk or [0]))
                if best is None or sc < best[0]:
                    best = sc, e, fl
                    print("  seed", seed, "vevs", len(fl), "missing", miss, wy.short(b) if b else None, "weight", e.get("weight of the top's H_u in the massless H_u"), round(time.time() - t0), "s", flush=True)
            rec = {"key": key, "point": int(n), "H_u": m.name(h), "statistics": dict(stat), "sets": len(seen)}
            if best:
                c = wse.certificate(m, best[2], block)
                rec["best"] = best[1] | {"exact covector": c and [str(v) for v in c]}
            print(key, n, "H_u", m.name(h), dict(stat), "exact covector", bool(best and c), round(cm.memory()), "MB", flush=True)
            with open(out, "a", encoding="utf8", newline="\n") as fo:
                fo.write(json.dumps(rec, separators=(",", ":"), default=lambda v: v.item() if hasattr(v, "item") else str(v)) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])

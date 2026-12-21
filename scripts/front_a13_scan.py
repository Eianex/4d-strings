"""Front A-13 (R1190-R1192): flat vacua of model B whose own vevs break the R symmetry.

Usage: PYTHONPATH=src python scripts/front_a13_scan.py [seeds] [out.pkl]
  seeds: comma-separated MILP seeds (400 objectives each, the SU(6)-breaking 20 mandatory);
  default "1" (front A-10's set). "1,2,3,4" is the extended run of the note.
One CPU: about 40 s for the spectrum, 1 min per seed for the D-flat supports, about 1 s per
support for its status under each phase assignment, then the union scans (about 25 min for seed 1
and 40 min more for seeds 2-4 with the R1160 phases, seconds with the swapped phases) and the
tests (a)-(c) of every R-broken flat vacuum found (Yukawas only where no extra U(1) is left and
the off-diagonal D-terms are colourable).

For each phase assignment (R1160, and the 2/9 <-> 8/9 swap in sectors 2, 4 and 5 that R1180
leaves open): status of every component (MILP supports and sampled vertices of the D-flat
polytope), then every union of a flat component holding the 20 with a flat component, through
off-diagonal D-terms, R breaking by the vevs and all-orders F-flatness, then (a)-(c). Partners:
the flat supports of the first seed and the flat vertices (every pair of supports when there are at
most 50 flat ones, as with the swapped phases).
"""
from __future__ import annotations

import pickle
import sys
import time
from collections import Counter

from strings4d import front_a8 as f8
from strings4d import front_a10 as fa
from strings4d import front_a13 as f13


def main(argv: list[str]) -> int:
    seeds = [int(x) for x in argv[1].split(",")] if len(argv) > 1 else [1]
    out = argv[2] if len(argv) > 2 else None
    t0 = time.time()
    st, s, ph = f8.model_b()
    roots = fa.all_roots()
    pool = f8.neutral_singlets(st, s)
    off = f13.OffDiag(pool, st, roots)
    rank_all = f13.weight_rank(st)
    by_seed = {seed: fa.d_flat_directions_milp(st, s, n_obj=400, seed=seed, must=(f13.T20,),
                                               roots=roots) for seed in seeds}
    first = set(by_seed[seeds[0]])
    sups = sorted({x for v in by_seed.values() for x in v})
    verts = f13.polytope_vertices(st, s, n_obj=4000, seed=1, pool=pool)
    print(f"supports {len(sups)}, vertices {len(verts)} ({time.time() - t0:.0f} s)", flush=True)
    result = {}
    for name, phases in (("R1160", ph), ("swap", f13.swapped_phases(st, ph))):
        status = {x: f13.component_status(x, st, s, phases, roots) for x in set(sups) | set(verts)}
        bases = [x for x in sups if status[x] == "flat"]
        fverts = [x for x in verts if status[x] == "flat"]
        print(name, "supports", Counter(status[x] for x in sups), "vertices",
              Counter(status[x] for x in verts), flush=True)
        comps_broken = [x for x in bases if f13.r_breaking(x, st, phases) is not None]
        # partners: the flat supports of the first seed (all of them when there are few) and the
        # flat vertices; every flat support is a base
        partners = bases if len(bases) <= 50 else [x for x in bases if x in first]
        res = f13.union_scan(bases, partners + fverts, st, s, phases, roots, offdiag=off)
        print(name, "unions", res["n_unions"], sorted(res["counts"].items()), flush=True)
        found = comps_broken + [u for u, _, _ in res["flat_r_broken"]]
        evals = []
        for v in found:
            rep = f13.evaluate(v, st, phases, rank_all=rank_all, yukawas=False)
            if rep["extra_u1"] == 0 and off(v) == "colourable":
                y = f13.yukawa_orders(v, st, phases)
                rep.update(yuk=y, b=y["u"][0] is not None and y["u"][0] <= 3,
                           c=None not in y["d"] and None not in y["e"])
            evals.append((v, rep))
            blocks = {k: (rep[k]["rank"], rep[k]["light_cols"], rep[k]["worst_order"])
                      for k in f13.BLOCKS}
            print(" ", v, blocks, "U(1)'", rep["extra_u1"], "a", rep["a"], "b", rep.get("b"),
                  "c", rep.get("c"), rep.get("yuk"), flush=True)
        result[name] = {"status": status, "unions": res, "evals": evals}
    print(f"done ({time.time() - t0:.0f} s)")
    if out:
        with open(out, "wb") as f:
            pickle.dump(result, f)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))

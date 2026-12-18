"""Front A-29 (R2240-R2247): the 3-cycle of E6 blocks in N(E6^4) in the exact modular engine.

Runs (1) the 'outer' case (c = -w(4A1), no shift: F4 at level 3 x SU(3)_1, vector-like),
(2) the level-matching scan of the 'inner' case (c of class 2A1; Lepowsky lift of order 12 fixed
by the lift characters and h = lam'/12 + mu/6), (3) the inner model with mu = GOOD_MU: closure,
N, tachyons, sector table, gauge bosons by norm, SU(6) x SU(2) family reading, the untwisted
adjoint and the U(1) anomaly tensors, (4) a few other shift classes (census fingerprints).
About 1-4 minutes per model with one CPU.
Usage: PYTHONPATH=src python scripts/front_a29_models.py [--census N]
"""
import sys

import numpy as np

from strings4d import front_a3 as fa
from strings4d import front_a29 as P


def fingerprint(orb, spec):
    return (str(fa.supersymmetries(orb, spec)), fa.sector_table(orb, spec),
            sum(sum(c.values()) for c in fa.gauge_bosons(spec).values()))


def main():
    outer = P.exact_cycle_model("outer")
    print("outer: closure", f"{outer.closure_defect():.1e}", flush=True)
    spec = fa.spectrum(outer)
    print("  N =", fa.supersymmetries(outer, spec), " tachyons =", fa.tachyons(outer))
    print("  sectors:", fa.sector_table(outer, spec))
    print("  gauge (norm, pL^2/2): count", dict(P.gauge_norm_counts(outer, spec)), flush=True)

    base = P.exact_cycle_model("inner")
    print("inner, no shift: lift obstruction m =", P.lift_obstruction(base)[0],
          " closure", f"{base.closure_defect():.1f}")
    print("  lift characters:", P.lift_characters(base))
    print("  level matching scan:", P.level_matching_scan(base), flush=True)

    orb = P.inner_model()
    print("inner mu =", P.GOOD_MU, ": closure", f"{orb.closure_defect():.1e}", flush=True)
    spec = fa.spectrum(orb)
    print("  N =", fa.supersymmetries(orb, spec), " tachyons =", fa.tachyons(orb))
    print("  sectors:", fa.sector_table(orb, spec))
    print("  gauge (norm, pL^2/2): count", dict(P.gauge_norm_counts(orb, spec)))
    fam = P.family_reading(orb, spec)
    print("  family reading:", {k: v for k, v in fam.items() if k != "rows"})
    print("  untwisted non-gaugino fermions (root-charged, neutral) per r:",
          P.adjoint_count(orb, spec))
    cub, lin = fa.anomaly_tensors(fa.weyl_fermions(spec))
    print("  anomaly tensors (cubic, linear):", dict(cub), dict(lin), flush=True)

    n = int(sys.argv[sys.argv.index("--census") + 1]) if "--census" in sys.argv else 0
    if n:
        rng = np.random.default_rng(7)
        mus = [tuple(int(x) for x in m) for m in
               np.array(list(np.ndindex(*(6,) * 6)))[rng.permutation(6 ** 6)]]
        seen = 0
        for mu in mus:
            o = P.shifted(base, mu)
            if o.closure_defect([(1, 0), (2, 1), (3, 1), (4, 1)]) > 1e-6:
                continue
            sp_ = fa.spectrum(o)
            print("  census", mu, fingerprint(o, sp_), flush=True)
            seen += 1
            if seen >= n:
                break


if __name__ == "__main__":
    main()

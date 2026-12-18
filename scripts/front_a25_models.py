"""Front A-25 (R2142, R2145): the E8^3 block-swap models in the exact modular engine.

Runs the 6A-shaped swap (no shift), the c = 1 swap without shift (rejected: closure defect and
non-integral projections) and the two minimal shifted c = 1 swaps 'A' and 'B', and prints closure,
N, tachyons, sector table and the level-2 read-out of front_a25.gauge_and_chiral_summary.
About 3 minutes per model with one CPU. Usage: PYTHONPATH=src python scripts/front_a25_models.py
"""
from strings4d import front_a3 as fa
from strings4d import front_a25 as P


def report(name, orb):
    d = orb.closure_defect()
    print(f"{name}: closure defect {d:.2e}", flush=True)
    try:
        spec = fa.spectrum(orb)
    except AssertionError as ex:
        print(f"  projection not integral: {str(ex)[:120]}")
        return
    print("  N =", fa.supersymmetries(orb, spec), " tachyons =", fa.tachyons(orb))
    print("  sectors (fermions, net chiral, vectors):", fa.sector_table(orb, spec))
    print("  ", P.gauge_and_chiral_summary(orb, spec), flush=True)


if __name__ == "__main__":
    report("6A swap, no shift", P.exact_swap_model())
    q = P.a2_quadruple()
    report("c = 1 swap, no shift", P.exact_swap_model(None, [], q[:2]))
    for k in "AB":
        report(f"c = 1 swap, shift {k}", P.c1_model(k))

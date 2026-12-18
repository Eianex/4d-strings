#!/usr/bin/env python3
"""Front A-26 (notes/front-a-26.md): print the hidden-centre lock of E8^3(a), the D10E7^2(a)
chain and the Lambda_h table. About 3 min with one CPU."""
from strings4d import front_a26 as Z


def main() -> None:
    print("E8^3(a), reading (1, 2):")
    for r in Z.e8a_lock(1, 2):
        print(f"  k_Y = {r['kY']}: class {r['class']}, {r['n_frac']} fractional, "
              f"violations {r['violations']}")
    from strings4d import front_a20 as H
    for key in ("E8^3/a", "D10E7^2/a"):
        print(key, "sum of T per factor (full massless spectrum):", Z.hidden_sum_t(H.model(key)))
    print("D10E7^2(a), hypercharges passing the breaking filter:")
    for r in Z.d10_chain():
        print("  ", r)
    print("Lambda_h (GeV), alpha_string^-1 = 24:")
    for (n, s), lam in Z.lambda_table().items():
        print(f"  n = {n:2d} doublets, {'SUSY' if s else 'no SUSY'}: {lam}"
              + (f"  [{Z.susy_su2_phase(n)}]" if s else ""))


if __name__ == "__main__":
    main()

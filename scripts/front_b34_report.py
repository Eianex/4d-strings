"""Front B-34 report (notes/front-b-34.md, R1740-R1747): the Bakalov-Kac ground-state data, the
support tests, the integrality constants and the twelve-sector spectrum of G = <theta> x
<theta^3_L> for both discrete torsions. About 6 minutes with one CPU.

    PYTHONPATH=src python scripts/front_b34_report.py          # summary (uses EPS1, EPS3)
    PYTHONPATH=src python scripts/front_b34_report.py --full   # + the scan that finds them
                                                                #   (about 60 min more)
"""

import sys

from strings4d import front_a3 as fa
from strings4d import front_b34 as m


def main(full: bool = False) -> None:
    for a in (1, 3):
        td = m.twist_data(a)
        print(f"R1740 a={a}:", {k: td[k] for k in ("lift_exists", "well_defined", "symmetric",
                                                 "half_integral", "l0_index", "defect2")},
              "refinements:", len(td["eps"]))
    print("R1740 fixed points:", m.fixed_points_untouched())
    sc = m.support_scan()
    print("R1741 single support test (a=1):",
          sorted(v for v in sc.values() if v[1] == 0), "fail:", sum(v[1] > 0 for v in sc.values()))
    print("R1741 orbit support EPS1:", m.orbit_support(1, m.EPS1))
    print("R1741 orbit support EPS3:", m.orbit_support(3, m.EPS3), m.support_test3(m.EPS3))
    if full:
        print("R1741/R1742 full solution scan:", m.solution())
    for t, (j1, j3) in m.TORSIONS.items():
        sp_ = m.model(t)
        print(f"== torsion {t}: c1 = e(2 pi i {j1}/12), c3 = e(2 pi i {j3}/12)")
        for g, v in m.chirality_table(sp_).items():
            print("  ", m.element_name(g), v)
        print("   pairs:", {m.element_name(g): v for g, v in m.pair_chirality(sp_).items()})
        print("   U(1)^6 anomaly:", m.u1_anomaly(sp_))
        print("   fixed-point triplets (double counted):", m.fixed_point_anomaly(sp_))
        print("   net chiral states:", sum(fa.net_chiral(m.weyl(sp_)).values()))
        print("   Yukawa:", m.yukawa_channels(sp_))


if __name__ == "__main__":
    main("--full" in sys.argv)

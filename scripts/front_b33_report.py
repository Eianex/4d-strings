"""Front B-33 report (notes/front-b-33.md, R1730-R1736): prints the involution census, the checks
of k = theta^3_L, the theta^2 sector under Z6 and under Z6 x Z2, the naive-seed test and the Yukawa
data. About 5 minutes with one CPU. Run: PYTHONPATH=src python scripts/front_b33_report.py"""

from strings4d import front_b12 as f12
from strings4d import front_b33 as m


def main() -> None:
    print("R1730 census:", m.involution_census())
    print("R1731 k checks:", m.k_checks())
    print("R1731 closure <theta k>, <theta^2 k>:", m.engine(1).closure_defect(),
          m.engine(2).closure_defect())
    print("R1732 theta^2 under G:", m.chirality_summary(m.theta2_sector()))
    print("R1732 theta^2 under Z6:", m.chirality_summary(m.theta2_sector_z6()))
    print("R1734 naive seed:", m.seed_support_test())
    print("R1735 right-twist triples:", m.right_twist_triples())
    print("R1735 H-momentum (1, 2, 3):", f12.h_momentum_channels()[(1, 2, 3)])
    print("R1735 channels:", m.yukawa_channels())
    print("R1735 Heisenberg:", m.heisenberg_yukawa())


if __name__ == "__main__":
    main()

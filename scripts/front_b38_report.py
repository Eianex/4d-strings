"""Front B-38 report (notes/front-b-38.md, R1940-R1947): the Z6 x Z2 model of front-b-34 at the
enhanced points V_W and P*, both torsions. About 25 minutes with one CPU.

    PYTHONPATH=src python scripts/front_b38_report.py
"""

from strings4d import front_b34 as b34
from strings4d import front_b38 as m


def main() -> None:
    for name in ("V_W", "P*"):
        print(f"R1940 k fixes {name}:", m.k_fixes_point(m.POINTS[name]))
        for t in ("+", "-"):
            d = m.point_data(name, t)
            spec = d["spec"]
            print(f"== {name}, torsion {t}")
            print("   R1940 support:", d["support1"], d["support3"])
            for g, v in m.census(spec).items():
                print("  ", g, v)
            print("   vectors:", {k: (sum(c.values()), sum(n for q, n in c.items() if any(q)))
                                  for k, c in m.vectors(spec).items()})
            print("   U(1)^6 anomaly:", m.u1_anomaly(name, t))
            print("   untwisted root phases:", m.untwisted_root_phases(spec))
            print("   fixed-point anomaly (double counted):", b34.fixed_point_anomaly(spec))
            for k, v in m.multiplet_report(name, t).items():
                print("   pattern", k, v)
            print("   pattern third_L:", m.patterns(m.third_left(spec), m.charged_weights(spec)))
            print("   Yukawa:", {k: v["channels"] for k, v in m.yukawa(name, t).items()})
            if name == "V_W" and t == "+":
                print("   su(3)_W-complete Yukawa:", m.w_invariant_yukawa(spec))


if __name__ == "__main__":
    main()

"""Front A-20 (R1900-R1905): the Standard-Model breaking filter on every three-family reading.

Builds the exact models (E8^3(a), E8^3(b), D10E7^2(a), the R1545 SO(10) models with D_1 = 36
and D_1 = 6 and the E6 model with D_1 = 12), runs front_a20.survey on every GUT reading (and
the trinification readings of D10E7^2(a)) and prints one line per reading and per
three-family hypercharge. About 15 minutes with one CPU.

Usage: PYTHONPATH=src python scripts/front_a20_filter.py [model keys...]
"""
import sys
import time

from strings4d import front_a20 as H

KEYS = ["E8^3/a", "E8^3/b", "D10E7^2/a", "SO10", "SO10b", "E6"]


def main(keys):
    for key in keys:
        t = time.time()
        md = H.model(key)
        print(f"# {key}: {[f[0] for f in md.grp.factors]}, {len(md.fields)} chiral superfields, "
              f"built in {time.time() - t:.0f} s", flush=True)
        for name, rd in H.readings(md, trinification=key.startswith("D10")).items():
            sv = H.survey(md, rd)
            print(f"  {name}: stage A D={sv['A_D']} D+F={sv['A_DF']}, "
                  f"{len(sv['Y'])} three-family Y", flush=True)
            for y in sv["Y"]:
                print(f"    kY={y['kY']:.4f} stuck={y['stuck']} leak={y['leak']:.4f} "
                      f"frac={y['frac']} B: D={y['B_D']} D+F={y['B_DF']} "
                      f"sectors={y['support_sectors']}", flush=True)


if __name__ == "__main__":
    main(sys.argv[1:] or KEYS)

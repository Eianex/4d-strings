"""One-loop stability at the origin of one Z6-I model without supersymmetry, all steps in order
(task z6i-su4). ROW = "3" (data/e6_z6i_class.json) or "Y169" (data/e6_z6i_yukawa_orders.json).

1. e6_z6i_su4 build        spectrum of the 12 sectors, anomalies, frames          about 1 min
2. verify_z6i_su4          second method for the spectrum                         about 1 min
3. e6_z6i_poles            D-terms, vacuum energy                                 about 6 min
4. verify_z6i_masses       covariance of the two-point functions                  about 10 min
5. e6_z6i_masses           six groups of sectors, 23 points of tau each: 3.5 h for row 3; the time grows
                           with len(Setup(ROW).reps): 62208 for row 3, 248832 for Y169, 559872 for
                           Y114 (about 4 and 9 times longer)
6. e6_z6i_vacuum           table, flat directions (first frame)                   seconds
One process, under 4 GB; step 5 keeps every point, so an interrupted run goes on where it was.
Run: OPENBLAS_NUM_THREADS=1 PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE ROW
"""

import subprocess
import sys
from pathlib import Path

GROUPS = ("0.0", "1.0", "1.1", "2.0", "3.0", "3.1")
TMP = Path("/tmp/z6i-su4")


def main(row):
    here = Path(__file__).parent
    TMP.mkdir(exist_ok=True)

    def run(name, *args):
        subprocess.run([sys.executable, str(here / f"{name}.py"), *args], check=True)
    if not (TMP / f"q{row}.pkl").exists():
        run("e6_z6i_su4", "build", row)
        run("verify_z6i_su4", row)
    if not (TMP / f"pole{row}.pkl").exists():
        run("e6_z6i_poles", row)
        run("verify_z6i_masses", row, *GROUPS)
    for g in GROUPS:
        if not (TMP / f"G{row}_{g}.fields").exists():
            run("e6_z6i_masses", row, g)
    run("e6_z6i_vacuum", row, "0", str(TMP / f"masses{row}.json"))


if __name__ == "__main__":
    main(sys.argv[1])

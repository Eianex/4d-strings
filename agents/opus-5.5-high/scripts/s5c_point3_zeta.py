"""S5c, points 1 to 3: every zeta_ij / kappa^2 among the vevs and between them and the matter.

Same integral as s5c-joint (class Kahler of e6_s5c_kahler): this only fills a table with it, for
s5c_point3_vacuum. Independent values of the two own terms that matter: s5c_point3_self.
Run: python FILE TORUS.pkl K [N]    K = 1, 2, 3 writes data/s5c_point3_zeta.json;
     with N, only the first N entries, compared with the saved ones.
"""

import json
import math
import sys
from pathlib import Path

import e6_charm_s5c as cc
import e6_large_torus_s5c as lt
import e6_six_couplings as six
import numpy as np
from e6_s5c_kahler import Kahler

DATA = Path(__file__).resolve().parents[1] / "data"
OUT = DATA / "s5c_point3_zeta.json"
MATTER = {"Q132": 132, "u155": 155, "Hu": 107, "Q128": 128, "u157": 157, "d171": 171,
          "Hd204": 204, "L119": 119, "e201": 201}


def table(torus, k):
    """(row, column, zeta / kappa^2, closure of the four-point function)."""
    row = json.loads((DATA / "e6_s5c_joint.json").read_text())[f"candidate {k}"]
    on, t = row["verdict"]["supports"], six.Family(torus).t
    p = lt.boost(cc.boost(np.array(row["z"][0]) + 1j * np.array(row["z"][1])))
    rows = [(f"s{i}", six.SING[i]) for i in on] + list(MATTER.items())
    for a, (name, i) in enumerate(rows):
        for j in on[a:] if a < len(on) else on:
            pair = Kahler(t, *sorted((i, six.SING[j])))
            yield name, str(j), (2 if pair.same else 1) + pair.value(p)["C"] / math.pi, pair.closure


def main(torus, k, stop=None):
    saved = json.loads(OUT.read_text())
    old, new = saved.get(f"zeta / kappa^2 at point {k}", {}), {}
    for n, (name, j, zeta, closure) in enumerate(table(torus, k)):
        if stop and n >= int(stop):
            return
        new.setdefault(name, {})[j] = round(zeta, 5)
        print(name, j, round(zeta, 5), old.get(name, {}).get(j), f"{closure:.1e}", flush=True)
    saved[f"zeta / kappa^2 at point {k}"] = new
    OUT.write_text(json.dumps(saved, indent=0) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])

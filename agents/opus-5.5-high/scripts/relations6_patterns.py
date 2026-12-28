# ruff: noqa: E501
r"""Index nu of the pairs with mass from K against the stored miss of the forces (task relations-6; data/relations3_table.json, computed before nu was defined; masses of the other pairs free above 0.01 or 1e-4 of M_s).

nu = n_Q + n_d + 4 n_8 - n_L - n_e - n_W (u: 0).  Anomalies with t of order 3 ask nu = 1 mod 3; forces with J of order one ask nu = 1.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE   (data/relations6_patterns.json)
"""

import json
from collections import defaultdict

import numpy as np
from relations6 import DATA

K = {"Q": 1, "u": 0, "d": 1, "L": -1, "e": -1, "W": -1, "8": 4, "octet": 4, "(0, 0, 2, 0)": -1, "(1, 1, 0, 0)": 4}


def main():
    rows = json.loads((DATA / "relations3_table.json").read_text())["rows"]
    by, bad = defaultdict(list), 0
    for r in rows:
        for p, v in (r.get("patterns") or {}).items():
            n = {k: int(z) for k, z in json.loads(p).items()}
            nu = sum(K[k] * z for k, z in n.items())
            bad += (nu - 1) % 3 != 0
            if "miss above 0.01, 1e-4" in v:
                by[p, nu].append(v["miss above 0.01, 1e-4"])
    out = {"note": __doc__, "rows": len(rows), "patterns that break nu = 1 mod 3": bad, "table": []}
    for (p, nu), v in sorted(by.items(), key=lambda z: z[0][1]):
        v = np.array(v, float)
        out["table"].append({"pairs from K": p, "nu": nu, "contents": len(v), "miss, masses above 0.01: least, median, largest": [float(v[:, 0].min()), float(np.median(v[:, 0])), float(v[:, 0].max())], "above 1e-4": [float(v[:, 1].min()), float(np.median(v[:, 1])), float(v[:, 1].max())]})
        print(out["table"][-1])
    print("break", bad)
    (DATA / "relations6_patterns.json").write_text(json.dumps(out, indent=0))


if __name__ == "__main__":
    main()

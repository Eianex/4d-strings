"""Collects the numbers of task z6i-stability in data/e6_z6i_stability.json.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE SCAN     (SCAN from e6_z6i_allr scan)
"""

import json
import re
import sys
from pathlib import Path

import e6_z6i_filter as fi
import e6_z6i_free as fr
import e6_z6i_quick as qu
import numpy as np


def main(scan):
    good = [i for i, m in enumerate(json.loads(fr.DATA.read_text())["models"])
            if any(x["pass"] for x in m["readings"])]
    masses = {}
    for f in sorted(qu.TMP.glob("K*.json")):
        d = json.loads(f.read_text())
        if len(d["values"]) < 4 or not d["fields"]:
            continue
        m = qu.W4 @ np.array([d["values"][str(i)] for i in qu.NODES])
        row, group = re.match(r"K(.*)_(.*)", f.stem).groups()
        masses[f"{row} {group}"] = [[round(float(t), 2), np.round(o["r"], 4).tolist(),
                                     np.round(o["x"], 5).tolist(), o["n"]]
                                    for o, t in zip(d["fields"], m, strict=True)]
    slopes = {}
    for k, v in json.loads(Path(scan).read_text()).items():
        slopes[k] = {"pass": int(k) in good, "readings": [
            {"neutral": x[0], "cubic terms": x[1], "in no cubic": x[2], "slope": x[3],
             "slope, errors against": x[4], "slope, no cubic": x[5],
             "slope, no cubic, errors against": x[6],
             "direction": [t[:5] for t in x[7][0]] if x[7] else []} for x in v]}
    out = {"note": "Units g_a^2 M_s^2/(48 pi^2). masses: smooth part, H-momentum r, charge, "
           "copies; rows of e6_z6i_yukawa_orders.json (Y) and 3 of e6_z6i_class.json. slopes: "
           "D-flat neutral directions; direction = [weight, sector, total, smooth, error].",
           "fit": fi.FIT, "rms": fi.RMS, "masses": masses, "slopes": slopes}
    p = fr.DATA.with_name("e6_z6i_stability.json")
    p.write_text(json.dumps(out, separators=(",", ":")) + "\n")
    print(p, p.stat().st_size, len(slopes), len(masses))


if __name__ == "__main__":
    main(sys.argv[1])

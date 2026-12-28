# ruff: noqa: E501
"""Compact table of the task origin-25 from the pickles of the scans.  Run: python FILE DIR OUT.json"""
import json
import pathlib
import pickle
import re
import sys

import numpy as np

d, out = pathlib.Path(sys.argv[1]), {}
for k in ("quarter", "quarter2", "sixth", "sixth2", "third", "fifth"):
    out[k] = [{"niemeier": x[1], "left": x[2].strip(), "order": x[3], "angles": x[4], "shifts": x[6], "clean_in_generating_sectors": len(x[9])} for x in pickle.loads((d / f"{k}.pkl").read_bytes())]
for k in ("quarter", "sixth", "sixth2", "third_h"):
    f = d / (f"{k}_left.pkl" if k != "third_h" else f"{k}.pkl")
    out[f"{k}_undecided"] = [{"niemeier": x[1], "left": x[2].strip(), "angles": x[4], "sectors": x[7], "norm1_left": x[8], "shift": np.round(x[6], 6).tolist()} for x in pickle.loads(f.read_bytes())]
for k in ("quarter", "sixth", "sixth2"):
    out[f"{k}_kept_tachyons"] = re.findall(r"kept by g: (\{.*?\})", (d / f"abs_{k}.new.log").read_text())
out["third_kept_tachyons"] = re.findall(r"kept by g: (\{.*?\})", (d / "abs3.log").read_text())
out["prime"] = [x for p in (7, 11, 13, 17, 19) for x in (d / f"p{p}.log").read_text().splitlines() if x.startswith(f"{p} |")]
out["escape"] = {"trace_best": -346.6, "trace_bound": [-160.3, -171.2, -208.9], "bound_points": [8, 10, 18], "room": 1.0787}
pathlib.Path(sys.argv[2]).write_text(json.dumps(out, indent=0))

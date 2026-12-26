# ruff: noqa: E501
"""lr-check: numerical size of the d pair of 0:2:1 that needs the small vev v_R: median lightest singular value for common eps and small N, N'.
Run: python FILE SETS.json"""

import json
import sys

import lr_check_fields as lf
import lr_check_vacuum as lv
import numpy as np

m = lf.Model("0:2:1")
s = json.load(open(sys.argv[1], encoding="utf8"))["0:2:1"]["sets"][0]
v = lv.Vacuum(m, s)
v.prepare([v.find(s[k])[0] for k in ("N (other small vev, neutral member of its doublet)", "N' (its neutral partner)")])
v.tables(3)
nv = len(v.vevs)
ca, cb = [c for c in m.comp if c["name"] == "d"], [c for c in m.comp if c["name"] == "db"]
ts = [(i, j, t) for i, p in enumerate(ca) for j, r in enumerate(cb) for k in range(1, 6) for t in v.terms(p, r, k)]
print("terms with N or N':", [(ca[i]["id"], cb[j]["id"], t) for i, j, t in ts if max(t) >= nv][:12])
rng = np.random.default_rng(1)
for eps in (0.05, 0.1, 0.2, 0.5):
    z = []
    for _ in range(200):
        val = np.array([eps] * nv + [1e-9] * 2)
        a = np.zeros((len(ca), len(cb)), complex)
        for i, j, t in ts:
            a[i, j] += 3 ** rng.uniform(-1, 1) * np.exp(2j * np.pi * rng.random()) * np.prod(val[list(t)])
        z.append(np.linalg.svd(a, compute_uv=False))
    med = np.median(np.array(z), 0)
    print("eps", eps, "median masses / unit", [f"{x:.1e}" for x in med], "| the light one = v_R x", f"{med[-1] / 1e-9:.1e}", "power of eps", round(float(np.log(med[-1] / 1e-9) / np.log(eps)), 2))

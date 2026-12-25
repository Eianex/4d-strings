# ruff: noqa: E501
"""Medians over random higher coefficients of the solved vacuum of content 28 (a2cubed-28).

Each draw is one solution F = D = 0 (terms of W up to degree KW, cubic moduli exact, the rest random of modulus 0.5 to
1.5). Prints 16 %, 50 % and 84 % points; units M_s, Yukawas in units of g_st (times sqrt2 for units of g).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE "[positions]" KW KM DRAWS
"""

import json
import sys

import a2cubed_rules as ru
import a2cubed_solve as so
import numpy as np


def main(on, kw=6, km=7, draws=30):
    r = so.solve(json.loads(on), kw, km, draws)
    top = [max(x["|v|"]) for x in r]
    out = {"draws": int(draws), "solved": len(r), "largest residual": max(x["residual"] for x in r),
           "largest |v|": np.quantile(top, [0, 0.5, 1]).round(3).tolist(), "with all |v| <= 0.3": sum(t <= 0.3 for t in top),
           "least weight of H_u(121)": min(x["light H_u"][121] for x in r)}
    q = {k: np.array([x[k] for x in r]) for k in ("H H", "h l", "D d", "E e", "six", "W3", "up", "down", "lepton")}
    q["even triplets"] = np.array([x["exchange"]["their masses"] for x in r])
    q["QQQL exchange"] = np.array([[x["exchange"]["QQQL all"], x["exchange"]["QQQL without the top doublet"]] for x in r])
    for k, x in q.items():
        out[k] = [[float(f"{z:.2g}") for z in y] for y in np.quantile(x, [0.16, 0.5, 0.84], axis=0).T]
    for k, x in out.items():
        print(k, x)
    p = ru.DATA / "a2cubed_28_statistics.json"
    old = json.loads(p.read_text()) if p.exists() else {}
    old[f"{on} KW {kw} KM {km}"] = out
    p.write_text(json.dumps(old, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])

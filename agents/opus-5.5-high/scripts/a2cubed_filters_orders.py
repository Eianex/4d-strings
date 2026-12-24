# ruff: noqa: E501
"""Orders of masses, mu and Yukawas for a set found by a2cubed_filters_protect.py, with the rules of a2cubed_51_check_rules.py
(function `run` of a2cubed_16_18_light.py; phases come from the second code). Lower bounds: coefficients are random.
Run: python FILE KEY PROTECT.json INDEX KMAX
"""

import ast
import json
import sys

import a2cubed_16_18_light as li
import a2cubed_51_check_rules as ru
import mpmath as mp


def main(key, src, i, k):
    mp.mp.dps = 120
    c = ru.Content(ru.DATA / f"a2cubed_{key}_fields.json")
    s = json.load(open(src, encoding="utf8"))["sets"][int(i)]
    x = {ast.literal_eval(a): b for a, b in s["phases"].items()}
    comps = [c.neutral[tuple(z)] for z in s["set"]]
    res = {"key": key, "index": int(i), "H_u": s["H_u"], "vevs": len(comps), "lack at every order": s["lack"], "K": int(k)}
    res |= li.run(c, x, 0, s["p"], comps, int(k), x[tuple(s["H_u"])])
    for a, b in res.items():
        print(a, ":", b, flush=True)
    p = ru.DATA / "a2cubed_filters_light.json"
    old = json.loads(p.read_text()) if p.exists() else {}
    old[f"{key}, protected set {i}, K = {k}"] = res
    p.write_text(json.dumps(old, default=str, separators=(",", ":")).replace('},"', '},\n"') + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])

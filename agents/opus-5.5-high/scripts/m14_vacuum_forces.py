# ruff: noqa: E501
"""Least force miss of M14 for the assignments of R8261, the pairs that weigh only through K kept at the scale of the superpartners (task m14-vacuum).

One loop, k = (2, 2, 10/3), no thresholds.  Pairs from K between m_S / 10 and 10 m_S; the others between the floor and one string scale, chosen at their best values.
Run: python FILE OUT.json
"""

import json
import sys

import top_recheck_m14_forces as mf

PAIRS = {"e": 2, "L": 3, "Q": 3, "d": 6}
CASES = {"61, every pair in W": {}, "61, 2 L from K": {"L": 2}, "61, 1 L and 1 e from K": {"L": 1, "e": 1}, "69, 2Q 2d 1e 2L from K": {"Q": 2, "d": 2, "e": 1, "L": 2}, "69, 2Q 2d 3L from K": {"Q": 2, "d": 2, "L": 3}, "21 vevs, 1L 2d from K": {"L": 1, "d": 2}}


def main(out):
    res = {}
    for name, k in CASES.items():
        for low in (1e-2, 1e-3, 1e-4):
            o = {}
            for ms in (3e3, 1e5, 1e7, 1e9, 1e10, 1e11, 5e11):
                rows = [r for t, n in PAIRS.items() for r in [(t, max(999.0, ms / 10), ms * 10)] * k.get(t, 0) + [(t, low, 1.0)] * (n - k.get(t, 0))]
                z = mf.best(rows, ms)
                o[f"{ms:.0e}"] = [z[0], z[2]]
            res[f"{name}, floor {low}"] = o
            print(name, low, o, flush=True)
    with open(out, "w") as f:
        json.dump({"note": "m_S in GeV -> [least miss, 1/alpha of the string]", **res}, f)


if __name__ == "__main__":
    main(*sys.argv[1:])

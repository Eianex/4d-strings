# ruff: noqa: E501
r"""Forces at a stored zero of M6 with its own extra pairs (task relations-2): one loop, superpartners at m_S, mean of the drawn masses as stored.

1/alpha_i(string scale) = measured value run up with the Standard Model to m_S, then with three families and two Higgs doublets, minus (Delta b_i / 2 pi) ln(scale / m) for every extra pair of mass m.
At levels (1, 1, 5/3) the three numbers have to agree; string thresholds are not included.
Run: python FILE POINT.json OUT.json
"""

import json
import sys

import numpy as np

DB = {"(0, 0, 0, -6)": (6 / 5, 0, 0), "(0, 0, 1, -3)": (3 / 5, 1, 0), "(0, 1, 0, -2)": (2 / 5, 0, 1), "(0, 0, 2, 0)": (0, 2, 0)}          # e, L, d with their conjugates, weak triplet
MZ, INV = 91.19, np.array([59.01, 29.59, 1 / 0.118])


def up(pairs, scale=5e17, ms=3e3):
    """pairs: {kind: masses in units of the scale}."""
    a = INV - np.array([41 / 10, -19 / 6, -7]) / (2 * np.pi) * np.log(ms / MZ) - np.array([33 / 5, 1, -3]) / (2 * np.pi) * np.log(scale / ms)
    for k, m in pairs.items():
        a = a - np.array(DB[k]) / (2 * np.pi) * sum(np.log(1 / max(x, ms / scale)) for x in m if x < 1)
    return a


def main(point, out):
    rows = []
    for p in json.load(open(point))["points"]:
        m = {k: v[0] for k, v in p["masses and Yukawas (string units)"].items() if k in DB}
        for ms in (3e3, 1e9):
            a = up(m, ms=ms)
            rows.append({"draw": p["draw"], "m_S": ms, "1/alpha_1, 1/alpha_2, 1/alpha_3 at 5e17 GeV": a.round(1).tolist(), "spread": round(float(a.max() - a.min()), 1), "the same without extra pairs": up({}, ms=ms).round(1).tolist()})
            print(rows[-1])
    json.dump(rows, open(out, "w"), indent=1)


if __name__ == "__main__":
    main(*sys.argv[1:])

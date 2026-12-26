# ruff: noqa: E501
"""One eps for everything (a2cubed-51, content 27): forces, mu = eps^N / sqrt(alpha') and Yukawa orders with the SAME eps.

eps is bounded by mu <= max(m_S, 1e4 GeV). Colour pairs may be light: exact baryon triality forbids every Delta B = 1 process.
Least number of masses put by hand, scalars exact (S = min(F, log(M_s / m_S))). Run: python FILE ORDERS.json N_MU [NAME]
"""

import json
import sys

import a2cubed_51_forces as fo
import numpy as np


def main(path, order, *names):
    n = int(order)
    for name, od in json.load(open(path, encoding="utf8")).items():
        if names and name not in names:
            continue
        for m_s in (1e3, 1e5, 1e7, 1e10, 1e12):
            top = (max(m_s, 1e4) / (2.31 * 5.27e17)) ** (1 / n)
            top = min(top, 0.5)
            for floor in (1e4, 1e11):
                kw = {"colour": floor, "other": 1e3, "eps": (0.01, top), "grid": np.arange(5.5, 25, 1.0), "exact": True}
                a, b = fo.chosen(od, m_s, cap=0, **kw), fo.chosen(od, m_s, **kw)
                print(f"{name} | m_S {m_s:.0e} eps <= {top:.3f} colour >= {floor:.0e} | none by hand: miss {a and a[1]['miss']} | least by hand {b and b[0][0]} {b and b[1]}", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])

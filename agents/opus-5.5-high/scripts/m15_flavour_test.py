# ruff: noqa: E501
r"""Targeted test of m15-flavour: the orders fixed by the charges, the rule for a light b, the neutrino's order, and the stored best points evaluated again (D = 0, and every quantity).

Run: python FILE LABELS.pkl TERMS.pkl DATA.json      (labels: m15_labels.py; terms: m15_flavour_terms.py)
"""

import json
import sys

import m15_flavour as mf
import m15_flavour_check as mc
import m15_flavour_rules as mr
import mpmath as mp
import numpy as np


def main(_labels, terms, data):
    d = mf.Data(terms)
    assert (d.n, len(d.N), len(d.q)) == (51, 47, 14)
    o = mr.orders(d)
    assert o["up"] == [1, 2, 5] and o["down"] == [0, 0, 2] and o["lepton"] == [0, 2, 3], o
    r = mr.light_b(d, 60, 1)
    assert r["least gap of the logarithms"] > -0.1 and r["cases with y_b < 0.03 g"]["neither"] == 0, r
    a, b = (mf.Program(d, np.full(d.n, np.log(v)), ("nu",), 0.1).out["neutrino, eV"] for v in (0.05, 0.1))
    assert abs(np.log(a / b) / np.log(2) - 4) < 0.01                            # m_nu goes as v^-4
    for p in json.load(open(data))["points"]:
        x = np.array([p["l"][k] for k in d.names])
        assert np.abs(d.q @ np.exp(2 * x) - d.d0).max() < 1e-5, p["name"]
        v = mf.value(d, x, p["demands"], slack=5)
        assert abs(v[0] - p["violation"]) < 0.02, (p["name"], v[0], p["violation"])
        if "forces" in p["demands"] and "cb" in p["demands"]:                   # the size of V_cb against matrices with numbers of order one
            with mp.workdps(60):
                r = np.median([np.log(mc.draw(d, x, k)["CKM: cb, ub, td"][0]) for k in range(5)])
            assert abs(r - np.log(p["values"]["CKM: cb, ub, td"][0])) < np.log(5), p["name"]
    print("ok")


if __name__ == "__main__":
    main(*sys.argv[1:])

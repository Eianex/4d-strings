# ruff: noqa: E501
"""Least number of values of M43 for every choice of hidden groups kept whole (few_values_ilp.py).  Run: python FILE OUT.json WINDOW.json"""
import json
import sys

from few_values_ilp import Few
from guarded_build_sets import Fields
from m43_proton import String

if __name__ == "__main__":
    S, out = String(sys.argv[2]), []
    for whole in ((1, 4), (4,), (1,), (2,), ()):                           # numbers of M.al: 1, 2 the two hidden SU(3), 4 the SO(8)
        for deg in (3, 4):
            z = Few(S.M, Fields(S.M, S.odd), S.odd, whole, deg=deg, off=S.kill).least(limit=60)
            out.append({"whole": whole, "degree of W": deg} | z)
            print(out[-1], flush=True)
            json.dump(out, open(sys.argv[1], "w"))

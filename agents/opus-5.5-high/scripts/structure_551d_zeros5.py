# ruff: noqa: E501
"""Run: python FILE X.pkl ZEROS.json OUT.json. Adds to the zeros file the degree-5 monomial whose computed coefficient is zero within its error."""
import json
import sys

import chosen_551d_solve as cs

d, m, p = cs.setup(sys.argv[1], 1, 1002, 10)
keys = [str(a) for a in d["keys"]]
z = json.load(open(sys.argv[2]))
row = [0] * len(keys)
for k in ("(0, 5)", "(56, 0)", "(69, 0)", "(123, 0)", "(131, 0)"):
    row[keys.index(k)] = 1
z["zero monomials (exponents of the 62 fields)"].append(row)
z["added by hand"] = "(0, 5) (56, 0) (69, 0) (123, 0) (131, 0): computed coefficient 0.0006 +- 0.0012 (zero within the error, not proven exact)"
json.dump(z, open(sys.argv[3], "w"))

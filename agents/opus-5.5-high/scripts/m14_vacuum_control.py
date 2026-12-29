# ruff: noqa: E501
"""Which condition stops the third Q pair of M14 in class 61: the programme of m14_vacuum_search.py with the conditions put on one by one (task m14-vacuum).

Run: python FILE LABELS.pkl CLASSES.pkl OUT.json
"""

import json
import pickle
import sys

import m14_vacuum_search as ms
import numpy as np


def main(labels, classes, out):
    with open(classes, "rb") as h:
        rec = pickle.load(h)[61]
    s = ms.Search(labels, 7, rec)
    s.strict, s.lead = False, 0
    s.setup(rec)
    rank, eq, mass, res = int(np.linalg.matrix_rank(s.ct.dq, tol=1e-7)), dict(s.eq), s.mass, []
    upto = lambda d: {k: v for k, v in eq.items() if v <= d}  # noqa: E731
    for name, e, must, t, count, only in (
        ("no F", {}, "Qde", 0.35, None, None), ("F to degree 3, balance", upto(3), "Qde", 0.35, None, None), ("F to degree 3, balance and count", upto(3), "Qde", 0.35, rank, None),
        ("F to degree 4, balance", upto(4), "Q", 0.35, None, "Q"), ("F to degree 4, balance and count", upto(4), "Q", 0.35, rank, "Q"), ("F to degree 5, balance", eq, "Q", 0.35, None, "Q"), ("F to degree 5, balance", eq, "Q", 1.0, None, "Q"),
        ("F to degree 5, balance", eq, "d", 0.35, None, "d"), ("F to degree 5, balance and count", eq, "d", 0.35, rank, "d")):
        s.eq, s.must, s.mass = e, set(must), {k: v for k, v in mass.items() if only is None or k in only}
        r = s.solve(-1, t, slack=99, seconds=100, count=count)
        res.append({"conditions": name, "every pair of": must, "largest vev": t, "result": {0: "set found", 1: "time", 2: "no set"}.get(s.status, str(s.status)), "vevs of the masses": r and r[2]})
        print(res[-1], flush=True)
    with open(out, "w") as f:
        json.dump(res, f)


if __name__ == "__main__":
    main(*sys.argv[1:])

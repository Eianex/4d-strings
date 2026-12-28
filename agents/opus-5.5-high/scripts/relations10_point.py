# ruff: noqa: E402, E501, I001
r"""1968DD53FF16 at its limit points without neutral products: F = D = 0 with the CALCULATED cubics and quartics, and what J does (task relations-10).

Problem of relations8_zero.py (one number per hidden invariant, the same in F and in the masses; exact zeros of the ordering rule to degree 8; the rest drawn with the law (g_st Lambda)^(k-3)) for this content.
Sets: S = 42 fields of data/relations9_isolated.json; HID = 46.0, 86.2, moved only by hidden gauge steps (needed for D of the hidden roots); T = the two off fields that nothing holds.
S = sum of w ln m over the heavy pairs (w = -1 Q, d; +1 L, e; 0 u), canonical fields: the heavy part of ln J.
"""

import json
import pickle
import sys

import relations8_zero as r8
import m1_m4_vacuum as mv
import numpy as np

DATA = r8.DATA
KEY = "1968DD53FF16"
W = r8.W
RANK = {"Q": 1, "u": 1, "d": 7, "L": 5, "e": 2}                             # heavy pairs with a mass from W
r8.KEY, r8.HIGH = KEY, DATA / f"relations10_{KEY}_coefficients.json"
mv.QUARTIC[KEY] = f"relations4_{KEY}_quartic.json"
r8.RANK = RANK
LABELS, FIELDS, CACHE = f"/tmp/relations-7/lab/L_{KEY}.pkl", "/tmp/relations-10/fields.pkl", "/tmp/relations-10/rule.json"
HID = ["46.0", "86.2"]


def sets():
    """[(names of the 42 fields, names of the two free off fields)]"""
    d = json.loads((DATA / "relations9_isolated.json").read_text())[KEY]
    c = mv.Model(LABELS).c
    z = pickle.load(open("/tmp/relations-10/zero.pkl", "rb"))               # names of the class-0 fields, in the order of relations9_lib.Case
    assert set(z) <= set(c.name)
    return [[z[k] for k in s["set"]] for s in d["42 fields, dimension 0 inside the set"]]


class Any(list):
    """A length that is not known before (relations8_zero asks for the number of equations)."""

    def __len__(self):
        return self.n


def problem(names, top, seed):
    old = r8.ez.problem

    def go(*a):
        p = old(*a)
        r8.INDEX["equations"].n = p.ne
        return p

    r8.INDEX, r8.ez.problem = {"vevs": names, "equations": Any()}, go
    try:
        return r8.Problem(LABELS, FIELDS, CACHE, top, seed)
    finally:
        r8.ez.problem = old

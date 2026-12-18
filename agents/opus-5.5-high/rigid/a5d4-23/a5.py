# ruff: noqa  (scratch)
"""Shared loader for A5^4D4 #23 (data of tests/test_rigid_census_vacua.py) with all vertices per charge."""
import os, sys, pickle, itertools, time
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from pathlib import Path
import sympy as sp
import strings4d.rigid_census_vacua as V
import strings4d.rigid_wl_three as T
HERE = Path(__file__).resolve().parent
PKL = Path(os.environ.get('CENSUS_PKL', '/tmp/census_pkl'))
VPKL = Path(os.environ.get('A5_PKL', '/tmp/claude-1001/-home-ubuntu--t3-worktrees-4d-strings-t3-2152202b-987e4ab0dcb4679a/fe043a7d-f366-43ed-aa03-d897c6f51312/scratchpad/pkl'))
def _v(xs): return tuple(Fr(x) for x in xs)
U23 = [0] * 5 + [3, 6, 9, 6, 3] + [0] * 5 + [3, 6, 9, 6, 3, 6, 6, 3, 3]
W23 = [0] * 5 + [-3, -6, -9, -6, -3] + [0] * 5 + [3, 0, -3, 0, 3, 0, 6, 3, 3]
A23 = (0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 2, 4, 2, 0, 3, 0, 0, 0, 0, 0, 0, 0)
E23 = (_v(["-1"] + ["0"] * 21), _v(["2", "-1"] + ["0"] * 20),
       _v("0 -1 1 0 1 0 0 0 0 4 0 -7 -2 -1 2 8 0 -6 0 0 -4 0".split()))
Y23 = _v("0 2/3 -1/6 0 -5/2 0 0 0 0 -1/2 0 5/2 0 -1/2 -4 -13 0 9 0 0 5 0".split())
S23 = [5, 14, 33, 37, 18, 29, 6]
W23_VEV = [3, 1, 3, 4, 3, 2, 2]

def load():
    cm = V.CensusModel("A5^4D4", U23, W23, A23)
    return cm

def all_vertices(cm):
    """{charge: [Vertex,...]} with every massless positive-helicity vertex (all right momenta)."""
    from strings4d.niemeier_a5d4_cubic import PhaseVertices
    left = cm.b1[:, :24]
    ph = PhaseVertices(cm.m, sp.Matrix([cm.a]) * left / 6)
    out = defaultdict(list)
    tw = {}
    for k in range(1, 6):
        for v in ph.matter_vertices(k):
            q = tuple(V._fr(x) for x in sp.Matrix([v.left]) * cm.m.form[:24, :24] * left.T)
            out[q].append(v); tw.setdefault(q, set()).add(k)
    return dict(out), tw

# ruff: noqa: E501, E741
r"""Flat directions and Higgs doublets of one string with integrated one-loop masses  (task nosusy-e6).   Run: python FILE MASSES.json GOOD.json"""
import itertools
import json
import sys

import numpy as np
from nosusy_e6_engine import Left
from nosusy_e6_masses import M6
from nosusy_e6_scan import orient
from nosusy_z3_class import algebra
from nosusy_z3_vacuum import orbit
from scipy.optimize import linprog

d = json.loads(open(sys.argv[1]).read())
V, rows = tuple(int(x) for x in d["V"].split(",")), d["rows"]
st = M6(Left("E6E6E6A2A2"), V).massless()
al = algebra(st["roots"])
W, F = [], []
for i, r in enumerate(rows):
    o = orbit(np.array(r["q"]), st["roots"])
    W += o
    F += [i] * len(o)
W, F = np.array(W), np.array(F)
m = np.array([r["smooth"] + r["pole"] for r in rows])
e = np.array([r["error"] for r in rows])
k = st["fe"][2][:, 0] > 0
p = st["fe"][1][k]
for x in (x for _, x in json.loads(open(sys.argv[2]).read()) if x["V"] == list(V)):
    c, a, Y = al[x["c"]][1], al[x["w"]][1], np.array(x["Y"])
    c, _ = orient(p, c, a)
    neutral = (np.abs(W @ np.vstack([c, a]).T).max(1) < .5) & (np.abs(W @ Y) < 1e-3)
    dbl = (np.abs(W @ c.T).max(1) < .5) & (np.abs(W @ a[0]) > .5) & (np.abs(np.abs(W @ Y) - .5) < 1e-3)
    col = np.abs(W @ c.T).max(1) > .5
    print("k_Y", x["kY"], "N_b - N_f", st["n"])
    for n, s in (("doublets", dbl), ("coloured", col), ("neutral", neutral)):
        print("  masses of", n, sorted({(int(i), round(float(m[i]), 1), round(float(e[i]), 1)) for i in F[s]}, key=lambda t: t[1]))
    for n, s in (("all fields", np.ones(len(W), bool)), ("only fields neutral under the Standard Model", neutral)):
        w, f = W[s], F[s]
        for shift in (0, 1):
            r = linprog((m + shift * e)[f], A_eq=np.vstack([w.T, np.ones(len(w))]), b_eq=np.r_[np.zeros(w.shape[1]), 1.], method="highs")
            if r.status:
                print("  ", n, "no direction with D = 0")
                break
            on = np.flatnonzero(r.x > 1e-8)
            cub = sum(int((np.abs(W + w[i] + w[j]).max(1) < 1e-4).sum()) for i, j in itertools.combinations_with_replacement(on, 2))
            print("  ", n, "slope", "(masses raised by one error)" if shift else "", round(float(r.fun), 1), "fields", f[on].tolist(), "weights", len(on), "cubic terms of W with two of them", cub)

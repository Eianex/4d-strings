# ruff: noqa: E501, E741
r"""M41 and M42 with the value that makes two families equal switched off  (task one-heavy-lowky, step 1)

For every class of matter (up, down, lepton) the values in front of the equal pair of leading terms are taken out, one after another, until the leading term is alone (e1 < e2) or absent up to three values, or D = 0 fails.
Everything else as in one_heavy_screen.py: all remaining even neutral fields that D = 0 lets on are on.
Run: python one_heavy_off.py HITS.json OUT.json
"""
import json
import sys

import numpy as np
from low_ky_orders import Light
from low_ky_pass import left
from m33_orders import Terms
from one_heavy_screen import MATTER, families
from sixth_lattices_parity import neutral_doublets, neutrinos
from sixth_lattices_tests import model
from sixth_susy_parity import Even, pairs, parities


class Off(Even):
    def __init__(self, M, odd, off):
        o = odd.copy()
        o[list(off)] = True                                             # Even takes the fields that are not odd
        super().__init__(M, o, [])


def leading(M, odd, on, n):
    """Values in front of the lowest terms of the class n: list of sets."""
    a, T = M.at, Terms(Light(M), on, 3)
    A, B, H = (a[k][odd[a[k]] == q] for k, q in zip(MATTER[n], (True, True, False), strict=True))
    for t in range(4):
        z = [m for x in A for y in B for h in H for m in T.coupled((int(x), int(y), int(h)), lo=t, top=t).get(t, [])]
        if z:
            return t, [set(m) for m in z]
    return None, []


def same(M, i):
    """All neutral fields with the left momentum of field i: D = 0 does not tell them apart."""
    return {int(j) for j in M.at["N"] if np.abs(M.P[i] - M.P[j]).max() < 1e-6}


def study(M, odd):
    off, out = set(), []
    for _ in range(10):
        v = Off(M, odd, off)
        if not len(v.p) or not v.solvable():
            out.append({"off": sorted(off), "D = 0": False})
            break
        v.prepare()
        on = [int(f) for q in v.i for f in v.kinds[q]]
        f = families(M, odd, on)
        g = {n: [x[0] for x in y.values()] for n, y in f.items()}
        out.append({"off": sorted(off), "D = 0": True, "Majorana": neutrinos(v, odd), "never massive": float(sum(x[3] for x in pairs(v, odd) + neutral_doublets(v, odd))), "U(1) on known matter": left(v)[1], "exponents": g})
        bad = [n for n, y in g.items() if y and not any(e[0] < e[1] for e in y)]
        new = set()
        for n in bad:
            t, z = leading(M, odd, on, n)
            if t:
                new |= set().union(*[same(M, i) for m in z for i in m])
        if not new - off:
            break
        off |= new
    return out


if __name__ == "__main__":
    res = []
    for d in json.load(open(sys.argv[1])):
        M = model("a4", d | {"y": np.array(d["y"]), "V": tuple(d["V"])})
        _, X, _ = parities(M)
        for m in d["models"]:
            r = {"V": d["V"], "z": m["z"], "steps": study(M, (X @ np.array(m["z"]) % 2).astype(bool))}
            res.append(r)
            print(d["V"], flush=True)
            for s in r["steps"]:
                print("   ", s, flush=True)
    json.dump(res, open(sys.argv[2], "w"), separators=(",", ":"))

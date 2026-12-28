# ruff: noqa: E501, E731, E741
r"""M1 = 551D40AD725A: the 324 pairs (g, k) of Z6 x Z3 (task origin-12, step 2).

For every pair: signature of the momenta fixed by both (sizes enter only through the right rank), and the graded count of massless fermions, with the three families followed:
nQ = net number of quark doublets (one weight of the colour triplet and of the weak doublet, hypercharge 1/6) that the pair contributes (before dividing by 18).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE [torsions]
"""
import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Fr

import a2cubed_engine as ae
import a2cubed_lattices as al
import numpy as np
import sympy as sp
from origin12_parent import DATA

from strings4d import front_a3 as fa

NAME = "551D40AD725A"


def fixed(m, g, k):
    n = m.A["a"].rows
    M = sp.Matrix.hstack(m.power(g) - sp.eye(n), m.power(k) - sp.eye(n))
    if not any(M):
        return 22, 6
    _, u, r = fa._int_row_reduce(M.tolist())
    b = np.array(sp.Matrix(u[r:]).tolist(), float)
    gr = b @ np.array((m.gram_l - m.gram_r).tolist(), float) @ b.T
    e = np.linalg.eigvalsh(gr)
    return int((e > 0).sum()), int((e < 0).sum())


def main():
    d = next(m for m in json.loads((DATA / "a2cubed_wide.json").read_text())["models"] if m["key"] == NAME)
    lat = list(al.cases().values())[int(d["case"])]
    h, s = np.array(d["432 h"]) / 432, np.array(d["432 s"]) / 432
    a, b, w, F = np.array(d["432 frame a, b, w, F"]) / 432
    y = F - (4 * a + 2 * b) / 3 - w
    for choice in map(int, sys.argv[1:] or [0, 1, 2]):
        m = ae.Model(lat, h, s, choice)
        fams, rows, tot, bad = defaultdict(complex), Counter(), defaultdict(complex), 0.0
        for g in ae.SECTORS:
            for k in ae.SECTORS:
                net = defaultdict(complex)
                for (ch, _, r), c in m.expand(g, k).items():
                    if abs(r[0]) == Fr(1, 2):
                        net[ch] += c * (1 if r[0] > 0 else -1)
                sg = fixed(m, g, k)
                top = max((abs(c) for c in net.values()), default=0)
                if sg[1]:
                    bad = max(bad, top)
                rows[(sg, top > 1e-9)] += 1
                if net:
                    q = ae.charges(m, list(net))
                    lab = np.round(np.stack([2 * lat.ip(q, a), 2 * lat.ip(q, b), 2 * lat.ip(q, w), 6 * lat.ip(q, y)], 1), 4)
                    one = lambda x, lab=lab: np.abs(lab - np.array(x)).max(1) < 1e-3
                    ok, cb = one((1, 0, 1, 1)) | one((0, 1, 1, 1)), one((1, 0, 1, -1)) | one((0, 1, 1, -1))
                    v = np.array(list(net.values()))
                    fams[g, sg] += v[ok].sum() / 18
                    tot["Q"] += v[ok].sum() / 18
                    tot["conjugate"] += v[cb].sum() / 18
            m.single.clear()
        print("torsion", choice, "families", {k: np.round(v, 5) for k, v in tot.items()}, "largest net number in a pair with a fixed right plane", bad, flush=True)
        print("   (signature of the fixed momenta, net matter?): pairs", dict(rows))
        print("   families by sector and signature", {k: round(v.real, 4) for k, v in fams.items() if abs(v) > 1e-6}, flush=True)


if __name__ == "__main__":
    main()

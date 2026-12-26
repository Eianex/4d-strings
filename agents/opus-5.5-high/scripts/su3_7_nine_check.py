# ruff: noqa: E501
"""Second code for the D conditions and the unbroken group of the stored points of su3_7_nine_point.py.

Uses only the index tuples and the numbers of the json file and plain 3 x 3 x 3 arrays in 60 digits: no torus charges, no Model class, no weights.
Every field is a tensor with legs (factor, +1 for 3, -1 for 3bar); adjoints are traceless matrices with kinetic term sum |M_ij|^2.
D: hermitian 3 x 3 matrix of each of the six SU(3), traceless part.  Group: 48 generators acting on the tensors, singular values of the 48 x (2 N) matrix.
Then the unbroken algebra is compared with colour (Y1 and Y3 conjugate), weak SU(2) (X3) and 6Y = (4,-2,-2) on X1, (-1,-1,2) on X3.
Run: python FILE SET
"""

import json
import re
import sys
from pathlib import Path

import mpmath as mp
import numpy as np

mp.mp.dps = 60
LEGS = {"A": [(0, 1), (1, 1), (2, 1)], "B": [(3, 1), (4, 1), (5, 1)], "C": [(3, -1), (4, -1), (5, -1)], "P1": [(3, 1), (3, -1)], "P2": [(4, 1), (4, -1)], "D2": [(1, -1), (3, -1), (5, -1)], "E2": [(1, -1), (4, 1)], "F2": [(1, 1), (4, -1)]}


def main(n):
    d = json.loads((Path(__file__).parent.parent / f"data/su3_7_nine_point_{n}.json").read_text())
    f = {}
    for (i, name), z in zip(d["fields"], d["z"], strict=True):
        nm, ix = re.fullmatch(r"(\w+)\[(\w+)\]", name).groups()
        lg = LEGS[nm if nm in LEGS else nm[0]]
        t = f.setdefault(nm, (lg, np.full((3,) * len(lg), mp.mpc(0), dtype=object)))[1]
        z = mp.mpc(*z)
        if nm == "A":  # delta(colour) x vector; family index from the order of the weights 0, 1, 2 -> Y2 index 2, 0, 1
            j = {0: 2, 1: 0, 2: 1}[i]
            for a in range(3):
                t[a, j, a] = z / mp.sqrt(3)
        else:
            t[tuple(map(int, ix))] = z
    conj = np.vectorize(mp.conj, otypes=[object])
    dm = [np.full((3, 3), mp.mpc(0), dtype=object) for _ in range(6)]
    for lg, t in f.values():
        for ax, (fac, s) in enumerate(lg):
            y = np.moveaxis(t, ax, 0).reshape(3, -1)
            g = y.dot(conj(y).T)
            dm[fac] = dm[fac] + (g if s > 0 else -g.T)
    worst, vd = mp.mpf(0), mp.mpf(0)
    for g in dm:
        tr = (g[0, 0] + g[1, 1] + g[2, 2]) / 3
        for a in range(3):
            g[a, a] -= tr
        worst = max([worst] + [abs(x) for x in g.ravel()])
        vd += sum(abs(x) ** 2 for x in g.ravel())
    print("set", n, "largest entry of the six D matrices", mp.nstr(worst, 3), "| sum of squares", mp.nstr(vd, 3))
    basis = []
    for a in range(3):
        for b in range(a + 1, 3):
            m = np.zeros((3, 3), complex)
            m[a, b] = m[b, a] = 0.5
            k = np.zeros((3, 3), complex)
            k[a, b], k[b, a] = -0.5j, 0.5j
            basis += [m, k]
    basis += [np.diag([0.5, -0.5, 0]).astype(complex), np.diag([1, 1, -2]) / 12**0.5 + 0j]

    def act(fac, m):
        out = []
        for lg, t in f.values():
            x = t.astype(complex)
            r = np.zeros_like(x)
            for ax, (g, s) in enumerate(lg):
                if g == fac:
                    r += np.moveaxis(np.tensordot(m if s > 0 else -m.conj(), x, (1, ax)), 0, ax)
            out.append(r.ravel())
        v = np.concatenate(out)
        return np.r_[v.real, v.imag]

    rows = np.array([act(fac, m) for fac in range(6) for m in basis])
    s = np.linalg.svd(rows, compute_uv=False)
    print("unbroken generators", int((s < 1e-13).sum()), "| largest zero", f"{s[s < 1e-13].max():.1e}", "| smallest nonzero", f"{s[s >= 1e-13].min():.2e}", "| largest", f"{s.max():.2e}")
    sm = [act(0, m) + act(2, -m.conj()) for m in basis] + [act(5, m) for m in (basis[0], basis[1], basis[6])] + [act(3, np.diag([4.0, -2, -2])) + act(5, np.diag([-1.0, -1, 2]))]
    print("Standard Model generators on the point: largest component", f"{max(np.abs(x).max() for x in sm):.1e}", "| number", len(sm))


if __name__ == "__main__":
    main(int(sys.argv[1]))

# ruff: noqa: E501, E741
r"""B - L of |2| for a massless neutral field: length bound, checked on the strings of sixth-lattices that do have Majorana masses  (task low-ky-2, step 2)

b = shortest vector with b.p = B - L + a Y on the odd known matter (low_ky2_screen.shortest).  b.p is a conserved charge of every term of W made of known matter, H and neutral fields only if b.H = 0 too: reported.
Reported by string: k_Y, b^2, Majorana rank, largest |b.n| on the even neutral fields that are on.
Run: python low_ky2_bound.py OUT.json TAG PARITY.json [TAG PARITY.json ...]
"""
import json
import sys

import numpy as np
from low_ky_bl import BL
from sixth_lattices_tests import model
from sixth_susy_parity import Even, parities


def vector(M, odd):
    a = M.at
    I = np.concatenate([a[n][odd[a[n]]] for n in BL])
    q = np.concatenate([np.full(int(odd[a[n]].sum()), x) for n, x in BL.items()])
    i, y = np.linalg.pinv(M.P[I], 1e-9), M.P[I] @ M.Y
    b0, b1 = i @ q, i @ y
    s = -(b0 @ b1) / (b1 @ b1)
    b = b0 + s * b1
    return b, s, float(np.abs(M.P[I] @ b - q - s * y).max())


if __name__ == "__main__":
    res, z = [], sys.argv[2:]
    for tag, path in zip(z[::2], z[1::2], strict=True):
        for o in json.load(open(path)):
            for m in o["models"][:1]:
                M = model(tag, o | {"y": np.array(o["y"]), "V": tuple(o["V"])})
                _, X, _ = parities(M)
                odd = (X @ np.array(m["z"]) % 2).astype(bool)
                b, s, err = vector(M, odd)
                v = Even(M, odd, o["confining"]).prepare()
                H = M.at["Hu-"][~odd[M.at["Hu-"]]]
                res.append({"lattice": tag, "V": o["V"], "k_Y": round(o["kY"], 4), "b^2": round(float(b @ b), 3), "Majorana": m["neutrinos"], "U(1) left": m["leftover"], "largest |b.n| on": round(float(np.abs(v.p[v.i] @ b).max()), 3), "b.H - s Y": sorted({round(float(x), 2) for x in M.P[H] @ b - s * M.P[H] @ M.Y}), "fit error": round(err, 5)})
                print(res[-1], flush=True)
    json.dump(res, open(sys.argv[1], "w"), separators=(",", ":"))

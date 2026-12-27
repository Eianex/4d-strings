# ruff: noqa: E501
r"""The same two identities outside the A2^3 class: Z3 x Z6, Z2 x Z6-II and the T = 0 models, hypercharge levels other than 10/3 and fields of fractional charge included (task relations).

For every U(1) charge q (all massless left-handed states, one row per component): S_3 = sum q T3(colour)^2, S_2 = sum q T3(weak)^2, S_Y = sum q Y^2, S_0 = sum q.  One universal axion asks for
S_3 / k_3 = S_2 / k_2 = S_Y / k_Y = S_0 / 24.  The first two equalities are E2 and E1 for general levels:  S_2 / k_2 = S_3 / k_3  and  S_2 + S_Y = ((k_2 + k_Y) / k_3) S_3  (8/3 only at 2, 2, 10/3).
The levels are read off the sums (ratios to colour), not put in; the largest distance from proportional is given.
Run: python FILE OUT.json KIND:PATH ...      KIND  z3 (z3xz6_*_fields.json), z6 (z6ii_forces_fields*.json), t (field lists of t2_vacuum_dump.py)
"""

import gzip
import json
import sys
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np


def read(kind, path):
    raw = Path(path).read_bytes()
    d = json.loads(gzip.decompress(raw) if str(path).endswith("gz") else raw)
    if kind == "z3":
        for k, x in d.items():
            if isinstance(x, dict) and "fields" in x:
                f = x["fields"]
                yield k, np.array([z["SM weight (l1, l2, 2T3, 6Y)"] for z in f], float), np.array([z["U1"][1:] for z in f], float)
    elif kind == "z6":
        yield f"content {d['content']}", np.array([z["w"] for z in d["fields"]], float), np.array([z["q"] for z in d["fields"]], float)
    else:
        w = np.array([[float(Fr(x)) for x in z["sm"]] for z in d["fields"]])
        w[:, 3] *= 6
        yield f"kY {d['model'].get('kY')}", w, np.array([[float(Fr(x)) for x in z["q"]] for z in d["fields"]])


def sums(w, q):
    s = np.array([(w[:, i] ** 2 * n) @ q for i, n in ((0, 1 / 4), (2, 1 / 4), (3, 1 / 36))] + [q.sum(0)])
    k = s @ s[0] / (s[0] @ s[0])                                             # ratio to colour
    return s, k, float(np.abs(s - k[:, None] * s[0]).max() / np.abs(s).max())


def main(out, *files):
    res = []
    for f in files:
        kind, path = f.split(":", 1)
        for name, w, q in read(kind, path):
            s, k, miss = sums(w, q)
            zero = np.abs(s[0]).max() < 1e-9
            y = w[:, 3] / 6 + w[:, 2] / 2 - (w[:, 0] + 2 * w[:, 1]) / 3      # whole numbers plus triality fit for whole electric charges
            frac = int((np.abs(3 * (w[:, 3] / 6 + w[:, 2] / 2) - np.rint(3 * (w[:, 3] / 6 + w[:, 2] / 2))) > 1e-6).sum())
            r = {"kind": kind, "name": f"{Path(path).name} {name}", "states": len(w), "charges": int(np.linalg.matrix_rank(q)), "no anomalous U(1)": bool(zero), "k2/k3, kY/k3, S0/S3": None if zero else [float(x) for x in k[1:]],
                 "distance from proportional": float(np.abs(s).max()) if zero else miss, "states whose electric charge is not a multiple of 1/3": frac, "E/N = (k2 + kY)/k3": None if zero else float(k[1] + k[2])}
            del y
            res.append(r)
            print(r, flush=True)
    json.dump(res, open(out, "w"), indent=1)


if __name__ == "__main__":
    main(*sys.argv[1:])

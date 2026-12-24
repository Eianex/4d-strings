"""Second method for z3xz6-siblings: the nine (torsion, lift) models of one (h, s) with the index of
z3xz6_index.py (branch local-z3xz6; other code: fixed points and lattice counts, rotations on the
right) at h, h + w, h - w and its three torsions, compared charge by charge (14 charges, all
left-handed matter) with the spectra of z3xz6_sib_spectra.py.
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts;CHECK_SCRIPTS python FILE SPECTRA NAME...
"""

import json
import sys
from collections import Counter

import numpy as np
import z3xz6_check_content as ct
import z3xz6_check_spectrum as z
import z3xz6_index as zx
import z3xz6_sib_spectra as sp


def key(q):
    return [tuple(x) for x in np.round(q, 4) + 0.0]


def lattice_count(r, w, kappa):
    h = np.array(r["216 h"]) / 216 + w
    m = zx.Model(r["case"], h, np.array(r["216 s"]) / 216, kappa, None)
    q, n = m.left_handed()
    c = Counter()
    for x, k in zip(key(q), n, strict=True):
        c[x] += float(k)
    return c


def mine(d):
    c = Counter()
    x = np.array(d["fermions"])  # matter: gauginos already removed, as in the index
    for y, k in zip(key(ct.embed(np.hstack([x[:, 3:9], x[:, 3:]]))), x[:, 2], strict=True):
        c[y] += float(k)
    return c


def distance(a, b):
    return round(sum(abs(a[k] - b[k]) for k in {*a, *b}), 6)


def main(spectra, *names):
    rows = dict(sp.rows())
    have = {}
    for line in open(spectra, encoding="utf8"):
        d = json.loads(line)
        if d["name"] in names:
            have[d["name"], d["torsion"], d["lift"]] = mine(d)
    for name in names:
        r = rows[name]
        assert r["case"] == "A"  # w: a root of block 2 projected off the spacetime A2
        w = np.zeros(24)
        w[12:18] = np.eye(6)[2] @ z.Block(True, False, np.zeros(6)).p
        for s in (0, 1, -1):
            for kappa in range(3):
                c = lattice_count(r, s * w, kappa)
                flip = Counter({tuple(-a + 0.0 for a in k): v for k, v in c.items()})
                res = {
                    k[1:]: min(distance(c, v), distance(flip, v))
                    for k, v in have.items()
                    if k[0] == name
                }
                best = min(res, key=res.get)
                print(
                    name,
                    "h",
                    {0: "", 1: "+ w", -1: "- w"}[s],
                    "torsion",
                    kappa,
                    "left-handed",
                    sum(c.values()),
                    "-> (torsion, lift)",
                    best,
                    "difference",
                    res[best],
                    "| others at least",
                    min(v for k, v in res.items() if k != best),
                    flush=True,
                )
                zx.free_memory()


if __name__ == "__main__":
    main(*sys.argv[1:])

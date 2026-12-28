# ruff: noqa: E501, E731, E741
r"""One string without asking for the half turn: least number of vevs of every mass and coupling (gauge charges only)  (task asym-planes, part 6b)

Neutral states on: singlets of the hidden factors that must confine the half charges, largest D = 0 support.  Kinds only: the copies (three each) are not resolved.
A number k is an upper bound on how large the term can be, not its size; coefficients and F = 0 are not computed.
Run: python FILE CONFINED.json SCAN.json INDEX OUT.json
"""
import itertools
import json
import sys
from collections import Counter

import numpy as np
from asym_planes_all import second
from asym_planes_confined import confining
from asym_planes_flat import flat
from asym_planes_lattice import states
from asym_planes_model import Monomials
from asym_planes_scan import colour
from asym_planes_turn import species


def content(o, s):
    name = o["case"].split()[0]
    r, k, T = states(name, second(o["case"]), [np.array(v) for v in s["x"]])
    c, w2 = colour(name)
    w = np.array(o["w"])
    S = np.vstack([c, w2])
    off = np.eye(S.shape[1]) - np.linalg.pinv(S) @ S
    st = {}
    for lab, P in (("U", r[k == 1]), ("T", T)):
        for a, p in zip(species(P, c, w2, w), P, strict=True):
            if a:
                st.setdefault(a, []).append((lab, -p @ off))
    A = -3 * (r[k == 1].sum(0) + T.sum(0))
    good, f = confining((r, k, T), c, w2, w)
    return st, A, np.vstack([f[i][1] for i in good[0]]), "+".join(f[i][0] for i in good[0])



if __name__ == "__main__":
    o = json.loads(open(sys.argv[1]).read())[int(sys.argv[3])]
    s = json.loads(open(sys.argv[2]).read())[o["case"]][o["kind"]]
    st, A, S, nm = content(o, s)
    n = np.array([p for _, p in st["N"] if np.abs(S @ p).max() < 1e-6])
    n = np.unique(np.round(n, 9), axis=0)
    yes, sup = flat(n, A)
    assert yes
    n = n[sup]
    print(o["case"], o["kind"], o["kY"], "confining", nm, "neutral on", len(n), "rank", np.linalg.matrix_rank(n, tol=1e-6), {k: Counter(a for a, _ in v) for k, v in st.items()})
    mono, out = Monomials(n), {"confining": nm, "on": len(n)}
    for a, b in (("u", "~u"), ("d", "~d"), ("e", "~e"), ("L or H_d", "H_u")):
        if a in st and b in st:
            out[a] = [[f"{x}{y}", mono(p + q)] for x, p in st[a] for y, q in st[b]]
            print(a, b, len(st[a]), "x", len(st[b]), out[a], flush=True)
    for t, three in (("Q u H_u", ("Q", "u", "H_u")), ("Q d H_d", ("Q", "d", "L or H_d")), ("e L H_d", ("e", "L or H_d", "L or H_d")), ("u d d", ("u", "d", "d")), ("Q Q Q L", ("Q", "Q", "Q", "L or H_d")), ("u u d e", ("u", "u", "d", "e"))):
        out[t] = {}
        for ch in itertools.product(*[range(len(st[a])) for a in three]):
            k = mono(sum(st[a][i][1] for a, i in zip(three, ch, strict=True)))
            out[t][" ".join(f"{st[a][i][0]}{i}" for a, i in zip(three, ch, strict=True))] = k
        print(t, out[t], flush=True)
    with open(sys.argv[4], "w") as fh:
        json.dump(out, fh, indent=1)

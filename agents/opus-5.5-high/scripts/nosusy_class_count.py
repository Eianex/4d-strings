# ruff: noqa: E501, E741
r"""Index of quarks and charged leptons in each half of the spectrum, for every string with three families  (task nosusy-class).

The parity of the halves is e(p.eta), eta = 3 xi with xi any vector of the left lattice L with xi.delta half-integer: a gauge transformation.  Every massless scalar is invariant, so in any vacuum made with them the
left-handed fermions of half 0 and half 1 carry a different sign of an unbroken gauge symmetry, and for each (colour, electric charge) the net number in one half cannot change.
`all`: index of all fermions, whatever hidden charge they have (hidden groups may be broken).  `neutral`: only fermions neutral under the group H that binds fractional charges (H unbroken).
Run: python FILE LATTICE SCAN.json OUT.json
"""
import json
import sys
import time
from collections import Counter

import numpy as np
from nosusy_e6_engine import Left, states, vec
from nosusy_e6_parity import nets
from nosusy_e6_scan import orient
from nosusy_half_order3 import solutions
from nosusy_z3_class import algebra

NAMES = {(3, 2, .167): "Q", (3, 1, .667): "u", (3, 1, -.333): "d", (1, 2, .5): "L", (1, 1, 1.): "e"}
KEYS = ("3,0.667", "3,-0.333", "1,1.000")


def index(p, c, a, Y):
    """{(colour, charge): net number} of left-handed weights p."""
    x, q = np.round(p @ c.T).astype(int), np.round(60 * (p @ (Y + a[0] / 2))) / 60
    n = Counter()
    for u, h in zip(x.tolist(), q.tolist(), strict=True):
        k = {(1, 0): (3, h, 1), (0, 1): (3, -h, -1), (0, 0): (1, abs(h), 1 if h > 0 else -1)}.get(tuple(u))
        if k and (k[0] == 3 or k[1] > 1e-3):
            n[f"{k[0]},{k[1] + 0.:.3f}"] += k[2]
    return {k: v for k, v in sorted(n.items()) if v}


def parity_in_gauge_group(L, V, s):
    """Is there eta with e(p.eta) = (-1)^a on every massless state?  Tried with 3 xi, xi a root of L or a glue vector with xi.delta half-integer."""
    x = 3 * vec(L, V)
    from nosusy_e6_engine import comp
    r = np.vstack([np.pad(comp(t)[0], ((0, 0), (L.off[c], L.off[-1] - L.off[c + 1]))) for c, t in enumerate(L.types)])
    r = r[np.abs(r @ x % 1 - .5) < 1e-5]
    if not len(r):
        return None
    for k in ("fermion", "scalar"):
        z = s[k][1] @ (3 * r[0]) - s[k][0][:, 1] / 2
        if len(z) and np.abs(z - np.round(z)).max() > 1e-4:
            return False
    return True


def study(L, o):
    V = tuple(o["V"])
    s = states(L, V, ("gauge", "fermion", "scalar"))
    al, p, h = algebra(s["gauge"]), s["fermion"][1], s["fermion"][0][:, 1]
    out = {"V": o["V"], "algebra": o["algebra"], "scalars": o["scalars"], "parity": parity_in_gauge_group(L, V, s), "sols": []}
    for i, w, e in solutions(o):
        a, Y = al[w][1], np.array(e["Y"])
        Y = Y + 0.
        c, _ = orient(p, al[i][1], a)
        neu = np.ones(len(p), bool)
        for f in e["H"]:
            neu &= np.abs(p @ al[f][1].T).max(1) < .5
        x = [index(p[h == b], c, a, Y) for b in (0, 1)]
        y = [index(p[neu & (h == b)], c, a, Y) for b in (0, 1)]
        fam = {(NAMES.get(q) or f"({q[0]},{q[1]},{q[2]:g})"): v for q, v in nets(p[neu & (h == 0)], c, a, Y).items()}
        r = {"c": i, "w": w, "kY": e["kY"], "H": e["H"], "index 0": x[0], "neutral 0": y[0], "nets 0": fam}
        for n, z in (("all", x), ("neutral", y)):
            r[n] = [max(sum(abs(b.get(k, 0)) for k in KEYS[:2]) for b in z), max(abs(b.get(KEYS[2], 0)) for b in z), max(sum(abs(v) for k, v in b.items() if k not in KEYS) for b in z)]
        out["sols"].append(r)
    return out


if __name__ == "__main__":
    L, out, t0, c = Left(sys.argv[1]), [], time.time(), Counter()
    todo = [o for o in json.loads(open(sys.argv[2]).read()) if solutions(o) and not o["tachyons"]]
    for n, o in enumerate(todo):
        r = study(L, o)
        out.append(r)
        c["strings"] += 1
        c["parity", r["parity"]] += 1
        for k in ("all", "neutral"):
            q = [x[k] for x in r["sols"]]
            c[k, "quarks zero"] += any(x[0] == 0 for x in q)
            c[k, "leptons zero"] += any(x[1] == 0 for x in q)
            c[k, "both zero"] += any(x[0] == x[1] == 0 for x in q)
            c[k, "everything zero"] += any(sum(x) == 0 for x in q)
        if n % 500 == 0 or n == len(todo) - 1:
            print(n, "of", len(todo), round(time.time() - t0), "s", dict(c), flush=True)
            with open(sys.argv[3], "w") as f:
                json.dump(out, f)

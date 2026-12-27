# ruff: noqa: E501
"""Content 18: the hexality of a2cubed_16_18_hexality.py that is D-flat with two U(1) left. What are the two U(1)?

P = the fields that D = 0 lets on; the others in the invariant set are held off by D = 0 itself. Prints the charges of the two
U(1) (integers, modulo Y) on the invariant neutral fields, on the light families and on the pairs, and which pairs stay massless.
Run: python FILE DEFINITIONS.json CHECK.jsonl
"""

import sys
from collections import Counter

import a2cubed_proton_sym as ps
import a2cubed_rank_fields as rf
import numpy as np
from scipy.optimize import linprog

HEX = [([0, 0, 0, 0, 1, 1, 0, 0, 0, 1, 0, 0], 2), ([1, 0, 1, 0, 2, 2, 0, 0, 2, 1, 1, 0], 3)]


def support(g, on):
    n = len(on)
    a = g.A[:, on]
    z = linprog(np.r_[-np.ones(n), np.zeros(n + 1)], A_eq=np.c_[a, a, -g.b], b_eq=np.zeros(len(a)),
                bounds=[(0, 1)] * n + [(0, None)] * n + [(1, None)], method="highs")
    return [i for i, y in zip(on, z.x[:n], strict=True) if y > 1e-6]


def main(defs, check):
    o, t, _ = ps.rows(check)[18]
    g = ps.Group(rf.load(defs, 18, o, t))
    x = [(np.array(c, dtype=object), n) for c, n in HEX]
    on = g.even(x)
    p = support(g, on)
    # integer characters of G0 / <P>: free part = the U(1) left, torsion = the discrete rest
    m = len(g.div)
    rel = [[int(v) for v in g.co[g.s[i]]] for i in p] + [[d * (i == j) for j in range(m)] for i, d in enumerate(g.div) if d]
    d, v = ps.smith(rel, m)
    v = np.array(v, dtype=object)
    free = [k for k in range(m) if d[k] == 0]
    tor = [k for k in range(m) if d[k] > 1]
    print("invariant", len(on), "on", len(p), "| left: U(1)", len(free), "finite", [d[k] for k in tor], "W under them", [int(g.w @ v[:, k]) for k in free])
    val = g.co @ v
    u, fin = val[:, free].astype(int), np.array([[int(val[i, k]) % d[k] for k in tor] for i in range(len(val))]).reshape(len(val), -1)
    off = [i for i in on if i not in p]
    print("held off by D = 0:", [(g.comp[g.s[i]], tuple(u[g.s[i]])) for i in off])
    print("all neutral fields by U(1) charge:", dict(Counter(tuple(u[i]) for i in g.s)))
    # masses: pairs neutral under the U(1) and the finite part, W subtracted
    wu, wf = [int(g.w @ v[:, k]) for k in free], [int(g.w @ v[:, k]) % d[k] for k in tor]
    names = {ps.Q: "Q", ps.U: "u", ps.D: "d", ps.L: "L", ps.E: "e", ps.HU: "H", (0, 0, 2, 0): "W3"}
    print("Tr over all components:", [int(sum(u[:, k])) for k in range(len(free))])
    for a, b in g.pairs():
        A, B = g.set.get(a, []), g.set.get(b, [])
        ok = [[all(u[i] + u[j] == wu) and all((fin[i] + fin[j] - wf) % [d[k] for k in tor] == 0) for j in B] for i in A]
        r = ps.rank(range(len(A)), range(len(B)), lambda i, j, ok=ok: ok[i][j])
        print(names.get(b, b), "families side", dict(Counter((tuple(u[i]), tuple(fin[i])) for i in B)), "| conjugates", dict(Counter((tuple(u[i]), tuple(fin[i])) for i in A)),
              "| massive pairs at most", r, "of", min(len(A), len(B)))


if __name__ == "__main__":
    main(*sys.argv[1:])

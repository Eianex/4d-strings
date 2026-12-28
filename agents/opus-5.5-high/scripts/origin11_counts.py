# ruff: noqa: E501, E731, E741
r"""Is N_b - N_f tied to the matter?  Exact counts over random left sides with order 3 turns, one per plane, no supersymmetry (task origin-11, step 2).

Per string: tachyons t, roots r, scalars s, N_b - N_f, fermions of one hand without opposite partner (net), cubic couplings of scalars (-1: not counted).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE KIND SEED NUMBER   (KIND 8, 6b, 4b)
"""
import sys
from collections import Counter

import numpy as np
from origin9_frozen import key
from origin9_gamma import neighbour, spectrum
from origin9_walk import KIND, start
from origin11_cubic import cubic_list

KIND["6b"] = (2, [(4 / 3, 0), (0, 4 / 3)])


def net(f, sig, nl):
    """Fermions of one hand whose left charge is not matched by the opposite one.  Two fermions have the same hand iff the norm of their difference is even."""
    if not len(f):
        return 0
    d = f - f[0]
    x = np.round(((d * sig) * d).sum(1)).astype(int) % 2
    n = Counter(key(y[:nl]) for y in f[x == 0])
    return sum(max(v - n.get(tuple(-np.array(q) + 0.0), 0), 0) for q, v in n.items())


def row(b, sig, nl, cubic=True):
    k = (b.shape[1] - nl) // 3
    D = 10 - 2 * k
    s = spectrum(b, sig, nl)
    f = s["fe"]
    # one spinor index of the light cone: 2^(3 - k) states per vector (the hand is fixed by the norm)
    nb = 24 * (D - 2) + (D - 2) * len(s["roots"]) + len(s["sc"]) + 24 * len(s["bad"])
    nf = 2 ** (3 - k) * (len(f) + 24 * len(s["ino"]))
    alone = net(f, sig, nl)
    c = len(cubic_list(s["sc"], nl, k)) if cubic and len(s["sc"]) else -1
    return len(s["tach"]), len(s["roots"]), len(s["sc"]), len(f), nb - nf, alone, c


if __name__ == "__main__":
    if len(sys.argv) == 1:
        from origin9_mixed import load

        for x in ("D4_closed_a", "D4_nosusy_closed", "D4_closed_quarks"):
            print(x, "t, r, scalars, fermions, N_b - N_f, net, cubic", row(*load(x)))
        sys.exit()
    kind, rng, m = sys.argv[1], np.random.default_rng(int(sys.argv[2])), int(sys.argv[3])
    b, sig, nl = start(kind, rng)
    rows = []
    for i in range(m):
        b = neighbour(b, sig, nl, rng)
        rows.append(row(b, sig, nl, cubic=i % 4 == 0))
    a = np.array(rows)
    print(kind, "strings", m, "without tachyon", int((a[:, 0] == 0).sum()))
    g = a[a[:, 0] == 0]
    for v in sorted(set(g[:, 4]))[:30]:
        h = g[g[:, 4] == v]
        print("   N_b - N_f", v, "net from", h[:, 5].min(), "to", h[:, 5].max(), "strings", len(h))
    if len(g):
        print("   cubic couplings: least", min((x for x in g[:, 6] if x >= 0), default=None), "in", int((g[:, 6] >= 0).sum()), "strings")
    for x in sorted(set(map(tuple, g.tolist())))[:6]:
        print("   t, r, scalars, fermions, N_b - N_f, net, cubic", x)
    X = np.c_[np.ones(m), a[:, 0], a[:, 1]]
    for lab, y in (("scalars", a[:, 2]), ("fermions", a[:, 3]), ("N_b - N_f", a[:, 4])):
        c, *_ = np.linalg.lstsq(X, y, rcond=None)
        print("  ", lab, "~ 1, t, r:", np.round(c, 4), "largest error", round(float(np.abs(X @ c - y).max()), 6))

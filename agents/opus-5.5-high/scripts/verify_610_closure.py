"""Modular covariance of model 610 (R6050) on all the pairs, and the list of admissible shifts.

1. The supersymmetric starting model on its 36 pairs and the lift signs p.theta p (fix theta^2) and
   p.theta^3 p (Gamma), which must be even so that theta has order 6 on the string states.
2. Split 610 on the 144 pairs, eps = +1 and -1.
3. e(p.delta) on Gamma depends on delta mod I only, but 2 h.delta is not invariant under
   delta -> delta + lambda, lambda in I (h.lambda is a multiple of 1/3 here). `admissible` tests one
   representative; the count with any representative and one example are printed.
Run (7 min): PYTHONPATH=src:agents/opus-5.5-high/scripts python .../verify_610_closure.py ORB.pkl
"""

import itertools
import pickle
import sys
from pathlib import Path

import e6_no_susy as ns
import numpy as np

D610 = (0, 0, 1, 1, 0, 0, 0, 1, 1, 1, 1, 1, 0, 0)
PAIRS = list(itertools.product(range(6), (0, 1), range(6), (0, 1)))


def main(path):
    orb = pickle.loads(Path(path).read_bytes())["orb"]
    act, gram = (np.array(x.tolist(), float).round().astype(int)
                 for x in (orb.A, orb.gram_l - orb.gram_r))
    b = np.array(orb.lats[2].basis.tolist(), float).round().astype(int)
    print("odd p.theta p on fix(theta^2):", int((np.diag(b @ act @ gram @ b.T) % 2).sum()),
          " odd p.theta^3 p on Gamma:", int((np.diag(act @ act @ act @ gram) % 2).sum()))
    print("starting model, 36 pairs:", orb.closure_defect(), flush=True)
    for eps in (1, -1):
        print("610, eps", eps, "144 pairs:", ns.Split(orb, D610, eps).closure(PAIRS), flush=True)
    g, h = orb.I.G, np.array([float(x) for x in orb.I.coords(orb.h)])
    d = np.array(list(itertools.product((0, 1), repeat=14)))[1:]
    even, mix, step = np.einsum("ni,ij,nj->n", d, g, d) % 4 == 0, d @ g @ h, 2 * g @ h

    def integer(x):
        return np.abs(x - np.round(x)) < 1e-6
    good = even & integer(mix)
    moves = [(j, s) for j in range(14) for s in (1, -1)]
    more = even & np.any([integer(mix + s * step[j]) for j, s in moves], axis=0) & ~good
    print("delta^2 integer:", even.sum(), " admissible as given:", good.sum(),
          " admissible with another representative:", more.sum())
    k = np.flatnonzero(more)[1000]
    j, s = next((j, s) for j, s in moves if integer(mix[k] + s * step[j]))
    new = d[k].copy()
    new[j] += 2 * s
    print("example", d[k].tolist(), "2 h.delta =", round(mix[k], 6), "->", new.tolist(),
          "144 pairs:", ns.Split(orb, new).closure(PAIRS))


if __name__ == "__main__":
    main(sys.argv[1])

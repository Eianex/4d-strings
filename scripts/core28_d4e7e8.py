#!/usr/bin/env python3
"""R555 (notes/core-28.md): chi-free chiral spectrum at the D4 + E7 + E8 point of 1^7 2^-5 3^-5
6^7 (B3 plane = A2(-2) atom, B2 plane = A1(-1)^2). Slow (~30 min). Prints the net index of every
simple factor of g0, per sector, and the su(6) anomaly.

Expected: the three su(3)_1 have zero net index; su(6)_1 has net 6 x 6bar + 10 x 15bar
(anomaly -26), so the Gepner helicity classes do not carry over to this point."""
from __future__ import annotations

import itertools
from collections import Counter

import numpy as np

from strings4d import core_twentyone as c21
from strings4d import core_twentysix as c26

K = c26.BALANCED
PLANES = {"B3": ((-1, -1, 0, 0, 0, 0), (0, 1, 0, 0, 0, 0)),
          "B2": ((-2, -3, -4, -5), (-2, -3, -3, -5))}
SECTORS = ("untwisted", "theta", "theta2", "theta3", "theta4")


def peel(labs: list, facs: tuple, fac: list) -> Counter:
    """Irreps (highest weights) of the product of factors `facs`; order by height."""
    inv = {f: np.linalg.inv(np.array(fac[f]["cartan"], dtype=float)) for f in facs}
    wts = Counter(tuple(lb[f] for f in facs) for lb in labs)
    dec, fw = Counter(), {}
    while wts:
        top = max(wts, key=lambda t: (sum(float(np.sum(inv[f] @ np.array(x)))
                                          for f, x in zip(facs, t, strict=True)), t))
        m = wts[top]
        dec[top] += m
        parts = []
        for f, hw in zip(facs, top, strict=True):
            if (f, hw) not in fw:
                fw[(f, hw)] = c21._freudenthal(np.array(fac[f]["cartan"]), hw)
            parts.append(list(fw[(f, hw)].items()))
        for combo in itertools.product(*parts):
            wts[tuple(x for x, _ in combo)] -= m * int(np.prod([y for _, y in combo]))
        wts = Counter({k: v for k, v in wts.items() if v})
        assert all(v > 0 for v in wts.values())
    return dec


def net(dec: Counter) -> dict:
    n = Counter()
    for hw, m in dec.items():
        n[hw] += m
        n[tuple(tuple(reversed(x)) for x in hw)] -= m
    return {k: v for k, v in n.items() if v > 0}


def main() -> None:
    c26.POINTS["D4E7E8"] = {**c26.gepner_block_planes(K), **PLANES}
    m = c26.point_c21("D4E7E8", K)
    fac = m.g0_factors(K)["factors"]
    print("g0 factors", [(f["type"], f["rank"]) for f in fac], flush=True)
    cw = c26.chiral_weights("D4E7E8", K)
    labs = {s: [m.labels(mu, K) for mu in cw[s]] for s in SECTORS}
    print("states", {s: len(v) for s, v in labs.items()}, flush=True)
    allabs = [lb for s in SECTORS for lb in labs[s]]
    for f in range(len(fac)):
        print("factor", f, fac[f]["type"], "net", net(peel(allabs, (f,), fac)),
              {s: net(peel(labs[s], (f,), fac)) for s in SECTORS}, flush=True)


if __name__ == "__main__":
    main()

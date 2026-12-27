# ruff: noqa: E501
r"""z4r_e16b_gamma.py with a low-memory version of plane_exchange_vacuum.scan (task z4r-scan).

The original keeps up to 4^10 phase vectors as byte strings (over 200 MB) to drop repeated generators. Here each vector is replaced by a random
homomorphism Z4^n -> Z4^64 (two 64-bit words), so the same decisions are taken with 16 bytes per element; a wrong decision needs a collision (chance below 1e-7).
Run: python FILE PHASES.pkl OUT.pkl
"""

import sys

import a2cubed_lattices as al
import numpy as np
import plane_exchange_vacuum as pv
import z4r_e16b_gamma as zg

H = np.uint64(0xAAAAAAAAAAAAAAAA)


def add(a, b):
    """Digitwise sum mod 4 of words made of 2-bit digits."""
    return ((a & ~H) + (b & ~H)) ^ ((a ^ b) & H)


def scan(lb, limit=None):
    v0, _ = lb.start()
    if v0 is None:
        return None
    base = (lb.c @ v0 + lb.e) % 8
    assert not (base % 2).any()
    base = (base // 2).astype(np.int64)
    n = lb.c.shape[1]
    hom = lb.c % 4
    gens = [hom[:, j].astype(np.int8) for j in range(n)] + [((lb.c[:, j] // 2) % 4).astype(np.int8) for j in range(lb.free, n) if not (lb.c[:, j] % 2).any()]
    R = np.random.default_rng(5).integers(0, 4, (64, len(base)))

    def word(g):
        d = (R @ g.astype(np.int64)) % 4
        return np.array([sum(int(x) << (2 * i) for i, x in enumerate(d[:32])), sum(int(x) << (2 * i) for i, x in enumerate(d[32:]))], np.uint64)

    group, seen = [], np.zeros((1, 2), np.uint64)
    for g in gens:
        g = g % 4
        w = word(g)
        if ((seen[:, 0] == w[0]) & (seen[:, 1] == w[1])).any():
            continue
        group.append(g)
        if len(seen) < 300000:
            new, s = [seen], seen
            for _ in range(3):
                s = add(s, w[None])
                new.append(s)
            seen = np.unique(np.vstack(new), axis=0)
        if al.memory() > 190:
            raise MemoryError
    return base.astype(np.int8), group


if __name__ == "__main__":
    pv.scan = scan
    zg.main(*sys.argv[1:])

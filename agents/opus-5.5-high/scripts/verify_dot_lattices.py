"""Hamiltonian counter of e6_dot_lattices.py against the exact modular engine (front_a3).

For each model: number of differences between the two tables {charge: left-handed fermions}, and
between the numbers of tachyons. First model: dot's witness 0110/13 (416 Weyl fermions).
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE [number of random shifts per lattice]
"""

import sys
import time
from collections import Counter
from fractions import Fraction as Fr

import e6_dot_lattices as dl
import numpy as np

from strings4d import front_a3 as fa

# dot's shift, t = (1, 3, 4, 0, 0, 0, 0, 2, 0, ...) of opus_e6_signed_2neighbor.witness
WITNESS = "2/3 4/3 -10/3 -5/3 7/3 0 5/3 1/3 0 2 0 0 -5/3 1 0 0 1/2 -4 1/6 1 0 0 0 0 0 0 0 0".split()


def table(q, n):
    out = Counter()
    for x, k in zip(np.round(q, 4) + 0., n, strict=True):
        out[tuple(x)] += k
    return {x: round(k, 4) for x, k in out.items()}


def engine(x, lift, h):
    orb = dl.orbifold(x.name, lift, h)
    spec = fa.spectrum(orb)
    w = fa.weyl_fermions(spec)
    q = np.array([[float(t) for t in k] for k in w])
    co = np.linalg.inv(np.array(orb.I.G.tolist(), float))
    b = np.array(orb.I.basis.tolist(), float)
    q = q @ co @ b @ x.ch
    n = np.array([float(k) for k in w.values()])
    keep = np.abs(q).max(1) > 1e-6
    tach = fa.tachyons(orb) if lift == "nosusy" else 0
    return table(q[keep], n[keep]), int(n.sum()), tach


def compare(x, lift, h, h2, h3):
    t0 = time.time()
    hf = np.array([float(t) for t in h])
    q, n = x.weyl(lift, hf, x.sector2(h3), x.sector3(h2))
    mine = table(q, n)
    t1 = time.time()
    ref, total, tach = engine(x, lift, h)
    # the engine lists the orbits of theta^0 once and all the other sectors in full
    diff = {k: (mine.get(k, 0), ref.get(k, 0)) for k in {*mine, *ref}
            if abs(mine.get(k, 0) - ref.get(k, 0)) > 1e-3}
    print(x.name, lift, "Weyl", total, "charged", sum(ref.values()), "mine", round(sum(
        mine.values()), 3), "differences", len(diff), list(diff.items())[:2], "tachyons", tach,
        x.tachyons(hf) if lift == "nosusy" else "", round(t1 - t0, 2), round(time.time() - t1, 1),
        "s", flush=True)
    return not diff


def main(count):
    rng = np.random.default_rng(6)
    x = dl.Lattice("0110")
    h = [Fr(t) for t in WITNESS]
    f = np.array([float(t) for t in h])
    c = np.round(6 * f @ x.co).astype(int)                      # h = c.b/6 = -c.b/3 + c.b/2
    for lift in ("nosusy", "susy"):
        compare(x, lift, h, c @ x.b / 2, -c @ x.b / 3)
    for name in ("0110", "0011", "golay", "1001", "1010", "1011", "1111"):
        x = dl.Lattice(name)
        two, (three, _, _) = x.h2_all(), x.h3_orbits()
        bas = x.orb.lats[1].basis
        for _ in range(count):
            u, v = two[rng.integers(len(two))], three[rng.integers(len(three))]
            h = [sum(Fr(3 * int(s) + 2 * int(t), 6) * Fr(str(bas[i, j]))
                     for i, (s, t) in enumerate(zip(u, v, strict=True))) for j in range(28)]
            for lift in ("nosusy", "susy"):
                compare(x, lift, h, u @ x.b / 2, v @ x.b / 3)


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 2)

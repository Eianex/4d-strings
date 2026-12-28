# ruff: noqa: E501
"""Short checks of the task origin-25.  Run: python FILE"""
from collections import Counter
from math import gcd

import numpy as np
from origin25_frames import classes, lefts, right_action
from origin25_scan import number
from origin25_shifts import GEN, Family, right_levels


def mark(F, v):
    """Class invariants of a shift: phases of the currents kept by tau, tachyons of the two generating sectors."""
    R = F.L.R[np.abs(F.L.R @ F.T - F.L.R).max(1) < 1e-6]
    ph = tuple(sorted(Counter(np.round(F.N * (R @ v) % F.N).astype(int).tolist() if len(R) else []).items()))
    lev = {k: right_levels(k, F.n) for k in GEN[F.n]}
    return ph, *(number(F, k, v, lev[k]) for k in GEN[F.n])


def levels(F, v):
    """The left and right energies of every sector differ by multiples of gcd(k, N)/N."""
    for k in range(1, F.n):
        E0, C, beta, osc, _ = F.sector(k)
        w = C(k * v + beta, 3.)
        if not len(w):
            continue
        x = (float(E0) + (w * w).sum(1) / 2 - float(min(right_levels(k, F.n)))) * F.N / gcd(k, F.N)
        t = np.array([float(o) * F.N / gcd(k, F.N) for o in osc])
        y = (x[:, None] + t).ravel()
        if abs(y - np.round(y)).max() > 1e-5:
            return False
    return True


def main():
    rng = np.random.default_rng(0)
    for M, n, kind, name, tr in (["D6"], 4, "quarter", "E8E8E8", 16), (["D6"], 4, "quarter", "D6D6D6D6", 4), (["D6"], 4, "quarter", "A11D7E6", 4), (["E6"], 6, "sixth", "E8E8E8", 0), (["E6"], 6, "sixth", "E6E6E6E6", None):
        L = next(x for x in lefts(M) if x.name == name)
        for m, _ in classes(L, L.autos()):
            if n % np.gcd.reduce([n]) or not right_action(L, m, kind) or (tr is not None and np.trace(m) != tr):
                continue
            F = Family(L, m, n)
            full = list(F.shifts())
            know = {mark(F, v) for v in full}
            assert all(levels(F, v) for v in full[::max(1, len(full) // 40)]), "levels"
            hit = miss = 0
            lr = float(F.sector(1)[0] - min(right_levels(1, n)))
            for _ in range(1500):
                v = rng.integers(0, F.N, len(F.I)) @ F.I / F.N
                x = F.N * (lr + v @ v / 2)
                if abs(x - round(x)) < 1e-6:
                    q = mark(F, v) in know
                    hit += q
                    miss += not q
            assert miss == 0 and hit > 10, (name, F.mult, hit, miss)
            print(name, L.label(), "angles", F.mult, "| list", len(full), "different marks", len(know), "| random shifts of the whole group:", hit, "all in the list")


if __name__ == "__main__":
    main()

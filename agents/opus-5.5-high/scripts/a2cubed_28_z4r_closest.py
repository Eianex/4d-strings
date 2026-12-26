# ruff: noqa: E501
"""Closest assignments in content 28 when three Q and three u have one phase each: what must stay light (task a2cubed-28-z4r).

For every gamma (values of order N on the neutral part, W -> -W, three Q equal, three u equal) and every hypercharge
turn with H_u(top) = 0: pairs that cannot be massive if the light fields are exactly the MSSM with Q = u = d = L = e = 1/4
and H_u = H_d = 0, counted by type. Also the sum rule 2 A2 - 2 A3 and mixed anomalies.
Run: python FILE LAB.pkl N
"""

import itertools
import sys
from collections import Counter

import a2cubed_28_z4r_gamma as gm
import numpy as np


def unpaired(p, D, plus, minus, light):
    """Fields left on each side when the light ones (phase: number) are set apart and the rest is paired."""
    c = np.zeros((len(p), D), np.int32)
    row = np.arange(len(p))
    for j in plus:
        c[row, p[:, j]] += 1
    for j in minus:
        c[row, (D // 2 - p[:, j]) % D] -= 1
    for q, n in light:
        c[row, q] -= n
    assert not c.sum(1).any()
    return np.abs(c).sum(1) // 2, c


def main(lab, n):
    G, n = gm.Group(lab), int(n)
    R, f = G.R, G.free[:, 1:]
    D = int(np.lcm.reduce([12, n, *G.tm]))
    h = G.rep[G.top[2]]
    hist, best, sums = Counter(), None, Counter()
    for t in itertools.product(*(range(m) for m in G.tm)):
        t = np.array(t)
        d0 = int(np.lcm.reduce([4, n, *G.tm]))
        rows, rhs, ok = [], [], True
        for a, b in ((R["Q"][0], R["Q"][1]), (R["Q"][0], R["Q"][2]), (R["u"][0], R["u"][1]), (R["u"][0], R["u"][2])):
            c = int((G.eta[b] - G.eta[a]) * (d0 // 4) + sum((G.tor[b, k] - G.tor[a, k]) * t[k] * (d0 // m) for k, m in enumerate(G.tm))) % d0
            ok &= c % (d0 // n) == 0
            rows.append(f[a] - f[b])
            rhs.append(c // (d0 // n))
        s = gm.solve_mod(rows, rhs, n) if ok else None
        if s is None:
            continue
        part, gen, size = s
        total = int(np.prod(size))
        for lo in range(0, total, 200000):
            k = np.arange(lo, min(total, lo + 200000))
            x = np.tile(part, (len(k), 1))
            for g, z in zip(gen, size, strict=True):
                if z > 1:
                    x += np.outer(k % z, g)
                    k = k // z
            p, _ = G.phases(x % n, np.tile(t, (len(x), 1)), n)
            p = p[p[:, -1] == d0 // 2]
            p = p * (D // d0)
            # turn of Y: phase(field) - phase(H_u) y / 3 with y = 6 Y; needs thirds of the phase of H_u: work in 3 D
            q = (3 * p - p[:, [h]] * G.y[None]) % (3 * D)
            E = 3 * D
            # centre of the SM group: Q must be 1/4 up to thirds (colour) and halves (weak)
            cen = [(c3, c2) for c3 in range(3) for c2 in range(2)]
            qq = q[:, R["Q"][0]]
            for c3, c2 in cen:
                sel = (qq + E * c3 // 3 + E * c2 // 2 - E // 4) % E == 0
                if not sel.any():
                    continue
                z = q[sel].copy()
                for name, tri, dou in (("Q", 1, 1), ("u", -1, 0), ("d", -1, 0), ("D", 1, 0), ("L", 0, 1), ("H", 0, 1)):
                    z[:, R[name]] = (z[:, R[name]] + tri * E * c3 // 3 + dou * E * c2 // 2) % E
                if c2:                                       # H_u must stay at 0: weak centre not allowed alone
                    continue
                assert (z[:, R["u"]] == E // 4).all() and (z[:, h] == 0).all()
                d = unpaired(z, E, R["d"], R["D"], [(E // 4, 3)])[0]
                e = unpaired(z, E, R["e"], R["E"], [(E // 4, 3)])[0]
                li = unpaired(z, E, R["L"], [j for j in R["H"] if j != h], [(E // 4, 3), (0, 1)])[0]
                six = (z[:, R["six"][0]] + z[:, R["sixb"][0]] - E // 2) % E != 0
                w3 = (2 * z[:, R["W3"][0]] - E // 2) % E != 0
                for a in zip(d.tolist(), li.tolist(), e.tolist(), six.tolist(), w3.tolist(), strict=True):
                    hist[a] += 1
                j = int(np.argmin(d + e + li + 3 * six + 2 * w3))
                a = int((d + e + li + 3 * six + 2 * w3)[j])
                if best is None or a < best[0]:
                    best = a, int(d[j]), int(li[j]), int(e[j]), bool(six[j]), bool(w3[j])
            sums["Q equal, u equal, W -> -W"] += len(p)
    print("order", n, dict(sums), "with Q = u = 1/4, H_u = 0:", sum(hist.values()))
    print("pairs that must stay light (d, L, e, sextet, triplet): number of gamma, fewest first")
    for k, v in sorted(hist.items(), key=lambda z: sum(z[0][:3]) + 3 * z[0][3] + 2 * z[0][4])[:12]:
        print("  ", tuple(map(int, k)), v)
    print("fewest", best)


if __name__ == "__main__":
    main(*sys.argv[1:])

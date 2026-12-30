# ruff: noqa: E501
r"""CORE-83: does any measured fact ask for a still left side?  (report core-side.md, R12380 to R12399)

table : left turn of k planes, angle 1/3 or 1/2, right turn 1/3 in three planes: commuting charges, neutral sizes (exact mean of traces), start of the turned class, room left for a quark doublet
quark : largest k with a quark doublet in a turned class, for levels 1 and 2 and every k_Y between 1 and 8/3
write : the same turn at the symmetric point of a plane is a shift: explicit 3 x 3 matrices
m57   : control, level 1: class and left energy of the net quark doublets of M57 (left turned in three planes)
m1    : control, left side with two pairs of planes exchanged: levels, charges and classes of the quark doublets, from the stored fields
Run (seconds): PYTHONPATH=src:agents/opus-5.5-high/scripts CORE_DATA=<folder with the stored data> python core_side.py table | quark | write | m57 | m1
"""
import json
import os
import sys
from collections import Counter
from fractions import Fraction as Q

import numpy as np

DATA = os.environ.get("CORE_DATA", "agents/opus-5.5-high/data")


def sizes(k, n):
    """mean over the powers of (left trace) x (right inner trace); k left planes turned by 1/n, three right planes by 1/3"""
    order = 3 if n == 3 else 6
    c = {(1, 3): Q(-1), (2, 3): Q(-1), (0, 3): Q(2), (0, 2): Q(2), (1, 2): Q(-2)}      # 2 cos(2 pi j / n)
    return sum((22 - 2 * k + k * c[j % n, n]) * 3 * c[j % 3, 3] for j in range(order)) / order


def cost(level3, level2, ky, y=Q(1, 6)):
    """left energy of a colour triplet, weak doublet of hypercharge y"""
    return Q(4, 3) / (level3 + 3) + Q(3, 4) / (level2 + 2) + y * y / ky


def table():
    q = cost(1, 1, Q(5, 3))
    print("quark doublet at levels 1, 1, 5/3 costs", q)
    for n, step in ((3, Q(1, 9)), (2, Q(1, 8))):
        assert step == Q(1, n) * (1 - Q(1, n)) / 2
        print(f"left turn 1/{n}: k, charges 22 - 2k, beyond our four, neutral sizes, start of the turned class, room after a quark doublet")
        for k in range(10):
            print("  ", k, 22 - 2 * k, 18 - 2 * k, sizes(k, n), -1 + k * step, 1 - k * step - q)
            assert sizes(k, n) == (6 * k if n == 3 else 0)


def quark():
    for lv in ((1, 1), (2, 2)):
        for n, step in ((3, Q(1, 9)), (2, Q(1, 8))):
            ks = {int((1 - cost(*lv, Q(10 + i, 10))) / step) for i in range(17)}
            print("levels", lv, f"turn 1/{n}: largest k", ks, "; room without hypercharge", 1 - cost(*lv, Q(1), Q(0)))
    print("charge^2 / 2 of a quark doublet inside our four directions, k_Y from 1 to 8/3:", cost(1, 1, Q(8, 3)), "to", cost(1, 1, Q(1)), "- never 1: an unturned one needs another still direction")


def write():
    w = np.exp(2j * np.pi / 3)
    P, D = np.roll(np.eye(3), 1, 0), np.diag([1, w, w * w])
    F = np.array([[w**(i * j) for j in range(3)] for i in range(3)]) / 3**.5
    assert np.allclose(F.conj().T @ P @ F, D) or np.allclose(F @ P @ F.conj().T, D)
    for nm, g in (("turn", P), ("shift", D)):
        ad = np.kron(g, g.conj())
        z = np.round(np.angle(np.linalg.eigvals(ad)) * 3 / (2 * np.pi)).astype(int) % 3
        c = Counter(z.tolist())
        c[0] -= 1                                                                # the trace is not in SU(3)
        print(nm, "on the 8 currents of SU(3): phases 0, 1/3, 2/3:", c[0], c[1], c[2])
    comm = [np.linalg.matrix_power(P, j) for j in (1, 2)]
    print("the two currents that stay commute:", np.allclose(comm[0] @ comm[1], comm[1] @ comm[0]), "; so commuting charges at the symmetric point: 16 + 3 x 2 =", 16 + 6, ", away from it 16")


def m57():
    import core_m50 as M
    d = json.load(open(f"{DATA}/core_triple.json"))["kept"]
    line, y = np.array(d["one_line"]).reshape(2, 8) / 3, np.array(d["six_Y"]).ravel() / 6
    vec, fer, _ = M.split(M.spectrum([line]))
    S = [np.array(c)[:, :16] for c in M.components(np.c_[vec, np.zeros((len(vec), 8))])]
    print("forces", M.names(vec), "; rank 16 of 22; anomaly", M.anomaly(fer)[0], "; k_Y", 2 * y @ y)
    for a in (s for s in S if len(s) == 2):
        for b in (s for s in S if len(s) == 1):
            n, sign, tab = M.families(fer, *a, b[0], y)
            if n != 3:
                continue
            c, e = Counter(), Counter()
            for k, _, p, m in fer:
                l3, l2 = np.array([p @ a[0], p @ a[1]]), p @ b[0]
                if l2 > .5 and (l3 > -.1).all() and l3.sum() > .5:
                    s = sign if l3[1] < .5 else -sign
                    c[k, "Q" if s == 1 else "conjugate", round(6 * float(p @ y), 3)] += m
                    e[k, round(float(p @ p / 2), 4)] += m
            print("net families", n, "sign", sign, "; colour x weak states (class, kind, 6Y): copies", dict(c), "\n   (class, charge^2/2)", dict(e))
            print("   6 x charge of colour singlets modulo whole:", sorted({round((t[3] + 3 * t[2]) % 6, 2) for t in tab if t[0] == t[1] == 0}))


def m1():
    d = json.load(open(f"{DATA}/a2cubed_551D40AD725A_fields.json"))
    G = np.array(d["gram"], float)
    r, y = np.array(d["sm roots a, b, w"]) / 432, np.array(d["6Y functional (6 q gram y / 432)"])   # the stored list is y itself, as in core_top.py
    print("rank", d["rank"], "; length^2 of the two colour roots and the weak root", [round(float(v @ G @ v), 6) for v in r], "-> levels", [round(2 / float(v @ G @ v), 6) for v in r])
    assert np.abs(r @ G @ y).max() < 1e-6
    print("k_Y = 2 |y|^2 =", round(float(2 * y @ G @ y), 6))
    c = Counter()
    for f in d["fields"]:
        q = np.array(f["charge"]) / 432
        a, b, w = (float(x) for x in np.round(r @ G @ q * 2 / np.array([v @ G @ v for v in r]), 3) + 0.)
        c[f["m"], f["h"], a, b, w, round(float(6 * q @ G @ y), 2) + 0.] += 1
    print("fields", len(d["fields"]))
    for k, v in sorted(c.items()):
        if k[4] == 1 and (k[2], k[3]) in ((1, 0), (0, 1)):
            print("  doublet with colour: class", k[:2], "colour", k[2:4], "6Y", k[5], "x", v)
    z = {(round(float(k[5]), 2), k[4]) for k in c if k[2] == k[3] == 0}
    print("  6 x charge modulo whole of colour singlets:", sorted({round((a + 3 * b) % 6, 2) for a, b in z}))


if __name__ == "__main__":
    for x in sys.argv[1:]:
        print("#", x)
        globals()[x]()

# ruff: noqa: E501
r"""core-twocopies: the second link of the law (report core-twocopies.md, R13401 to R13412)

sum     : energy of the state J that measures the charge, k3/3 + k2/4 + kY/4, for k = 1, 2, 3, ... copies at the ratio 5/3
ladder  : with whole free charge at every mass that energy is a whole number N: every ratio kY/k allowed, by k; what each window keeps; unequal levels
window  : the ratio of strengths (one loop, known particles only) from the Z to the string scale
swap    : cheapest exchange of two and of three copies, vacuum energy, and the rule n = 0 mod 4 for exchanges that close after two turns
m1      : in the stored lattice of M1: J belongs to it, its energy, and where hypercharge sits; exchanged directions of the 21 stored exchanges
Exact fractions except `window`.  `m1` reads stored data: CORE_DATA=<folder with the stored data>.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python core_twocopies.py sum | ladder | window | swap | m1        (seconds)
"""
import sys
from fractions import Fraction as Q
from math import e, log, pi

R = Q(5, 3)


def cost(k3, k2, ky):
    """energy of J: colour, weak force and hypercharge parts"""
    return Q(k3, 3) + Q(k2, 4) + Q(ky) / 4


def ratios(k3, k2, low, high):
    """kY/k2 with cost whole, low < ratio < high"""
    out, n = [], 1
    while (r := (4 * n - 4 * Q(k3, 3) - k2) / k2) < high:
        if r > low:
            out.append((n, r))
        n += 1
    return out


def show(x):
    return ", ".join(f"{r} (N = {n})" for n, r in x) or "none"


def sums():
    for k in range(1, 5):
        c = cost(k, k, R * k)
        print(f"k = {k}: {Q(k, 3)} + {Q(k, 4)} + {R * k / 4} = {c}", "-> a force that joins colour and weak: SU(5)" if c == 1 else "-> a heavy state, no new force")
        assert c == k
    print("k = 1, kY = 17/3:", cost(1, 1, Q(17, 3)))


def ladder():
    windows = {"any ratio above 0 and below 11/3": (Q(0), Q(11, 3)), "wide, 1 to 8/3": (Q(1), Q(8, 3)), "narrow, 1.25 to 1.45": (Q(5, 4), Q(29, 20))}
    for name, w in windows.items():
        print(name)
        for k in range(1, 13):
            print(f"   k = {k}:", show(ratios(k, k, *w)))
    print("literal copies: 2k directions of colour, k of the weak force, one more for hypercharge, 22 in all: k <=", (22 - 1) // 3)
    print("unequal levels up to 4, wide window")
    for k3 in range(1, 5):
        for k2 in range(1, 5):
            if k3 != k2:
                print(f"   k3 = {k3}, k2 = {k2}:", show(ratios(k3, k2, Q(1), Q(8, 3))))


def window():
    # inputs at the Z: 1/alpha = 127.95, sin^2 = 0.2312, alpha_s = 0.118; one loop, no thresholds
    mz, em, s2, a3 = 91.19, 127.95, 0.2312, 0.118
    inv = {"Y": em * (1 - s2), "2": em * s2, "3": 1 / a3}
    b = {"Y": 41 / 6, "2": -19 / 6, "3": -7}
    at = lambda f, m: inv[f] - b[f] * log(m / mz) / (2 * pi)                 # noqa: E731
    for m in (mz, 1e10, 1e13, 2e16, 1e17, 5e17):
        y, w, c = (at(f, m) for f in "Y23")
        print(f"{m:8.2g} GeV: kY/k2 = {y / w:.3f}   k3/k2 = {c / w:.3f}   sin^2 = {w / (w + y):.3f}")
    x = (inv["Y"] - 5 / 3 * inv["2"]) / (b["Y"] - 5 / 3 * b["2"]) * 2 * pi
    m = mz * e ** x
    print(f"5/3 is crossed at {m:.2g} GeV, where k3/k2 = {at('3', m) / at('2', m):.3f}")
    print("sin^2 at the string scale for 5/3, 11/3, 17/3:", *(1 / (1 + r) for r in (R, Q(11, 3), Q(17, 3))))
    print("largest mass searched, 640 GeV, to 5e17 GeV: factor 10 ^", round(log(5e17 / 640, 10), 1))


def swap():
    half = Q(1, 24) + Q(1, 48)
    print("one exchanged direction costs", half, "less; two of three copies: a pair of directions turned a third gives", 2 * (Q(1, 24) - Q(1, 24)) + Q(1, 9))
    for name, d in (("colour + weak", 3), ("colour + weak + one more", 4)):
        print(f"{name}: two copies, {d} directions, {d} x {half} = {d * half}, vacuum {-1 + d * half}; three copies, {2 * d} directions, {d} x 1/9, vacuum {-1 + d * Q(1, 9)}")
    # a plane turned t: -1/12 + t(1 - t)/2
    assert Q(1, 3) * Q(2, 3) / 2 == Q(1, 9) and 2 * Q(1, 2) * Q(1, 2) / 2 / 2 == half * 2
    # 2-elementary discriminant form with q = 0, 1 mod 2: Gauss sum real, so signature n - 4 = 0 mod 4
    print("exchanges that close after two turns, with 4 directions turned on the other side: n =", [n for n in range(23) if (n - 4) % 4 == 0 and n])


def m1():
    import a2cubed_lattices as al
    import core_m1law as cm
    import numpy as np
    M = cm.M1()
    f, lat = M.f, M.lat
    G = np.array(f["gram"], float)
    y, r = np.array(f["6Y functional (6 q gram y / 432)"], float), np.array(f["sm roots a, b, w"]) / 432
    n = [v @ G @ v for v in r]
    colour, weak = 2 * (2 * r[0] + r[1]) / 3 / n[0], r[2] / n[2]
    parts = [float(v @ G @ v) / 2 for v in (colour, weak, y)]
    whole = {}
    for s in (1, -1):                                                         # the two orientations of the colour part
        v = y + weak + s * colour
        z = lat.ip(v, lat.L)
        whole[s] = bool(np.abs(z - z.round()).max() < 1e-4)
        print("J with colour sign", s, ": energy", round(float(v @ G @ v) / 2, 6), "; whole on every vector of the lattice:", whole[s])
    print("parts colour, weak, hypercharge:", [round(p, 6) for p in parts])
    assert sorted(whole.values()) == [False, True] and abs(sum(parts) - 2) < 1e-6
    off = np.cumsum([0] + [int(k) for k in lat.kinds])
    norm = lambda v: [round(float(v[a:b] @ G[a:b, a:b] @ v[a:b]), 4) for a, b in zip(off, off[1:])]                # noqa: E731, B905
    print("blocks", lat.kinds, "exchange", lat.perm)
    for name, v in (("hypercharge", y), ("colour root", r[0]), ("weak root", r[2])):
        print("  ", name, "norm by block", norm(v))
    tab = sorted((int(round(22 - np.trace(v.nu))) // 2, not bool(np.abs(v.chi).max() > 1e-9)) for v in al.cases().values())
    print("21 stored exchanges, (exchanged directions, closes after two turns):", {t: tab.count(t) for t in dict.fromkeys(tab)})
    assert all((d == 4) == c for d, c in tab)


if __name__ == "__main__":
    for a in sys.argv[1:] or ("sum", "ladder", "window", "swap", "m1"):
        print("==", a)
        {"sum": sums}.get(a, globals().get(a))()

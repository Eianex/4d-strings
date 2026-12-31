"""Controls for core-twocuts: which rows can pay the two cuts of the closed trip in D = 8?

String A of core-real8 (R8224, R16380): D = 8, SU(9)^2 x U(1)^2 at level 1, one plane turned by a third on the right, no tachyon.
Phi(tau, z) = net handed count over all left levels with the right side massless = Theta / eta^24, weight -3.
1. A obeys Phi(-1/tau, z/tau) = tau^-3 exp(i pi z^2 / tau) Phi(tau, z); a wrong sign or a missing sector does not.
2. A cut down to the strings neutral under a finite group Z_n of its own charges: closed under joining, so lowest order is
   untouched. Its light coloured matter is one family of quarks. The two cuts and the sum S5/5! = m S3/72 both fail.
3. Another cut-down whose massless sums are all zero and whose two cuts still fail: the two cuts ask more than the light sums.
Seconds. Exact integers for the lists; numpy, double precision, for Phi. Needs core_real8.py (R16380) in the same folder.
"""
# ruff: noqa: E501
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product

import core_real8 as r8
import numpy as np

U = r8.U
THIRD = [U // 3, -U // 3, 0]
V = np.array([*r8.weight(2, 3), *r8.weight(2, 3), *THIRD]) / U
TURN = F(2, 3)
PI = np.pi


# ---------- lists ----------
def nine():
    """The nine weights e_i of the first SU(9): simple chain of roots with p.V whole, and e_i from it. Exact, units 1/U."""
    er = r8.E8[(r8.E8**2).sum(1) == 8] * (U // 2)
    v = np.array(r8.weight(2, 3))
    roots = er[(er @ v) % (U * U) == 0]
    assert len(roots) == 72
    probe = np.array([1009, 757, 523, 311, 199, 101, 43, 17])
    pos = roots[roots @ probe > 0]
    have = {tuple(x) for x in pos}
    simple = [x for x in pos if not any(tuple(x - y) in have for y in pos)]
    ends = [x for x in simple if sum(int(x @ y) == -U * U for y in simple) == 1]
    chain = [ends[0]]
    while len(chain) < 8:
        chain.append(next(y for y in simple if int(y @ chain[-1]) == -U * U and not any((y == c).all() for c in chain)))
    # e_1 = (8 a1 + 7 a2 + ...)/9
    e = [sum((8 - i) * a for i, a in enumerate(chain)) / 9]
    for a in chain:
        e.append(e[-1] - a)
    e = np.array(e) / U
    gram = e @ e.T
    assert np.allclose(gram, np.eye(9) - 1 / 9)
    return e


def vector_of(e, x):
    """h in the span with h.e_i = x_i (sum x_i = 0)."""
    assert sum(x) == 0
    return np.array(x) @ e


def search():
    """Smallest Z_n with phases (a a a b b c1..c4)/n on the 9 that leaves, of the 84 = three-index form, one (3,2), two (3bar,1), no other coloured
    piece (weak doublets without colour are allowed by F2); of the gauge bosons, only gluons and W among the coloured or weak ones."""
    for n in range(2, 30):
        for a, b in product(range(1, n), repeat=2):
            if a == b:
                continue
            c = [-a - b, -2 * a, -2 * a]
            c.append(-(3 * a + 2 * b + sum(c)))
            ok = all((a + b + y) % n for y in c[1:]) and all((2 * a + y) % n for y in (c[0], c[3])) and (3 * a) % n and (2 * a + b) % n and (a + 2 * b) % n
            ok = ok and all((a + y + z) % n for y, z in combinations(c, 2)) and all((a - y) % n and (b - y) % n for y in c)
            ok = ok and a % n and b % n
            if ok:
                return n, [a] * 3 + [b] * 2 + c
    raise ValueError


def light(k, v=TURN):
    """Massless left charges of sector k (norm 2), as floats."""
    ps = r8.join([r8.coset(k * np.array(V[:8] * U).round().astype(int)), r8.coset(k * np.array(V[8:16] * U).round().astype(int)), r8.plane("A2", k > 0, k * np.array(THIRD))])
    return ps[(ps**2).sum(1) == 2 * U * U] / U


def fermions(h=None, sectors=(0, 1, 2)):
    out = []
    for k in sectors:
        for p in light(k):
            for (hand, r), _ in r8.right(k, TURN).items():
                if k == 0 and abs((p @ V - float(r * TURN) + 0.5) % 1 - 0.5) > 1e-9:
                    continue
                if h is None or abs((p @ h + 0.5) % 1 - 0.5) < 1e-9:
                    out.append((hand, p))
    return out


def dynkin(e, p):
    """(colour weights, weak weight) of p under e_1..e_3 and e_4, e_5."""
    x = e @ p[:8]
    return round(x[0] - x[1]), round(x[1] - x[2]), round(x[3] - x[4])


def content(e, states):
    """Highest weights: Counter {(l1, l2, m, hand)} of coloured or weak pieces."""
    w = Counter((*dynkin(e, p), s) for s, p in states)
    size = {(0, 0): "1", (1, 0): "3", (0, 1): "3b", (1, 1): "8", (2, 0): "6", (0, 2): "6b"}
    got = Counter()
    for hand in (1, -1):
        for lam in ((1, 1), (2, 0), (0, 2), (1, 0), (0, 1), (0, 0)):
            for m in (2, 1, 0):
                c = w[(*lam, m, hand)]
                if c <= 0:
                    continue
                got[f"({size[lam]},{m + 1}){'+' if hand > 0 else '-'}"] = c
                for (l1, l2), a in r8.SU3[size[lam]].items():
                    for y in range(-m, m + 1, 2):
                        w[l1, l2, y, hand] -= a * c
    assert not any(w.values()), {k: v for k, v in w.items() if v}
    return dict(got)


def moments(states, z):
    return [sum(s * (p @ z) ** n for s, p in states) for n in (1, 3, 5)]


# ---------- Phi over all levels ----------
N = np.arange(-14, 15)


def eta24(tau):
    q = np.exp(2j * PI * tau)
    return q * np.prod((1 - q ** np.arange(1, 200)) ** 24)


def e8_theta(tau, s, z):
    """Sum over p in E8 + s of q^(p^2/2) e^(2 pi i p.z)."""
    tot = 0
    for half in (0, 0.5):
        x = N[:, None] + half + s[None, :]
        t = np.exp(1j * PI * tau * x**2 + 2j * PI * x * z[None, :])
        sign = np.exp(1j * PI * (N[:, None] + half))
        tot = tot + (np.prod(t.sum(0)) + np.prod((t * sign).sum(0))) / 2
    return tot


A1, A2 = np.array([1, -1, 0]), np.array([0, 1, -1])
W1 = np.array([1, 1, -2]) / 3


def a2_theta(tau, dual, s, z):
    tot = 0
    for g in range(3 if dual else 1):
        p = N[:, None, None] * A1 + N[None, :, None] * A2 + g * W1 + s
        tot = tot + np.exp(1j * PI * tau * (p**2).sum(-1) + 2j * PI * (p @ z)).sum()
    return tot


def lattice(tau, k, z):
    return e8_theta(tau, k * V[:8], z[:8]) * e8_theta(tau, k * V[8:16], z[8:16]) * a2_theta(tau, k > 0, k * V[16:], z[16:])


HANDS = {k: [(hand, float(r * TURN)) for (hand, r), _ in r8.right(k, TURN).items()] for k in range(3)}


def phi(tau, z, weights=(1, 1, 1), group=None):
    if group:
        n, h = group
        return sum(phi(tau, z + j * h, weights) for j in range(n)) / n
    tot = 0
    for j in range(3):
        for hand, rv in HANDS[0]:
            tot += weights[0] * hand * np.exp(-2j * PI * j * rv) * lattice(tau, 0, z + j * V) / eta24(tau) / 3
        for k in (1, 2):
            for hand, _ in HANDS[k]:
                tot += weights[k] * hand * lattice(tau + j, k, z) / eta24(tau + j) / 3
    return tot


def cuts(tau, z, **kw):
    a = phi(-1 / tau, z / tau, **kw)
    b = tau**-3 * np.exp(1j * PI * (z @ z) / tau) * phi(tau, z, **kw)
    return a, b, abs(a - b) / (abs(a) + abs(b))


def main():
    rng = np.random.default_rng(8)
    e = nine()
    full = fermions()
    print("A: charged fermions of hand +/-:", Counter(s for s, _ in full))
    z = rng.normal(size=19) * 0.15
    z[16:] -= z[16:].mean()
    tau = 0.17 + 1.06j
    print("1. two cuts of Phi, relative difference")
    print("   A whole           ", *(f"{cuts(t, z)[2]:.1e}" for t in (tau, 0.31 + 0.97j, -0.2 + 1.2j)))
    print("   A, sectors 1,2 out", f"{cuts(tau, z, weights=(1, 0, 0))[2]:.2f}", " wrong sign", f"{cuts(tau, z, weights=(1, -1, -1))[2]:.2f}", " sector 0 out", f"{cuts(tau, z, weights=(0, 1, 1))[2]:.2f}")
    zz = np.zeros(19)
    zz[:8] = np.array([1.0, 1.0, -2.0, 1.0, -1.0, 0, 0, 0, 0]) @ e
    for label, sec in (("whole", (0, 1, 2)), ("sectors 1,2 out", (0,)), ("sector 0 out", (1, 2))):
        s1, s3, s5 = moments(fermions(None, sec), zz)
        print(f"   light sums, {label:16s} S1 = {s1 + 0.0:.0f}, S5/5! = {s5 / 120:.3f}, m S3/72 = {(zz @ zz) / 144 * s3:.3f}")

    n, x = search()
    h = np.zeros(19)
    h[:8] = vector_of(e, x) / n
    # orientation: the 84 of hand + may be made of e_i + e_j + e_k or of minus that; both keep the same strings
    cut = fermions(h)
    print(f"2. neutral under Z_{n} with phases {x} on the 9:")
    got = content(e, cut)
    print("   light fermions with colour or weak charge:", {k: v for k, v in got.items() if not k.startswith("(1,1)")}, "| neutral of both:", {k: v for k, v in got.items() if k.startswith("(1,1)")})
    vec = [(1, p) for p in light(0) if abs((p @ V + 0.5) % 1 - 0.5) < 1e-9 and abs((p @ h + 0.5) % 1 - 0.5) < 1e-9]
    print("   charged massless vectors:", content(e, vec), "(only gluons and W carry colour or weak charge)")
    cz, wz = np.array([1.0, 1.0, -2.0, 0, 0, 0, 0, 0, 0]), np.array([0, 0, 0, 1.0, -1.0, 0, 0, 0, 0])
    for label, st in (("A whole", full), ("cut down", cut)):
        rows = []
        for w in (0.0, 1.0, 2.0):
            zz = np.zeros(19)
            zz[:8] = (cz + w * wz) @ e
            s1, s3, s5 = moments(st, zz)
            m = (zz @ zz) / 2
            rows.append((round(s1), round(s3), float(round(s5 / 120, 3)), float(round(m * s3 / 72, 3)) + 0.0))
        print(f"   {label:9s} (S1, S3, S5/5!, m S3/72), weak angle 0, 1, 2:", rows)
    print("   two cuts of its Phi:", f"{cuts(tau, z, group=(n, h))[2]:.2f}")
    # lowest order: neutral + neutral -> neutral only; the list is closed. Nothing to compute.

    print("3. a cut-down with all light sums zero")
    ps = np.array([p for _, p in full])
    centre = [1] * 8 + [-8]
    found = None
    for m in range(9, 28, 9):  # centres of the two SU(9), (1, t)/9, and a turn of the inner plane's charges
        for t, u, w in product(range(9), range(m), range(m)):
            g = np.zeros(19)
            g[:8], g[8:16] = vector_of(e, centre) / 9, t * vector_of(e, centre) / 9
            g[16:] = (u * A1 + w * A2) / m
            if (abs((ps @ g + 0.5) % 1 - 0.5) > 1e-9).all():
                found = m, (t, u, w), g
                break
        if found:
            break
    m, label, g = found
    grp = (3 * m, g)  # the shifted charges of the plane have phases in 1/(3m)
    a, b, d = cuts(tau, z, group=grp)
    print(f"   Z_{3 * m}, (t, u, w) = {label}: no light charged handed matter; two cuts differ by {d:.2f}: {abs(a):.3g} and {abs(b):.3g}")
    f1, f2 = abs(phi(1.0j, z, group=grp)), abs(phi(1.2j, z, group=grp))
    print(f"   its Phi starts at q^{np.log(f1 / f2) / (2 * PI * 0.2):.3f}, coefficient {f1 * np.exp(2 * PI * round(np.log(f1 / f2) / (2 * PI * 0.2))):.4g} (not rounding noise)")


if __name__ == "__main__":
    main()

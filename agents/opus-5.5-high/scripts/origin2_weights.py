# ruff: noqa: E501
r"""Chiral matter of a perturbative heterotic vacuum in D dimensions as modular forms (task origin-2).

phi(tau, z) = Tr_R (-1)^F q^(L0 - 1) exp(p.z) counts right-moving Ramond ground states with sign (handedness) and all left states; the D - 2 transverse bosons are included.  Worldsheet supersymmetry makes it holomorphic.
Phi = Delta phi; the coefficient of degree n in z is quasi-modular of weight w = 13 - D/2 + n, modular up to E2 terms that always come with the level form (z,z) = sum k tr F^2.
The only state at q^0 of Phi is the neutral vacuum, so for n > 0 the modular part is a CUSP form; the massless matter is the coefficient of q^1.  Cusp forms: weight 12, 16, 18, 20...; none at 14.
Checked here on the Z3 family: left E8^2 + A2^m, right A2^m turned by 120 degrees, shift V, own lattice code (moments of p.z, no list of states of the whole lattice).  Run: python FILE
"""

import itertools
from fractions import Fraction as F
from math import comb, factorial

import numpy as np

TOP = 4                      # q-orders 0..TOP-1 of Phi, that is norms p^2 <= 2 (TOP - 1)
DEG = 8


def cusp(w):
    """dim S_w(SL2(Z))."""
    if w < 12 or w % 2:
        return 0
    return w // 12 - 1 if w % 12 == 2 else w // 12


def weight(D, n):
    return 13 - D // 2 + n


# ---- series -------------------------------------------------------------------------------------
def mul(a, b):
    out = [0.0] * TOP
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            if i + j < TOP:
                out[i + j] += x * y
    return np.array(out)


def eis(k):
    c = {2: -24, 4: 240, 6: -504}[k]
    return np.array([1.0] + [c * sum(d ** (k - 1) for d in range(1, n + 1) if n % d == 0) for n in range(1, TOP)])


def delta():
    return (mul(mul(eis(4), eis(4)), eis(4)) - mul(eis(6), eis(6))) / 1728


# ---- lattices, coordinates and norms exact in units ------------------------------------------------
def e8_vectors(top):
    """E8 with norm <= top, coordinates times 2, built coordinate by coordinate with the remaining norm."""
    out = []
    for odd in (0, 1):
        vals = np.array([x for x in range(-9, 10) if x % 2 == odd])
        acc = np.zeros((1, 0), int)
        for i in range(8):
            acc = np.c_[np.repeat(acc, len(vals), 0), np.tile(vals, len(acc))]
            acc = acc[(acc**2).sum(1) + odd * (7 - i) <= 4 * top]
        out.append(acc[acc.sum(1) % 4 == 0])
    return np.concatenate(out)


_E8 = {}


def block(kind, w, z, wv):
    """{(36 p^2... as Fraction norm, class of p.V mod 1): moments sum (p.z)^j, j < DEG} over the block lattice (or its dual) + w."""
    top = 2 * (TOP - 1)
    if kind == "E8":
        if not _E8:
            _E8[0] = e8_vectors(14)
        p = _E8[0] / 2 + w
    else:
        r = 9
        g = [(0, 0, 0)] if kind == "A2" else [(0, 0, 0), (1 / 3, 1 / 3, -2 / 3), (2 / 3, -1 / 3, -1 / 3)]
        p = np.array([(i + a, j - i + b, -j + c) for i in range(-r, r + 1) for j in range(-r, r + 1) for a, b, c in g]) + w
    n = np.rint(9 * (p**2).sum(1)).astype(int)
    assert np.allclose(n, 9 * (p**2).sum(1), atol=1e-6)
    keep = n <= 9 * top
    p, n = p[keep], n[keep]
    c = np.rint(9 * (p @ wv)).astype(int) % 9
    x = p @ z
    out = {}
    for key in set(zip(n.tolist(), c.tolist(), strict=True)):
        s = x[(n == key[0]) & (c == key[1])]
        out[key] = np.array([(s**j).sum() for j in range(DEG)])
    return out


def join(a, b):
    out = {}
    for (n1, c1), u in a.items():
        for (n2, c2), v in b.items():
            if n1 + n2 <= 18 * (TOP - 1):
                k = (n1 + n2, (c1 + c2) % 9)
                m = np.array([sum(comb(j, i) * u[i] * v[j - i] for i in range(j + 1)) for j in range(DEG)])
                out[k] = out.get(k, 0) + m
    return out


def shift_e8(norm):
    """3V for each class of E8/3E8 with least norm 0, 2, 4, 6, 8; roots left: 240, 126, 84, 78 and 72 (SU(9))."""
    r = e8_vectors(8) / 2
    n = (r**2).sum(1)
    roots = r[n == 2]
    left = {0: 240, 2: 126, 4: 84, 6: 78, 8: 72}[norm]
    for v in r[n == norm]:
        if (np.rint(roots @ v) % 3 == 0).sum() == left:
            return v / 3
    raise ValueError(norm)


def sectors(e, a, z):
    """Moments by sector: untwisted by class of p.V, twisted k = 1, 2 restricted to integer level."""
    vs = [shift_e8(n) for n in e] + [np.array([1.0, -1, 0]) * t / 3 for t in a]
    kinds = ["E8"] * len(e) + ["A2"] * len(a)
    zs, i = [], 0
    for k in kinds:
        d = 8 if k == "E8" else 3
        zs.append(z[i : i + d])
        i += d
    out = {}
    for k in (0, 1, 2):
        acc = {(0, 0): np.eye(DEG)[0]}
        for kind, v, y in zip(kinds, vs, zs, strict=True):
            acc = join(acc, block(kind if k == 0 or kind == "E8" else "A2*", (0, 1, -1)[k] * v, y, v))
        out[k] = acc
    return out


def genus(D, e, a, z):
    """Phi_n(q), n < DEG, as an array [n][order of q]; the two constants (untwisted, twisted) come from the right side: Ramond ground states of the turned planes."""
    turn = {8: (F(2, 3),), 6: (F(1, 3), F(-1, 3)), 4: (F(1, 3), F(1, 3), F(-2, 3))}[D]
    s = sectors(e, a, z)
    # right index: sum over signs of the turned planes of (product of signs) * projection on r.v = p.V (mod 1); the handedness in space is minus/plus the product
    ind = {}
    for sg in itertools.product((1, -1), repeat=len(turn)):
        c = int(sum(x * y for x, y in zip(sg, turn, strict=True)) / 2 * 9 % 9)
        ind[c] = ind.get(c, 0) + int(np.prod(sg))
    un = np.zeros((DEG, TOP))
    for (n, c), m in s[0].items():
        un[:, n // 18] += ind.get(c, 0) * m
    tw = [np.zeros((DEG, TOP)) for _ in range(2)]
    for k in (1, 2):
        for (n, _), m in s[k].items():
            if n % 18 == 0:
                tw[k - 1][:, n // 18] += m
    return un, tw


def total(D, e, a, z):
    """un + s1 T1 + s2 T2 with s = +-1: a twisted sector has one Ramond ground state (3^(m/2) fixed points / 3^(m/2) volume), whose sign is fixed by CPT (parity of Phi in z) and one coefficient."""
    un, (t1, t2) = genus(D, e, a, z)
    odd = D % 4 == 0
    best = None
    for s in (1, -1):
        phi = un + s * (t1 + (-t2 if odd else t2))
        # modular test on the lowest weight that is not quasi: degree 1 (D = 8: weight 10 -> 0; D = 4: Delta), degree 2 in D = 6 with the constant
        r = residual(D, phi, (np.array(z) ** 2).sum())[0]
        if best is None or r < best[0]:
            best = (r, s, phi)
    return best


def residual(D, phi, z2):
    """phi_n / n! must be a combination of modular forms of weight w and (E2 z2 / 24)^j times the lower ones: exp(E2 (z,z)/24) prefactor.  Returns (largest residual, charge invariants)."""
    e2 = eis(2)
    t = [phi[n] / factorial(n) for n in range(DEG)]
    inv, worst, scale = {}, 0.0, 1.0 + max(abs(x).max() for x in t)
    base = []
    for n in range(DEG):
        # Phi = exp(-E2 z2/24 * -1) * M  ->  M_n = sum_j (-E2 z2/24)^j... sign fixed: theta functions give exp(+E2 z2/24)
        m = np.zeros(TOP)
        p = np.eye(TOP)[0]
        for j in range(n // 2 + 1):
            m = m + mul(p, t[n - 2 * j]) / factorial(j)
            p = mul(p, -e2 * z2 / 24)
        base.append(m)
        w = weight(D, n)
        forms = []
        if w % 2 == 0:
            for i in range(w // 4 + 1):
                if (w - 4 * i) % 6 == 0:
                    f = np.eye(TOP)[0]
                    for _ in range(i):
                        f = mul(f, eis(4))
                    for _ in range((w - 4 * i) // 6):
                        f = mul(f, eis(6))
                    forms.append(f)
        if forms:
            c = np.linalg.lstsq(np.array(forms).T, m, rcond=None)[0]
            r = np.abs(np.array(forms).T @ c - m).max()
        else:
            r = np.abs(m).max()
        worst = max(worst, r / scale)
        inv[n] = (w, cusp(w), m[:3].round(9).tolist())
    return worst, inv


if __name__ == "__main__":
    print("dim of cusp forms of weight 13 - D/2 + n (odd weight: excluded by CPT):")
    for D in (2, 4, 6, 8, 10):
        print("  D =", D, {n: (weight(D, n), cusp(weight(D, n))) for n in range(1, 8)})
    rng = np.random.default_rng(3)
    for D, lst in {8: [((8, 8), (1,)), ((2, 2), (1,)), ((0, 6), (0,)), ((4, 6), (1,)), ((2, 4), (0,)), ((4, 8), (0,))],
                   6: [((2, 0), (1, 1)), ((8, 8), (1, 0)), ((6, 4), (1, 0))], 4: [((6, 0), (0, 0, 0)), ((8, 8), (1, 0, 0)), ((4, 2), (0, 0, 0)), ((6, 8), (1, 1, 0))]}.items():
        for e, a in lst:
            z = rng.normal(size=16 + 3 * len(a)) / 2
            for q in range(16, len(z), 3):
                z[q : q + 3] -= z[q : q + 3].mean()
            r, s, phi = total(D, e, a, z)
            _, inv = residual(D, phi, (z**2).sum())
            print("D =", D, e, a, f"residual {r:.1e}", "twisted sign", s)
            for n in range(DEG):
                if max(map(abs, inv[n][2])) > 1e-7:
                    print("     degree", n, "weight, cusp dim, q^0 q^1 q^2 of the modular part:", inv[n])

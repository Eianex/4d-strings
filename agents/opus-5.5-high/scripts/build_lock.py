# ruff: noqa: E501
r"""build-lock: the order-three current eps_i dZbar_i inside a string  (report build-lock.md, R17147 to R17166)

  close    G+ G- to order two for the current eps_i dZbar_i and for its images under a turn of colour
  centre   exp(2 pi i (B - L)) is the centre of colour on every state of E8; the Z3 string it gives
  string   massless states of that string at the point where the planes carry SU(3)^3; anomalies
  charge   whole charges: planes with and without a force
  locks    vacua in which colour becomes the common part of itself and the planes' SU(3)
  family   the same current with the family SU(3): who is paired with whom, and what the pairing gives
  m55      M55: which of its two colours each family comes from (needs data/core_m50.json, data/core_diag.json)
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python build_lock.py [part ...]
"""
import itertools
import sys
from collections import Counter
from fractions import Fraction as F

import numpy as np

EPS = np.zeros((3, 3, 3))
for _p in itertools.permutations(range(3)):
    EPS[_p] = np.linalg.det(np.eye(3)[list(_p)])


def e8():
    r = [np.array(v) for v in itertools.product((-1, 0, 1), repeat=8) if np.abs(v).sum() == 2]
    r += [np.array(v) / 2 for v in itertools.product((-1, 1), repeat=8) if np.prod(v) == 1]
    return np.array(r, float)


R8 = e8()


def a2_chain():
    """four mutually orthogonal SU(3) inside E8, as pairs of simple roots"""
    out, pool = [], R8
    while len(pool):
        a = pool[0]
        b = pool[np.isclose(pool @ a, -1)][0]
        out.append(np.array([a, b]))
        pool = pool[np.isclose(pool @ a, 0) & np.isclose(pool @ b, 0)]
    return out


A2 = a2_chain()


def weights(s):
    """the three weights of the 3 for simple roots s"""
    w1 = (2 * s[0] + s[1]) / 3
    return np.array([w1, w1 - s[0], w1 - s[0] - s[1]])


def close():
    lam = weights(np.array([[1, -1, 0], [0, 1, -1]], float))
    print("weight of eps:", F(lam[0] @ lam[0] / 2).limit_denominator(9), "; spin of the current: 4/3; content 2 + 6 = 8")
    rng = np.random.default_rng(1)
    q, _ = np.linalg.qr(rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)))
    for name, u in (("identity", np.eye(3)), ("random turn of colour", q)):
        # G_U = U_ij eps_i dZbar_j.  Planes: dZbar_i dZ_j = delta_ij / z^2 + :dZbar_i dZ_j:
        m = u @ u.conj().T                                      # eps_i eps^_j contracted with the planes
        # eps_i eps^_j z^(2/3) = delta + z J_ij + z^2 (...); trace of J_ij vanishes, trace of order two = T
        lead, first = np.trace(m).real, np.abs(m - np.eye(3)).max()
        t = sum(np.outer(x, x) for x in lam) / 2                # quadratic form of the order-two term
        p = np.diag([1, 1, 1]) / 2 - np.ones((3, 3)) / 6        # energy of the two bosons of SU(3)
        pl = np.abs(u.conj().T @ u - np.eye(3)).max()
        print(f"  {name}: norm {lead:.3f} (3c/8 = 3); spin-1 left over {first:.0e}; energy of SU(3) error {np.abs(t - p).max():.0e}; energy of the planes error {pl:.0e}")
        assert abs(lead - 3) < 1e-12 and max(first, pl, np.abs(t - p).max()) < 1e-12
    anti = np.abs(EPS + EPS.transpose(1, 0, 2)).max()
    print("  G+ G+ leading term: eps_i eps_j is antisymmetric, dZbar_i dZbar_j symmetric; sum", anti)


def centre():
    # SO(16) basis: colour = coordinates 0..2, B - L on (red, green, blue, lepton-like) = SU(4) of coordinates 0..2 and 3, 4, 5 spectators
    # SO(10) x SO(6): SO(6) = SU(4) with coordinates 0, 1, 2; colour roots e_i - e_j; B - L = -(2/3)(x0 + x1 + x2)
    bl = np.array([-2 / 3] * 3 + [0] * 5)
    lam = np.array([1 / 3, 1 / 3, -2 / 3, 0, 0, 0, 0, 0])       # centre of colour
    assert np.allclose((R8 @ bl * 3) % 1, 0, atol=1e-9) or np.allclose(np.round(R8 @ bl * 3), R8 @ bl * 3)
    ok = [np.allclose(np.round(R8 @ (bl - s * lam)), R8 @ (bl - s * lam)) for s in (1, -1)]
    print("B - L minus +-(centre of colour) is whole on the 240 roots of E8:", ok)
    c = Counter(str(F(x).limit_denominator(9)) for x in R8 @ bl)
    print("  values of B - L on the roots:", dict(c))
    keep = np.isclose(np.round(R8 @ bl), R8 @ bl)
    print("  roots left by exp(2 pi i (B - L)):", int(keep.sum()), "+ 8 =", int(keep.sum()) + 8, "= SU(3) x E6 (8 + 78)")
    assert any(ok) and keep.sum() == 78
    print("  |B - L|^2 / 2 =", F(bl @ bl / 2).limit_denominator(9), "; |centre|^2 / 2 =", F(lam @ lam / 2).limit_denominator(9), "; differ by a vector of E8")


def tri(p, s):
    """SU(3) content of a weight: '1', '3', '3b' or 'adj'"""
    n = np.round(s @ p).astype(int)
    q = (n[0] + 2 * n[1]) % 3
    nz = bool(np.any(n))
    return ("1" if not nz else "adj") if q == 0 else ("3" if q == 1 else "3b")


def model():
    """left lattice E8 + E6; colour = A2[0] of the first E8, planes' E6 = commutant of A2[0] in a second E8"""
    lc = weights(A2[0])[0]
    l1 = weights(A2[1])[0]
    r6 = R8[np.isclose(R8 @ A2[0].T, 0).all(1)]
    # E6*: projections of E8 vectors of norm 2 and 4 orthogonal to A2[0]
    pr = np.eye(8) - A2[0].T @ np.linalg.inv(A2[0] @ A2[0].T) @ A2[0]
    s6 = np.unique(np.round(np.r_[np.zeros((1, 8)), R8, (R8[:, None] + R8[None]).reshape(-1, 8)] @ pr, 9), axis=0)
    s8 = np.unique(np.r_[np.zeros((1, 8)), R8, (R8[:, None] + R8[None]).reshape(-1, 8)], axis=0)
    s8 = s8[(s8**2).sum(1) < 4.1]
    out = Counter()

    def lab(p8, p6):
        rest = p8 - A2[0].T @ np.linalg.solve(A2[0] @ A2[0].T, A2[0] @ p8)
        n = round(3 * float(rest @ rest))
        e = {0: "1", 4: "27", 6: "78"}[n]
        return (tri(p8, A2[0]), e, *(tri(p6, s) for s in A2[1:]))
    # unturned matter: phase of the shift = one third, three planes on the right
    for p8 in R8:
        if np.isclose((p8 @ lc) % 1, 1 / 3):
            out["U", *lab(p8, np.zeros(8))] += 3
    for p6 in r6:
        if np.isclose((p6 @ l1) % 1, 1 / 3):
            out["U", *lab(np.zeros(8), p6)] += 3
    a, b = s8 + lc, s6 + l1
    na, nb = (a**2).sum(1) / 2, (b**2).sum(1) / 2
    print("lowest weights in the turned sector: E8", sorted({round(x, 3) for x in na})[:3], " planes", sorted({round(x, 3) for x in nb})[:3])
    for wa, wb in ((1 / 3, 2 / 3), (2 / 3, 1 / 3)):
        for p8 in a[np.isclose(na, wa)]:
            for p6 in b[np.isclose(nb, wb)]:
                out["T", *lab(p8, p6)] += 3
    vec = [("E8", p) for p in R8 if np.isclose(np.round(p @ lc), p @ lc)] + [("E6", p) for p in r6 if np.isclose(np.round(p @ l1), p @ l1)]
    return out, len(vec) + 14


DIM = {"1": 1, "3": 3, "3b": 3, "27": 27, "adj": 8, "78": 78}


def fields():
    out, nv = model()
    reps = {}
    for k, n in out.items():
        reps[k] = n // int(np.prod([DIM[x] for x in k[1:]]))
        assert n % int(np.prod([DIM[x] for x in k[1:]])) == 0
    return reps, nv


def string():
    reps, nv = fields()
    print("gauge bosons:", nv, "= SU(3) + E6 + SU(3)^3 = 8 + 78 + 24 (the second E8 is a spectator)")
    print("(sector, colour, E6, plane SU(3) 1, 2, 3): copies")
    for k, n in sorted(reps.items()):
        print("  ", k, n)
    for j, name in ((1, "colour"), (3, "plane 1"), (4, "plane 2"), (5, "plane 3")):
        s = sum(n * int(np.prod([DIM[x] for i, x in enumerate(k) if i not in (0, j)])) * (1 if k[j] == "3" else -1 if k[j] == "3b" else 0) for k, n in reps.items())
        print(f"  cubic anomaly of {name}: {s}")
        assert s == 0


def charge():
    reps, _ = fields()
    print("remainder modulo 1 of the electric charge: quark +2/3, colourless whole.  Unknown remainders: x on the 27, y on the 3 of each plane force, in thirds")
    sgn = {"1": 0, "3": 1, "3b": -1, "27": 1}
    for name, ys in (("planes without a force (any size)", (0,)), ("planes with SU(3)^3", (0, 1, 2))):
        good = []
        for x in range(3):
            for y in itertools.product(ys, repeat=3):
                if all((x * sgn[k[2]] + sum(a * sgn[b] for a, b in zip(y, k[3:], strict=True)) - 2 * sgn[k[1]]) % 3 == 0 for k in reps):
                    good.append((x, y))
        print("  ", name, ": solutions", good)
    print("   without a force on the planes the 81 (3b, 1) have charge 0 and colour: loose thirds")


# ---- vacua
def gens():
    g = []
    for i, j in ((0, 1), (0, 2), (1, 2)):
        a = np.zeros((3, 3), complex)
        a[i, j] = a[j, i] = 0.5
        b = np.zeros((3, 3), complex)
        b[i, j], b[j, i] = -0.5j, 0.5j
        g += [a, b]
    return [*g, np.diag([.5, -.5, 0]).astype(complex), np.diag([1, 1, -2]).astype(complex) / np.sqrt(12)]


GEN = gens()


def act(t, c, ax, bar):
    m = -t.conj() if bar else t
    return np.moveaxis(np.tensordot(m, c, axes=(1, ax)), 0, ax)


def look(name, c):
    """c[r, colour (3b), 3 of plane a, 3 of plane b]: D, cubic F, masses of the 24 force bosons"""
    d, rows = [], []
    for ax in (1, 2, 3):
        for t in GEN:
            v = act(t, c, ax, ax == 1)
            rows.append(v.ravel())
            d.append(np.vdot(c, v).real)
    f = np.einsum("rst,abc,def,ghi,sbeh,tcfi->radg", EPS, EPS, EPS, EPS, c, c)
    rows = np.array(rows)
    m2 = np.linalg.eigvalsh((rows.conj() @ rows.T).real)
    norm = np.vdot(c, c).real
    # generators that act on colour among the massless ones
    w, vec = np.linalg.eigh((rows.conj() @ rows.T).real)
    zero = vec[:, w < 1e-9]
    col = np.linalg.matrix_rank(zero[:8], tol=1e-7) if zero.shape[1] else 0
    print(f"  {name}: |D| {np.linalg.norm(d):.1e}; |F| {np.linalg.norm(f):.1e}; massless force bosons {zero.shape[1]} of 24, of them with a part in colour {col}; heavy ones, 2 M^2 / (g^2 |v|^2):",
          dict(Counter(round(float(2 * x / norm), 3) for x in m2 if x > 1e-9)))
    return np.linalg.norm(d), np.linalg.norm(f), zero.shape[1], col


def locks():
    print("which common parts of colour with the planes leave some lock field neutral (1 = same, -1 = conjugate, 0 = apart):")
    for s in itertools.product((0, 1, -1), repeat=3):
        if any(s) and list(s) == sorted(s, key=lambda x: (x == 0, -x)):
            n = [p for p in ((0, 1), (0, 2), (1, 2)) if (-1 + s[p[0]] + s[p[1]]) % 3 == 0 and (s[p[0]] or s[p[1]])]
            print("   planes", s, "colour level", 1 + sum(map(abs, s)), "; neutral field in (3b; planes a, b):", [(a + 1, b + 1) for a, b in n])
    d = np.eye(3)
    c = np.zeros((3, 3, 3, 3))
    c[0] = EPS
    a = look("three by three, eps_abc, one copy", c)
    assert a[0] < 1e-9 and a[1] < 1e-9 and a[2:] == (8, 8)
    c = np.zeros((3, 3, 3, 3))
    c[0] = np.einsum("ia,ib->iab", d, d)
    a = look("the current's own particle, sum_i (i, i, i), one copy", c)
    assert a[0] < 1e-9 and a[1] < 1e-9
    c = np.zeros((3, 3, 3, 3))
    c[0, :, :, 0] = d
    look("pair, delta_ia, one copy", c)
    c = np.einsum("ia,rb->riab", d, d)
    look("pair, delta_ia, three copies", c)
    # content after the eps lock: colour' = colour = conjugate of planes 1 and 2
    n3 = 3 * 27 + 2 * 3 * 27                                   # (3,27) and the two (3b_a, 27)
    n36 = 3 * 3 * 3                                            # U, C_1, C_2 -> (3 + 6b) x 3 of plane 3
    print("after eps_abc: triplets", n3 + n36, ", 6b", n36, ", 10b 3, antitriplets 0; anomaly", n3 + n36 - 7 * n36 - 27 * 3)
    assert n3 + n36 - 7 * n36 - 81 == 0


def family():
    # left weight-one states whose phase w cancels the right plane; 3 right planes each.  Torus of any size.
    lc = weights(A2[0])[0]
    fam = sum(1 for p in R8 if np.isclose((p @ lc) % 1, 1 / 3))     # (3, 27)
    print("unturned: families", 3 * fam // 27, "= 3 of the family force x 3 right planes; sizes and shapes of the planes when the left planes turn too:", 3 * 3, "; when only the right side turns:", 0)
    print("turned: families (1, 27)", 27, "; particles of the current G_(-2/3)|point>:", 27, "(trace of 3b x 3 vibrations, one per fixed point)")
    # E8 roots that are a 3 of the lock SU(3): is there one blind to a level-one colour x weak x Y taken from the rest?
    r6 = R8[np.isclose(R8 @ A2[0].T, 0).all(1)]
    x = next(p for p in R8 if tri(p, A2[0]) == "3")
    so10 = r6[np.isclose(r6 @ x, 0)]
    print("dressing with a neutral field: the 3 x 27 root", x.tolist(), "is blind to", len(so10), "roots of E6 (SO(10) has 40)")
    assert len(so10) == 40
    m = np.einsum("abc,ijk,ai->bjck", EPS, EPS, np.eye(3)).reshape(9, 9)
    print("three-field coupling eps_abc eps_ijk = third derivative of det T, T = 3 x 3 matrix of sizes.  Mass pattern of the nine by direction of the Higgs:")
    for name, h in (("locked, delta_ai", np.eye(3)), ("one family, rank one", np.diag([1., 0, 0])), ("rank two", np.diag([1., 1, 0]))):
        mm = np.einsum("abc,ijk,ai->bjck", EPS, EPS, h).reshape(9, 9)
        print("  ", name, ":", dict(Counter(np.round(np.linalg.svd(mm)[1], 6).tolist())))
    t = np.random.default_rng(2).normal(size=(3, 3))
    assert np.isclose(np.einsum("abc,ijk,ai,bj,ck", EPS, EPS, t, t, t), 6 * np.linalg.det(t))
    w = np.linalg.eigvalsh(m)
    assert np.allclose(sorted(w), [-1] * 5 + [1] * 3 + [2])
    rows = np.array([(-t.conj()).ravel() for t in GEN])             # 3b on delta: D and masses
    d = [np.trace(t).real for t in GEN]
    print("lock on, delta_ai: |D|", round(float(np.linalg.norm(d)), 12), "; family bosons, relative M^2:", dict(Counter(np.round(np.linalg.eigvalsh((rows.conj() @ rows.T).real), 6).tolist())), "; E6 untouched")


def m55():
    import core_diag as D
    import core_m50 as M
    import core_m55 as K
    st = M.spectrum(K.string())
    _, fer, sca = M.split(st)
    k = K.readings()[0]
    col, weak, y, sg = np.array(k["colour"]), np.array(k["weak"]), np.array(k["6Y"]) / 6, k["sign"]
    P, m = np.array([p for _, _, p, _ in fer]), np.array([m for *_, m in fer])
    lab = D.labels(P, col, weak, y, sg)

    def copy(p):
        t = []
        for s in col:
            n = np.round(s @ p).astype(int)
            t.append("0" if not n.any() else {0: "8", 1: "3", 2: "3b"}[int((n[0] + 2 * n[1]) % 3)])
        return tuple(t)
    print("M55, fermions by (colour 1, colour 2); copies of one weight, field and mirror")
    for nm, a in {"Q": (0, 1, 1, 1), "u": (1, 0, 0, -4), "d": (1, 0, 0, 2)}.items():
        a = a if sg == 1 else M.CJ(a)
        a = (a[0], a[1], a[2], sg * a[3])
        c = Counter()
        for i in np.nonzero((lab == a).all(1))[0]:
            c[copy(P[i]), "field"] += int(m[i])
        for i in np.nonzero((lab == tuple(-x for x in a)).all(1))[0]:
            c[copy(P[i]), "mirror"] += int(m[i])
        print("  ", nm, dict(c))


if __name__ == "__main__":
    for part in sys.argv[1:] or ["close", "centre", "string", "charge", "locks", "family"]:
        print("==", part)
        globals()[part]()

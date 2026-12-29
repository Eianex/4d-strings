"""String 122 (SO(10)_3 x SU(3)_1 x U(1)^3, 9 + 6 families, fifteen 10, three 45): one vacuum of the
exact cubic terms plus all quartic terms with two vevs, with every component of every multiplet.

Couplings: one free number per invariant, the same for the three classes of the third plane and
symmetric under their exchanges (proved in the report); no other relation is assumed.
Prints F and D terms, the massless states with their Standard Model charges, and the first-order
quark and lepton masses.  Run: python m26_s122.py [SEED]
"""

import itertools
import sys
from collections import Counter

import numpy as np


def clifford():
    x = np.array([[0, 1], [1, 0]], complex)
    y = np.array([[0, -1j], [1j, 0]])
    z = np.diag([1.0 + 0j, -1.0])
    one = np.eye(2)
    out = []
    for k in range(5):
        for s in (x, y):
            m = np.eye(1)
            for j in range(5):
                m = np.kron(m, z if j < k else s if j == k else one)
            out.append(m)
    return out


GAMMA = clifford()
CHIR = np.eye(32, dtype=complex)
for _g in GAMMA:
    CHIR = CHIR @ _g
CHIR = CHIR * (-1j) ** 5
if abs(CHIR @ CHIR - np.eye(32)).max() > 1e-9:
    raise ValueError
# the chirality that holds the state with the five weights -1/2
PLUS = np.nonzero(np.diag(CHIR).real < 0)[0]
PAIRS = list(itertools.combinations(range(10), 2))
# C with C Gamma C^-1 = +- Gamma^T: product of the five symmetric or of the five antisymmetric ones
CONJ = np.eye(32, dtype=complex)
for _g in GAMMA:
    if abs(_g - _g.T).max() < 1e-9:
        CONJ = CONJ @ _g


def generators():
    """[(10 x 10, 16 x 16)] for the 45 rotations; both hermitian."""
    out = []
    for a, b in PAIRS:
        v = np.zeros((10, 10), complex)
        v[a, b], v[b, a] = -1j, 1j
        s = -0.5j * GAMMA[a] @ GAMMA[b]
        out.append((v, s[np.ix_(PLUS, PLUS)]))
    return out


GEN = generators()
# F F' H: F^T (C Gamma^a) F'; G lives in the dual of the 16, so G G' H uses the conjugate tensor
YUK = np.array([(CONJ @ g)[np.ix_(PLUS, PLUS)] for g in GAMMA])
SPIN = np.array([s for _, s in GEN])  # (45, 16, 16): G S F = G_i S^A SPIN[A]_ij F_j
VECT = np.array([v for v, _ in GEN])  # H S H' = H_a S^A VECT[A]_ab H'_b (times i, antisymmetric)


def cartan(k):
    """Rotation in the plane (2k, 2k + 1) as an index of PAIRS."""
    return PAIRS.index((2 * k, 2 * k + 1))


def weights():
    """(five eigenvalues) of the sixteen states; with standard colour = planes 0, 1, 2."""
    return np.array([np.diag(GEN[cartan(k)][1]).real for k in range(5)]).T


class Theory:
    def __init__(self, seed):
        self.rng = np.random.default_rng(seed)
        size = {"F": 16, "f": 16, "G": 16, "g": 16, "H": 10, "h": 10, "S": 45, "N": 1}
        names = [f"F{i}" for i in (1, 2, 3)] + [f"f{i}" for i in (1, 2, 3)] + ["F4", "F8+", "F8-"]
        names += [f"G{i}" for i in (1, 2, 3)] + [f"g{i}" for i in (1, 2, 3)]
        names += [f"H{i}{s}" for i in (1, 2, 3) for s in "+-"] + [f"h{i}" for i in (1, 2, 3)]
        names += [f"Hb{i}{s}" for i in (1, 2, 3) for s in "+-"] + ["S1+", "S1-", "S2"]
        names += ["N4+", "N4-", "N11"] + [f"Nv{i}" for i in (1, 2, 3)]
        names += [f"Nn{i}{s}" for i in (1, 2, 3) for s in "+-"]
        self.at, self.names, n = {}, names, 0
        for x in names:
            self.at[x] = slice(n, n + size[x[0]])
            n += size[x[0]]
        self.n = n
        self.terms = []
        self.build()

    def number(self):
        return float(self.rng.uniform(0.6, 1.4))

    def add(self, c, tensor, *fields):
        self.terms.append((c, tensor, fields))

    def build(self):
        dot, sym = np.eye(10), YUK
        one = np.eye(16)
        yuk = np.moveaxis(sym, 0, 2)  # F F' H
        dual = yuk.conj()
        hsh = np.moveaxis(VECT, 0, 1)  # H S H'
        gsf = np.moveaxis(SPIN, 0, 1)  # G S F
        other = {"+": "-", "-": "+"}
        c = {k: self.number() for k in "abcdefghijklmnop"}
        d = {k: self.number() for k in "abcdefghij"}
        self.c, self.d = c, d
        for i in (1, 2, 3):
            for s in "+-":
                o = other[s]
                self.add(c["a"], dot[:, :, None], f"H{i}{s}", f"Hb{i}{o}", "N11")
                self.add(c["b"], hsh, f"H{i}{s}", "S2", f"Hb{i}{o}")
                self.add(c["c"], dot[:, :, None], f"h{i}", f"Hb{i}{s}", "N4" + s)
                self.add(c["d"], hsh, f"h{i}", "S1" + s, f"Hb{i}{s}")
                self.add(c["i"], one[:, :, None], f"g{i}", "F8" + s, f"Nn{i}{s}")
                self.add(c["n"], yuk, f"F{i}", "F8" + o, f"Hb{i}{s}")
                self.add(
                    d["a"], np.eye(45)[:, :, None, None], "S1" + o, "S2", f"Nn{i}{s}", f"Nv{i}"
                )
                self.add(d["b"], np.ones((1, 1, 1, 1)), "N4" + o, "N11", f"Nn{i}{s}", f"Nv{i}")
            self.add(c["g"], one[:, :, None], f"g{i}", f"f{i}", "N11")
            self.add(c["h"], gsf, f"g{i}", "S2", f"f{i}")
            self.add(c["l"], one[:, :, None], "G2", f"f{i}", f"Nv{i}")
            self.add(c["m"], dual, "G1", f"g{i}", f"h{i}")
            self.add(d["c"], one[:, :, None, None], "G1", f"F{i}", f"Nv{i}", "N11")
            self.add(d["d"], gsf[:, :, :, None], "G1", "S2", f"F{i}", f"Nv{i}")
            for j, k in ((1, 2), (2, 3), (3, 1)):
                left = 6 - j - k
                if left != i:
                    continue
                for p, q in ((j, k), (k, j)):
                    self.add(c["o"], yuk, f"F{i}", f"f{p}", f"h{q}")
                    for s in "+-":
                        self.add(c["e"], dot[:, :, None], f"H{p}{s}", f"h{q}", f"Nn{i}{s}")
        for s in "+-":
            self.add(c["j"], one[:, :, None], "G3", "F8" + s, "N4" + s)
            self.add(c["k"], gsf, "G3", "S1" + s, "F8" + s)
        self.add(c["p"], one[:, :, None], "G3", "F4", "N11")
        self.add(c["f"], gsf, "G3", "S2", "F4")

    def contract(self, tensor, fields, phi, keep):
        t = np.asarray(tensor, complex)
        for axis in range(len(fields) - 1, -1, -1):
            if axis not in keep:
                t = np.tensordot(t, phi[self.at[fields[axis]]], axes=(axis, 0))
        return t

    def slopes(self, phi):
        out = np.zeros(self.n, complex)
        for c, t, f in self.terms:
            for a in range(len(f)):
                out[self.at[f[a]]] += c * self.contract(t, f, phi, (a,))
        return out

    def masses(self, phi):
        out = np.zeros((self.n, self.n), complex)
        for c, t, f in self.terms:
            for a, b in itertools.combinations(range(len(f)), 2):
                m = c * self.contract(t, f, phi, (a, b))
                out[self.at[f[a]], self.at[f[b]]] += m
                out[self.at[f[b]], self.at[f[a]]] += m.T
        return out

    def rotate(self, k):
        """The generator k on all the fields."""
        out = np.zeros((self.n, self.n), complex)
        v, s = GEN[k]
        adj = np.array([[np.trace((x @ v - v @ x) @ y) / 2 for y, _ in GEN] for x, _ in GEN])
        for x in self.names:
            r = {"F": s, "G": -s.T, "H": v, "S": adj, "N": np.zeros((1, 1))}[x[0].upper()]
            out[self.at[x], self.at[x]] = r
        return out


X_CHARGE = {"F1": -1, "f": -1, "F4": 3, "F8": 3, "G": -3, "g": 1, "H": 2, "h": 2, "Hb": -2, "S": 0}


def extra(name):
    """(X, two charges of the third plane) of a field."""
    e = {"1": (-1, 0), "2": (0, -1), "3": (1, 1)}
    kind = name.rstrip("+-").rstrip("0123456789")
    if name in ("F4", "F8+", "F8-"):
        return 3, 0, 0
    if kind in ("G", "S") or name in ("N4+", "N4-", "N11"):
        return (-3 if kind == "G" else 0), 0, 0
    x = {"F": -1, "f": -1, "g": 1, "H": 2, "h": 2, "Hb": -2, "Nv": 4, "Nn": -4}[kind]
    y = e[name.rstrip("+-")[-1]]
    s = -1 if kind in ("g", "Hb", "Nv") else 1
    return x, s * y[0], s * y[1]


def vacuum(th, x=0.2, t1=0.2, s2=(0.45, 0.15), sign=1.0, tune=True):
    """n = (1, -1, r), F = (1, 1, 0), nu = sqrt 2 (1, -1, -r / sqrt 2), r^2 = 2 sqrt 2, all times x.
    S = t T3R + b (B-L).  N11 is fixed by the slope of F and G1, one relation between N4 and S1 by
    the slope of nu and n; N4 itself is chosen (tune) so that the doublets h stay light."""
    w = weights()
    # B-L = -2/3 (w0 + w1 + w2), T3R = (w3 + w4) / 2; the neutral state has T3R = -1/2, B-L = 1
    nu = next(i for i in range(16) if (w[i] < 0).all())
    phi = np.zeros(th.n, complex)
    r = 8**0.25
    root2 = 2**0.5
    for i, (n, f, v) in enumerate(
        zip((1, -1, r), (1, 1, 0), (root2, -root2, -r), strict=True), start=1
    ):
        phi[th.at[f"Nn{i}+"]] = n * x
        phi[th.at[f"Nv{i}"]] = v * x
        phi[th.at[f"F{i}"].start + nu] = f * x
    phi[th.at["G1"].start + nu] = root2 * x
    bl, t3 = np.zeros(45), np.zeros(45)
    for k in range(3):
        bl[cartan(k)] = -2 / 3
    for k in (3, 4):
        t3[cartan(k)] = 1 / 2
    phi[th.at["S2"]] = s2[0] * t3 + s2[1] * bl
    value = sum(phi[th.at["S2"]][cartan(k)] * w[nu, k] for k in range(5))
    n11 = -th.d["d"] / th.d["c"] * value
    phi[th.at["N11"]] = n11
    c, d = th.c, th.d
    n4 = sign * c["d"] * c["b"] * t1 * s2[0] / 4 / (c["c"] * c["a"] * n11) if tune else 0.0
    # d_a (t1 t2 / 2 + 4 b1 b2 / 3) + d_b N4 N11 = 0
    b1 = -(d["b"] / d["a"] * n4 * n11 + t1 * s2[0] / 2) * 3 / 4 / s2[1]
    phi[th.at["N4-"]] = n4
    phi[th.at["S1-"]] = t1 * t3 + b1 * bl
    return phi, nu


def charges(th):
    """Diagonal charges (w0..w4) of every component in a basis that diagonalises the Cartan."""
    basis = np.zeros((th.n, th.n), complex)
    q = np.zeros((th.n, 5))
    cart = [cartan(k) for k in range(5)]
    mix = np.array([1, 2**0.5, 3**0.5, 5**0.5, 7**0.5])
    for x in th.names:
        a = th.at[x]
        blocks = [th.small[k][a, a] for k in cart]
        _, u = np.linalg.eigh(sum(m * b for m, b in zip(mix, blocks, strict=True)))
        basis[a, a] = u
        q[a] = np.array([np.diag(u.conj().T @ b @ u).real for b in blocks]).T
    return basis, q


def label(q):
    """(colour triality class, T3L, Y) from the five weights."""
    t3l, t3r = (q[3] - q[4]) / 2, (q[3] + q[4]) / 2
    bl = -2 / 3 * (q[0] + q[1] + q[2])
    col = tuple(np.round(q[:3] - q[:3].mean(), 3) + 0.0)
    return col, round(float(t3l), 3) + 0.0, round(float(t3r + bl / 2), 3) + 0.0


def name(col, t3l, y):
    n = {0: "singlet", 1: "colour"}[int(any(abs(c) > 1e-6 for c in col))]
    return n, t3l, y


def main(seed=0):
    th = Theory(seed)
    phi, nu = vacuum(th)
    f = th.slopes(phi)
    print("fields", th.n, "| largest F", f"{abs(f).max():.1e}")
    th.small = [th.rotate(k) for k in range(45)]
    d = [np.vdot(phi, g @ phi).real for g in th.small]
    ex = np.zeros((th.n, 3))
    for x in th.names:
        ex[th.at[x]] = extra(x)
    d += [float(abs(phi) ** 2 @ ex[:, k]) for k in range(3)]
    print("largest D", f"{max(abs(np.array(d))):.1e}")
    h = th.masses(phi)
    gauge = np.array([g @ phi for g in th.small] + [ex[:, k] * phi for k in range(3)])
    print("W invariant:", f"{abs(gauge @ h).max():.1e}", "| broken directions", rank(gauge))
    basis, q = charges(th)
    hb = basis.T @ h @ basis
    gb = gauge @ basis.conj()
    keys = [label(x) for x in q]
    sm = Counter()
    lines = []
    # a mass joins a charge with its opposite
    for key in sorted(set(keys)):
        idx = [i for i, k in enumerate(keys) if k == key]
        col, t3l, y = key
        opp = tuple(-c + 0.0 for c in col), -t3l + 0.0, -y + 0.0
        jdx = [i for i, k in enumerate(keys) if k == opp]
        s = np.linalg.svd(hb[np.ix_(idx, jdx)])[1]
        zero = len(idx) - int((s > 1e-10).sum())
        eaten = rank(gb[:, idx])
        sm[key] = zero - eaten
        lines.append((key, len(idx), zero, eaten, s))
    show = {
        "Q (3,2,1/6)": ((0.667, -0.333, -0.333), 0.5, 0.167),
        "conjugate of Q": ((-0.667, 0.333, 0.333), 0.5, -0.167),
        "u^c": ((-0.667, 0.333, 0.333), 0.0, -0.667),
        "conjugate of u^c": ((0.667, -0.333, -0.333), 0.0, 0.667),
        "d^c": ((-0.667, 0.333, 0.333), 0.0, 0.333),
        "conjugate of d^c": ((0.667, -0.333, -0.333), 0.0, -0.333),
        "L or H_d": ((0.0, 0.0, 0.0), 0.5, -0.5),
        "H_u": ((0.0, 0.0, 0.0), 0.5, 0.5),
        "e^c": ((0.0, 0.0, 0.0), 0.0, 1.0),
        "conjugate of e^c": ((0.0, 0.0, 0.0), 0.0, -1.0),
        "(3,2,-5/6)": ((0.667, -0.333, -0.333), 0.5, -0.833),
        "octet (one root)": ((1.0, -1.0, 0.0), 0.0, 0.0),
        "weak triplet": ((0.0, 0.0, 0.0), 1.0, 0.0),
        "neutral": ((0.0, 0.0, 0.0), 0.0, 0.0),
    }
    by = {k: (n, z, e, s) for k, n, z, e, s in lines}
    for text, key in show.items():
        hit = [k for k in by if np.allclose(k[0], key[0], atol=2e-3) and k[1:] == key[1:]]
        n, z, e, s = by[hit[0]] if hit else (0, 0, 0, np.zeros(0))
        low = sorted(float(v) for v in s if v > 1e-10)[:3]
        print(
            f"  {text:18s} fields {n:3d} massless {z - e:2d} eaten {e} lightest masses",
            " ".join(f"{v:.1e}" for v in low),
        )
    return th, phi, hb, basis, q


def exact():
    """The conditions F = 0 and D = 0 in closed form; all must simplify to zero."""
    import sympy as sp

    r, two = 8 ** sp.Rational(1, 4), sp.sqrt(2)
    n, f, v = (1, -1, r), (1, 1, 0), (two, -two, -r)
    y = {0: (-1, 0), 1: (0, -1), 2: (1, 1)}
    out = [
        sum(a * b for a, b in zip(n, v, strict=True)),
        sum(a * b for a, b in zip(f, v, strict=True)),
    ]
    out.append(4 * sum(a**2 for a in v) - 4 * sum(a**2 for a in n) - sum(a**2 for a in f) - 3 * 2)
    for k in (0, 1):
        out.append(sum(y[i][k] * (n[i] ** 2 + f[i] ** 2 - v[i] ** 2) for i in range(3)))
    out.append(sum(a**2 for a in f) - 2)
    a, b, t1, t2, b2, n4, n11 = sp.symbols("a b t1 t2 b2 n4 n11", nonzero=True)
    b1 = -(b / a * n4 * n11 + t1 * t2 / 2) * sp.Rational(3, 4) / b2
    out.append(a * (t1 * t2 / 2 + sp.Rational(4, 3) * b1 * b2) + b * n4 * n11)
    out = [sp.simplify(x) for x in out]
    if any(x != 0 for x in out):
        raise ValueError(out)
    return "F and D vanish in closed form"


def rank(m, tol=1e-9):
    return int((np.linalg.svd(m)[1] > tol).sum()) if m.size else 0


if __name__ == "__main__":
    print(exact())
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 0)

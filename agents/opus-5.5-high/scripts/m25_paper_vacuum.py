# ruff: noqa: E501, E741
r"""M25: a vacuum with F = 0 (cubic and quartic terms) and D = 0 for ALL hidden generators, one light Higgs pair and a separated top  (task m25-paper)

Hidden group outside the confining SU(4): SU(4)' x SU(3) x SU(2)_A x SU(2)_B x U(1)^8.  Neutral multiplets (chirality left, copies 3):
planes  F (3,2A)  S (3b)  D (2A)  K (4,2B);  T1  T (3b)  N1 (2B)  v  E (2A)  G (2A)  ph;  T2  N2 (2B)  Z (2A)  M (2B)  ga  be;  T0  L (6)  A (4b)  B (4b)  al  R (3b,2B).
W3 = F S D + ga N2 M + v E G + L A B;  W4 = C [S T M R + F Z N1 R + F E N2 R + K N1 A be + K N2 A ph + K v M B + D v Z al].
Doublets: Hd = a (T1), b (T0, 2A), c (T2);  Hu = P (plane), h' (T2), h (T1):  W = a h ph + c h' be + C [P a al be + P b G ga + D b h ga + F b T h'].
Every SU(2) index is contracted with eps, SU(3) with delta or eps.  Coefficients: any numbers different from zero (F = 0 is checked for random ones).
"""
import numpy as np
from asym_planes2_tensors import EPS, C
from m25_paper_model import load
from scipy.linalg import expm
from scipy.optimize import least_squares

KINDS = {"F": [0, 1, 2, 4, 5, 6], "S": [7, 8, 9], "D": [3, 10], "K": range(11, 19), "T": [19, 20, 21], "N1": [22, 24], "N2": [23, 25], "v": [26], "L": range(27, 33), "E": [33, 35], "Z": [34, 36], "M": [37, 38],
         "A": range(39, 43), "G": [43, 46], "al": [44], "ga": [45], "R": range(47, 53), "ph": [53], "be": [54], "B": range(55, 59)}
SHAPE = {"F": (3, 3, 2), "S": (3, 3), "D": (3, 2), "T": (3, 3), "N1": (3, 2), "N2": (3, 2), "v": (3,), "E": (3, 2), "Z": (3, 2), "M": (3, 2), "G": (3, 2), "al": (3,), "ga": (3,), "R": (3, 3, 2), "ph": (3,), "be": (3,)}
J = np.array([[0, 1.], [-1, 0]])
TRI = {"F": 1, "S": -1, "T": -1, "R": -1}                               # triplet or antitriplet
TWO_A, TWO_B = ("F", "D", "E", "Z", "G"), ("N1", "N2", "M", "R")


def charges(s):
    q = np.array([x[1] for x in s.st["N"]])
    m = {k: q[list(v)].mean(0) for k, v in KINDS.items()}
    _, sv, vt = np.linalg.svd(np.vstack([*m.values(), s.A]), full_matrices=False)
    B = vt[sv > 1e-6]
    return {k: B @ v for k, v in m.items()}, B @ s.A, B


def dW(x, co):
    """All derivatives of W3 + W4 for the fields without SU(4)' (those are zero, and every term has two of them: no linear terms)."""
    F, S, D, T, N1, N2, v, E, Z, M, G, al, ga, R = (x[k] for k in ("F", "S", "D", "T", "N1", "N2", "v", "E", "Z", "M", "G", "al", "ga", "R"))
    terms = [
        (("F", "S", "D"), "ijk,ab,ima,jm,kb->", (EPS, J, F, S, D), co[0]),
        (("ga", "N2", "M"), "ijk,ab,i,ja,kb->", (EPS, J, ga, N2, M), co[1]),
        (("v", "E", "G"), "ijk,ab,i,ja,kb->", (EPS, J, v, E, G), co[2]),
        (("S", "R", "T", "M"), "ixyz,mnl,ab,im,xnb,yl,za->", (C, EPS, J, S, R, T, M), co[3]),
        (("F", "R", "N1", "Z"), "ixyz,ab,de,ima,xme,yd,zb->", (C, J, J, F, R, N1, Z), co[4]),
        (("F", "R", "E", "N2"), "ixyz,ab,de,ima,xme,yb,zd->", (C, J, J, F, R, E, N2), co[5]),
        (("D", "al", "v", "Z"), "ixyz,ab,ia,x,y,zb->", (C, J, D, al, v, Z), co[6]),
    ]
    out = {k: np.zeros(SHAPE[k], complex) for k in SHAPE}
    for names, sub, ops, c in terms:
        left = sub[:-2].split(",")
        n0 = len(ops) - len(names)
        for i, k in enumerate(names):
            keep = [j for j in range(len(ops)) if j != n0 + i]
            out[k] += c * np.einsum(",".join(left[j] for j in keep) + "->" + left[n0 + i], *[ops[j] for j in keep])
    return out


def seed(u=(1., 1.3), g=(1., .8), y=1.1, n=(1., 0.), m=(0., 1.), be=(1., .9, 1.2)):
    """The F-flat family of the report with k = 0."""
    x = {k: np.zeros(v, complex) for k, v in SHAPE.items()}
    uu, gg = np.array([0, *u]), np.array([0, *g])
    ep, ro = np.array([1., 0]), np.array([0, 1.])
    n, m = np.array(n), np.array(m)
    x["v"][:], x["ga"][:] = uu, gg
    x["E"][:], x["G"][:] = np.outer(uu, ep), .4 * np.outer(uu, ro)
    x["D"][0], x["Z"][0] = ro, .5 * ro
    x["al"][0], x["ph"][0], x["be"][:] = 1, 1, be
    x["F"][0, 0] = ep
    x["T"][0, 0], x["S"][0, 0] = 1, 1
    x["N2"][:], x["M"][:] = np.outer(gg, n), np.outer(gg, m)
    x["R"][0, 1] = n                                                   # n J n = 0
    x["R"][1, 2], x["R"][2, 2] = y * m, -y * u[0] * g[0] / (u[1] * g[1]) * m
    return x


def second(u=(1., 1.3), g=(1., .8), be=(0., 1., 1.2), c=1., t0=1., q=1.):
    """The same with be_0 = 0: then T needs copies 1 and 2 (the doublet h' along be must get its mass), and R changes so that S T M R keeps its derivatives at zero.  Colours of SU(3): 0, 1, 2 = w, y, o."""
    x = seed(u, g, be=be)
    (s, t), (a, b) = u, g
    for k in ("T", "R"):
        x[k][:] = 0
    n, m = np.array([1., 0]), np.array([0, 1.])
    x["T"][0, 1], x["T"][1, 0], x["T"][2, 0] = t0, 1, 1
    x["R"][0, 1] = c * n
    x["R"][2, 0], x["R"][1, 0] = c * b / (a * t0) * n, c * a / (b * t0) * n   # cancels eps T x R in dW/dS
    x["R"][1, 2], x["R"][2, 2] = q * m, -q * s * a / (t * b) * m
    return x


def su(n):
    out = []
    for i in range(n):
        for j in range(i):
            a = np.zeros((n, n), complex)
            a[i, j] = a[j, i] = 1
            b = np.zeros((n, n), complex)
            b[i, j], b[j, i] = 1j, -1j
            out += [a, b]
    return out + [np.diag([1. * (j == i) - 1. * (j == i + 1) for j in range(n)]).astype(complex) for i in range(n - 1)]


class Gauge:
    def __init__(self, s):
        self.q, self.A, self.B = charges(s)
        self.g3, self.g2 = su(3), su(2)
        self.n = 8 + 3 + 3 + len(self.A)

    def split(self, t):
        a = np.tensordot(t[:8], self.g3, 1), np.tensordot(t[8:11], self.g2, 1), np.tensordot(t[11:14], self.g2, 1), t[14:]
        return a

    def move(self, x, t, f=expm):
        """x -> exp(H) x (f = expm) or the infinitesimal action (f = identity, returns the variation)."""
        h3, ha, hb, y = self.split(np.asarray(t))
        out = {}
        for k, v in x.items():
            acts = []
            if k in TRI:
                acts.append((h3 if TRI[k] > 0 else -h3.T, 1))
            if k in TWO_A:
                acts.append((ha, v.ndim - 1))
            if k in TWO_B:
                acts.append((hb, v.ndim - 1))
            c = self.q[k] @ y
            if f is None:
                out[k] = c * v + sum(np.moveaxis(np.tensordot(a, v, (1, p)), 0, p) for a, p in acts)
            else:
                w = np.exp(c) * v
                for a, p in acts:
                    w = np.moveaxis(np.tensordot(expm(a), w, (1, p)), 0, p)
                out[k] = w
        return out

    def D(self, x, size=1.):
        """D-terms of all generators, with the Fayet-Iliopoulos term size * A of the anomalous U(1)."""
        out = []
        for i in range(self.n):
            y = self.move(x, np.eye(self.n)[i], None)
            out.append(sum(np.vdot(x[k], y[k]).real for k in x))
        out = np.array(out)
        out[14:] += size * self.A
        return out

    def solve(self, x, size):
        f = lambda t: self.D(self.move(x, t), size)  # noqa: E731
        r = least_squares(f, np.zeros(self.n), xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=400)
        return self.move(x, r.x), np.abs(r.fun).max(), r.x


def doublets(x, co=(1, 1, 1, 1, 1, 1)):
    """12 x 9: rows a, b (copy, 2A), c; columns P, h', h."""
    M = np.zeros((12, 9), complex)
    M[:3, 6:] = co[0] * np.einsum("ahc,c->ah", EPS, x["ph"])
    M[9:, 3:6] = co[1] * np.einsum("chb,b->ch", EPS, x["be"])
    M[:3, :3] = co[2] * np.einsum("pxay,x,y->ap", C, x["al"], x["be"])
    M[3:9, :3] = co[3] * np.einsum("pbxy,de,xe,y->bdp", C, J, x["G"], x["ga"]).reshape(6, 3)
    M[3:9, 6:] = co[4] * np.einsum("ibhy,de,ie,y->bdh", C, J, x["D"], x["ga"]).reshape(6, 3)
    M[3:9, 3:6] = co[5] * np.einsum("ibah,de,ime,am->bdh", C, J, x["F"], x["T"]).reshape(6, 3)
    return M


def solution(size=.01, start=seed, **k):
    s, _ = load(0)
    g = Gauge(s)
    x = start(**k)
    y, err, t = g.solve({a: v * size**.5 for a, v in x.items()}, size / np.abs(g.A).max())
    return s, g, y, err, t


if __name__ == "__main__":
    s, g, x, err, t = solution()
    rng = np.random.default_rng(3)
    print("D", err, " F", max(np.abs(v).max() for v in dW(x, rng.normal(size=7) + 1j * rng.normal(size=7)).values()), "largest log scale", np.abs(t).max())
    print({k: round(float(np.linalg.norm(v)), 4) for k, v in x.items() if np.abs(v).max() > 0})
    M = doublets(x)
    u, sv, vh = np.linalg.svd(M)
    print("Higgs and lepton doublets, singular values", sv.round(6), "\nlight Hu (P | h' | h)", np.abs(vh[-1]).round(6))

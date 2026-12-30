# ruff: noqa: E501, E741
"""Does the 24 ask for families in threes inside a closed weak string? (R13060-R13069)

Exact controls, no scan:
  hand     8 per family, sums over one family, the quintic and its free quotients
  strings  the strings of data/core_number.txt with net number 1, 2, 4 rebuilt from their
           shifts V, W (integers): net numbers and the gravitational sum T = sum of charges
Run: python core_three24.py > ../data/core_three24.txt
"""
import collections
import itertools
import pathlib
import re
from fractions import Fraction as F

import numpy as np
from core_number import U, e8, simple

DATA = pathlib.Path(__file__).resolve().parents[1] / "data"
FAMILY = [("Q", 6, F(1, 6), F(1, 3)), ("u^c", 3, F(-2, 3), F(-1, 3)), ("d^c", 3, F(1, 3), F(-1, 3)),
          ("L", 2, F(-1, 2), F(-1)), ("e^c", 1, F(1), F(1)), ("nu^c", 1, F(0), F(1))]


def hand():
    n = sum(m for _, m, _, _ in FAMILY)
    print("== hand")
    print("pieces per family", n, "; c = 1/2 each:", F(n, 2), "; families with 8 N = 0 mod 24:", [k for k in range(1, 13) if 8 * k % 24 == 0])
    print("without the right neutrino: 15 N / 2 = 0 mod 24 for N =", [k for k in range(1, 65) if 15 * k % 48 == 0])
    print("closed reduction with flux of a charge q: c = flux x sum q. One family: sum Y =", sum(m * y for _, m, y, _ in FAMILY), ", sum (B-L) =", sum(m * b for _, m, _, b in FAMILY))
    # free choice of the sign of each wall: 16 N pieces give any c = 8 N - (number flipped)
    print("walls with a free sign: one family gives c from", -8, "to", 8, ", zero included")
    # quintic: c(X) = (1 + h)^5 / (1 + 5 h), Euler number 5 x [h^3]
    b, g = [1, 5, 10, 10], [1, -5, 25, -125]
    chi = 5 * sum(b[i] * g[3 - i] for i in range(4))
    print("quintic: Euler number", chi, "; net 27s", abs(chi) // 2, "; quotients by 5 and 5 x 5:", abs(chi) // 10, abs(chi) // 50)
    # the 5 x 5 (cycle a, phases b) has no fixed point on sum x^5 = 0: eigenvectors have all x_i^5 equal, or one non-zero entry
    w = np.exp(2j * np.pi / 5)
    S, P = np.roll(np.eye(5), 1, 0), np.diag(w**np.arange(5))
    worst = min(abs((v**5).sum()) / (abs(v)**5).sum() for a in range(1, 5) for b_ in range(5)
                for v in np.linalg.eig(np.linalg.matrix_power(S, a) @ np.linalg.matrix_power(P, b_))[1].T)
    print("fixed points of the elements with a cycle: min |sum x^5| / sum |x|^5 =", round(worst, 9), "(never zero); pure phases: a fixed point on the quintic needs one non-zero coordinate, and then sum x^5 is not 0")
    print("determinants of the generators", round(np.linalg.det(S).real, 9), np.round(np.linalg.det(P), 9), "-> the supercharge survives")


def spectrum(V, W):
    """Charges (units 1/18) of the massless left-handed fermions, matter only: planes and three places."""
    r8 = e8(U, [0] * 8, 2)
    r8 = r8[(r8 != 0).any(1)]
    e6 = r8[(r8[:, 0] == r8[:, 1]) & (r8[:, 1] == r8[:, 2])]
    R0 = np.vstack([np.c_[r8, 0 * r8, 0 * r8], np.c_[0 * r8, r8, 0 * r8], np.c_[0 * e6, 0 * e6, e6]])
    R = R0[(R0 @ W) % 36 == 0]
    q = (R @ V) % 36
    G, plane = R[q == 0], R[q == 12]
    pts = []
    for k in range(3):
        X = V + k * W
        A, B = 3 * e8(U, X[:8], 2), 3 * e8(U, X[8:16], 2)
        x = e8(U, X[16:], 4)
        C = np.unique(np.c_[np.repeat(x[:, :3].sum(1)[:, None], 3, 1), 3 * x[:, 3:]], axis=0)
        na, nb, nc = [(z**2).sum(1) for z in (A, B, C)]
        T = 2 * 18**2
        pts.append(np.array([np.r_[A[i], B[j], C[c]] for i in range(len(A)) for j in np.flatnonzero(na[i] + nb <= T)
                             for c in np.flatnonzero(nc == T - na[i] - nb[j])], int).reshape(-1, 24))
    return R0, G, 3 * plane, pts


def label(P, s):
    """Highest weights and their number."""
    d = P @ s.T // 108
    return collections.Counter(tuple(int(x) for x in z) for z in d if min(z) >= 0 and max(z) > 0)


def conj(z, s):
    gram, x = s @ s.T // 36, -np.array(z)
    while (x < 0).any():
        i = int(np.argmin(x))
        x = x - x[i] * gram[i]
    return tuple(int(i) for i in x)


def strings():
    print("== strings (matter fermions of the left hand; charges are whole numbers of 1/18)")
    txt = (DATA / "core_number.txt").read_text()
    pat = re.compile(r"^\s+(E6|SO\(10\)|SU\(5\)) net (\d+) = .*? V/6 = (\[.*?\]) \| W/6 = (\[.*?\])", re.M)
    for nm, net, v, w in pat.findall(txt):
        V, W = [np.array([int(x) for x in t.strip("[]").split(",")]) for t in (v, w)]
        R0, G, plane, pts = spectrum(V, W)
        M = np.vstack([plane] * 3 + pts)
        out = []
        for name, s in simple(G):
            if name not in ("E6", "SO(10)", "SU(5)"):
                continue
            c = label(M, s)
            nets = {z: c[z] - c[conj(z, s)] for z in c}
            out.append((name, {z: n for z, n in nets.items() if n > 0}))
        # T: sum of charges. Fluxes v: vectors of E8 + E8 + E6 with whole product with V and W
        T = M.sum(0)
        rng = np.random.default_rng(1)
        fl = np.array([x for x in (R0[rng.integers(len(R0), size=k)].sum(0) for k in (1, 2, 3, 4, 5, 6) for _ in range(3000))
                       if (x @ V) % 36 == 0 and (x @ W) % 36 == 0])
        t = fl @ T
        assert (t % 108 == 0).all()
        t = t // 108
        g = int(np.gcd.reduce(t))
        # payment, exact: sum (P.v)(P.r)^2 = r^2 (T.v) / 12 for every force root r and flux v orthogonal to it
        bad = n = 0
        for r, x in itertools.product(G[rng.integers(len(G), size=12)], fl[rng.integers(len(fl), size=300)]):
            if r @ x:
                continue
            n += 1
            bad += 12 * int(((M @ x // 108) * (M @ r // 108)**2).sum()) != 2 * int(x @ T // 108)
        print(nm, "net", net, "| recounted:", out, "| matter fermions", len(M), "| T.v: gcd over", len(fl), "fluxes =", g, "| payment identity:", n, "pairs, failures", bad)


if __name__ == "__main__":
    hand()
    strings()

# ruff: noqa: E501, E731, E741
r"""The string at the end of the triangle rays of M1 that survive the exchange, and what the exchange does there (task origin-12, step 3).

Three fields (p_i; R), p1 + p2 + p3 = 0.  With v = (p_1; 0): P0 = {x in Gamma : x.v integral} + Z v holds (p_i; 0) and (0; R) separately, so the three letters are a
flat plane at its SU(3) point.  Opening it: N = isotropic plane of (A2 left) + (A2 right), bulk = N_perp / N, and the norm -1 vector (0; R) splits off (it becomes a
space-time direction).  sigma acts on the fixed vectors by a sign eps = homomorphism to +-1, fitted to the 186 signs read by origin12_signs.py (a test: the system is
overdetermined); it extends in one way to P0 because the index is 3.  eps(0; R) = the action of sigma on the plane that opens.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE
"""
from collections import Counter

import numpy as np
from origin6_lattice import from_pari, pari, to_pari
from origin9_gamma import generate, lll, spectrum
from origin12_parent import SIG, fields, m1, triangles
from origin12_signs import compare, stored

near = lambda x: np.abs(x - np.round(x)).max(initial=0) < 1e-4


def kernel(b, M):
    """Basis of {x in lattice b : x M = 0}."""
    y = np.round((b @ M) @ (b @ M).T * 5040).astype(int)
    k = from_pari(pari.matkerint(to_pari(y))).T.astype(float)
    return lll(k @ b)


def neighbour3(b, sig, v):
    """{x : x.v integral} + Z v for v of order 3 and even norm."""
    x = np.round(3 * ((b * sig) @ v)).astype(int)
    assert near(3 * ((b * sig) @ v))
    k = from_pari(pari.matkerint(to_pari(np.r_[x, 3][None])))[: len(b)].T.astype(float)
    out = lll(generate(np.vstack([lll(k @ b), v])))
    g = (out * sig) @ out.T
    assert near(g) and abs(abs(np.linalg.det(g)) - 1) < 1e-3
    return out


def fit(F, y):
    """eps on the lattice F of fixed vectors: solve prod eps(basis)^(coefficients) = y over F2.  Returns (solution, number of free directions)."""
    fb, X = F
    c = X @ np.linalg.pinv(fb)
    assert near(c)
    m = np.hstack([np.round(c).astype(int) % 2, np.array(y)[:, None]])
    r, piv = 0, []
    for j in range(len(fb)):
        i = next((i for i in range(r, len(m)) if m[i, j]), None)
        if i is None:
            continue
        m[[r, i]] = m[[i, r]]
        for t in range(len(m)):
            if t != r and m[t, j]:
                m[t] ^= m[r]
        piv.append(j)
        r += 1
    assert not m[r:, -1].any(), "the signs are not a homomorphism"
    e = np.zeros(len(fb), int)
    e[piv] = m[:r, -1]
    return e, len(fb) - r


def exchange_signs(b, S, nl):
    """(x + S x, sign) for a basis x: E_x E_Sx is mapped to E_Sx E_x, so eps(x + S x) = (-1)^(x.Sx + x.x) (vertex operators of odd norm anticommute)."""
    sig = np.r_[np.ones(nl), -np.ones(b.shape[1] - nl)]
    x = np.vstack([b, b[1:] + b[:-1]])
    y = x @ S
    q = np.round(((x * sig) * y).sum(1) + ((x * sig) * x).sum(1)).astype(int) % 2
    return x + y, q.tolist()


def main():
    b, S = m1(2)
    _, P, R, lab, image, _ = fields(b, S)
    st = compare(P, R, lab, image, S, stored()[0], 1, False)[1]
    n = 31
    fix = [i for i in range(len(P)) if image[i] == i]
    F = kernel(b, S - np.eye(n))
    X = np.hstack([P, R])
    e, free = fit((F, X[fix]), [0 if st[i] else 1 for i in fix])
    print("fixed lattice of rank", len(F), "signs fitted", len(fix), "directions left free", free)
    # orthonormal letters
    trip = {t: R[i] for i, t in enumerate(lab)}
    A = np.array([[int(j in t) for j in range(9)] for t in trip], float) / np.sqrt(3)
    E = np.linalg.lstsq(A, np.array(list(trip.values())), rcond=None)[0]
    assert np.abs(E @ E.T - np.eye(9)).max() < 1e-5, "letters"
    good = [c for c in triangles(P, lab) if all(st[i] for i in c) and all(image[i] == i for i in c)]
    for c in good:
        t = sorted(lab[c[0]])
        v = np.r_[P[c[0]], np.zeros(9)]
        P0 = neighbour3(b, SIG, v)
        r0 = np.r_[np.zeros(22), R[c[0]]]
        assert near(r0 @ np.linalg.pinv(P0))
        # right roots of the opened plane: sqrt(2/3)-type weights are glued to the left ones; the A2 of right norm 2 is sqrt3-scaled letters differences
        ew = E[t]
        wR = [(2 * ew[0] - ew[1] - ew[2]), (2 * ew[1] - ew[0] - ew[2])]
        wR = [x * np.sqrt(2) / np.linalg.norm(x) for x in wR]
        cand = []
        for rot in range(12):
            a = np.pi * rot / 6
            u1 = wR[0] / np.sqrt(2)
            u2 = ew[1] - ew[2]
            u2 = u2 / np.linalg.norm(u2)
            q = [np.sqrt(2) * (np.cos(a + s) * u1 + np.sin(a + s) * u2) for s in (0, 2 * np.pi / 3)]
            for o in (1, -1):
                q2 = np.sqrt(2) * (np.cos(a + o * 2 * np.pi / 3) * u1 + np.sin(a + o * 2 * np.pi / 3) * u2)
                N = np.array([np.r_[P[c[0]], q[0]], np.r_[P[c[1]], q2]])
                if near(N @ np.linalg.pinv(P0)) and near((P0 * SIG) @ N.T):
                    cand.append(N)
        print("triangle", c, "letters", t, "isotropic planes found", len(cand), flush=True)
        for N in cand[:1]:
            perp = lll(intker(P0, N))
            # quotient by N: project to the orthogonal complement of the A2 left + plane right + R
            U = np.vstack([np.hstack([P[list(c[:2])], np.zeros((2, 9))]), np.hstack([np.zeros((2, 22)), N[:, 22:]]), r0])
            Qm, _ = np.linalg.qr(U.T)
            full = np.eye(n) - Qm @ Qm.T
            left = np.linalg.svd(full[:22, :22])[2][:20]
            right = np.linalg.svd(full[22:, 22:])[2][:6]
            proj = np.zeros((26, n))
            proj[:20, :22], proj[20:, 22:] = left, right
            B = lll(generate(perp @ proj.T))
            sg = np.r_[np.ones(20), -np.ones(6)]
            g = (B * sg) @ B.T
            assert len(B) == 26 and near(g) and abs(abs(np.linalg.det(g)) - 1) < 1e-3, ("bulk", len(B))
            s = spectrum(B, sg, 20)
            print("   D = 6 bulk of the parent: roots", len(s["roots"]), "gravitini", len(s["ino"]), "scalars", len(s["sc"]), "fermions", len(s["fe"]), "tachyons", len(s["tach"]), "right currents", len(s["bad"]))
        # sigma on the opened plane
        F0 = kernel(P0, S - np.eye(n))
        assert near(3 * F0 @ np.linalg.pinv(F))
        val = lambda x: int(np.round(3 * x @ np.linalg.pinv(F)) @ e) % 2  # eps(x) = eps(3 x)
        print("   sign of sigma on (0; R):", -1 if val(r0) else 1, " on (p; 0):", -1 if val(v) else 1, " moves the right letters of the plane:", bool(np.abs(E[t] @ S[22:, 22:] - E[t]).max() > 1e-6))
    print(Counter(tuple(sorted(lab[c[0]])) for c in good))


def intker(P0, N):
    x = np.round((P0 * SIG) @ N.T).astype(int)
    k = from_pari(pari.matkerint(to_pari(x.T))).T.astype(float)
    return k @ P0


if __name__ == "__main__":
    main()

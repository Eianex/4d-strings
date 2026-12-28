# ruff: noqa: E501, E741
r"""Second program for two of the nine vacua: spectrum by lattice search (nosusy_fall_review.spectrum) and Yukawa couplings read from momentum conservation on both sides, tensor eps included  (task nosusy-nine).

A coupling f f' phi exists when the left weights add to zero, the internal right momenta (three H-charges and nine of the torus, twisted states included) add to zero and the two powers of the turns add to zero.  Every coupling has the same
size.  The vevs are put along right momenta (one copy each), so the mass matrix has at most a few entries per row: rank and masses are compared with nosusy_nine_matter at the same point.
Run: python FILE V
"""
import itertools
import sys
from collections import defaultdict

import numpy as np
from higgs_zero_list import COEF
from nosusy_e6_engine import Left, comp
from nosusy_fall_review import spectrum
from nosusy_htypes_flat import Mass
from nosusy_nine_matter import fermion_matrix, vectors
from nosusy_nine_model import String, key

if __name__ == "__main__":
    lab = tuple(int(x) for x in sys.argv[1].split(","))
    L = Left("E6E6E6A2A2")
    V = np.concatenate([comp(t)[4][i][1] for t, i in zip(L.types, lab, strict=True)])
    S = spectrum(V)
    b, f = S["boson"], S["fermion"]
    gauge = np.unique(np.round(b[np.abs(b[:, 33]) > .5][:, :33], 6), axis=0)
    sc, F = b[np.abs(b[:, 33]) < .5], f[f[:, 33] > 0]
    s = String(L, lab, Mass(COEF))
    W = defaultdict(list)
    for x in sc:
        W[key(x[:33])].append(x)
    chiral = {key(w) for w in s.W}
    print("roots", len(gauge), len(s.roots), "| scalars", len(sc), 6 * len(s.W), "| left-handed fermions", len(F), len(s.st["fe"][0]) // 2, "| copies of every scalar weight", {len(v) for v in W.values()}, "| same weights", chiral <= set(W) and len(W) == 2 * len(chiral))
    on, _, ok = s.cartan()
    ix = np.flatnonzero(on)
    t = np.linalg.lstsq(s.W[ix] @ s.W[ix].T, -s.m[ix], rcond=1e-9)[0]
    bound = s.m[ix] @ t / 2
    for cp in itertools.product(range(3), repeat=len(ix)):               # one copy for each weight that is on
        phi = np.zeros((len(s.W), 3), complex)
        for a, c, z in zip(ix, cp, t, strict=True):
            phi[a, c] = np.sqrt(z)
        E, G = s.potential(phi)
        if abs(E - bound) < 1e-6 and np.abs(G).max() < 1e-6:
            break
    else:
        raise SystemExit("no aligned point")
    print("aligned point: copies", cp, "V", round(float(E), 5), "bound", round(float(bound), 5))
    # the same choice with right momenta: orthogonal copies <-> different right vectors of the class (their order inside a class is a symmetry)
    right = {}
    for i in range(4):
        w = [a for a in range(len(s.W)) if s.C[a] == i]
        if w:
            right[i] = sorted({tuple(np.round(x[34:46], 4) + 0.) for x in W[key(s.W[w[0]])]})
    vev = [(s.W[a], np.array(right[int(s.C[a])][c]), z) for a, c, z in zip(ix, cp, t, strict=True)]
    vev += [(-w, -r, z) for w, r, z in vev]
    P, R, K = F[:, :33], F[:, 34:46], F[:, 46:]
    M = np.zeros((len(F), len(F)))
    at = defaultdict(list)
    for j in range(len(F)):
        at[key(P[j])].append(j)
    for w, r, z in vev:
        for i in range(len(F)):
            for j in at.get(key(-(P[i] + w)), ()):
                if np.abs(R[i] + R[j] + r).max() < 2e-3:
                    assert (K[i, 1] + K[j, 1]) % 2 == 0
                    M[i, j] += np.sqrt(z)
    print("entries per row, at most", int((M != 0).sum(1).max()), "symmetric", bool(np.abs(M - M.T).max() < 1e-9))
    for h in (0, 1):
        k = K[:, 1] == h
        a = 2 * np.linalg.svd(M[np.ix_(k, k)], compute_uv=False)**2
        c = 2 * np.linalg.svd(fermion_matrix(s, phi, h)[2], compute_uv=False)**2
        print(f"half {h}: fermions with mass", int((a > 1e-6).sum()), int((c > 1e-6).sum()), "| sum of m^2", round(float(a.sum()), 4), round(float(c.sum()), 4), "| largest difference of m^2 (signs not used here)", round(float(np.abs(np.sort(a) - np.sort(c)).max()), 5))
    e = vectors(s, phi)[0]
    left = [r for r in gauge if np.abs(s.W[ix] @ r).max() < 1e-6]
    print("unbroken generators", int((e < 1e-6).sum()), 22 - np.linalg.matrix_rank(s.W[ix], tol=1e-5) + len(left))

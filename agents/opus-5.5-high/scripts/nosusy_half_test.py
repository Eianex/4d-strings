# ruff: noqa: E501, E741
r"""Short checks behind nosusy-half: right lattices of the half turn, no mass terms for the massless fermions, content of the stored string with three families."""
import itertools

import numpy as np


def roots_of(kind):
    e = np.eye(6)
    if kind == "D6":
        idx = [range(6)]
    elif kind == "D4+A1^2":
        idx = [range(4)]
    else:
        idx = []
    r = [e[i] + s * e[j] for I in idx for i, j in itertools.combinations(I, 2) for s in (1, -1)]
    if kind == "D4+A1^2":
        r += [np.sqrt(2) * e[4], np.sqrt(2) * e[5]]
    if kind == "A1^6":
        r += [np.sqrt(2) * x for x in e]
    return np.array(r)


def test_right_lattices():
    """No left turn: -1 has to act trivially on I*/I, so I is even, 2-elementary, of rank 6.  det 4: complement of A1^2 in E8, D6.  det 64: I = sqrt 2 Z^6.  det 16: index 2 in D6 (its form has an isotropic vector).
    Here: all 63 sublattices of index 2 of D6; those that are 2-elementary have the roots of D4 + A1^2."""
    B = np.array([[1, -1, 0, 0, 0, 0], [0, 1, -1, 0, 0, 0], [0, 0, 1, -1, 0, 0], [0, 0, 0, 1, -1, 0], [0, 0, 0, 0, 1, -1], [0, 0, 0, 0, 1, 1]])
    R = roots_of("D6")
    R = np.round(np.vstack([R, -R])).astype(int)
    x = np.round(R @ np.linalg.inv(B)).astype(int)                       # coordinates in the basis
    found = []
    for h in itertools.product((0, 1), repeat=6):
        if not any(h):
            continue
        h = np.array(h)
        k = int(np.flatnonzero(h)[0])
        C = np.eye(6, dtype=int)                                         # basis of the kernel of h mod 2
        for i in range(6):
            if i != k and h[i]:
                C[i, k] = 1
        C[k, k] = 2
        G = (C @ B) @ (C @ B).T
        D = np.linalg.inv(G) * 2
        if np.abs(D - np.round(D)).max() < 1e-9:                         # 2 I* inside I
            found.append((round(np.linalg.det(G)), int((x @ h % 2 == 0).sum())))
    assert set(found) == {(16, 28)}                                      # 24 + 2 + 2 roots: D4 + A1^2


def wedge(R, k):
    c = list(itertools.combinations(range(6), k))
    return np.array([[np.linalg.det(R[np.ix_(a, b)]) for b in c] for a in c])


def test_no_bilinear_half_turn():
    """Left-handed fermions of one even sector are all in the same spinor of the six right directions; 4 x 4 = vector + self-dual three-forms.  Even products of right root reflections are symmetries: none is invariant."""
    for kind in ("D6", "D4+A1^2", "A1^6"):
        ref = [np.eye(6) - np.outer(r, r) for r in roots_of(kind)]
        for k in (1, 3):
            W = [wedge(x, k) for x in ref]
            A = np.vstack([W[0] @ w - np.eye(len(w)) for w in W[1:]])
            assert np.linalg.matrix_rank(A, tol=1e-9) == A.shape[1], (kind, k)


def test_no_bilinear_third_turn():
    """Order 3 at the point E6, planes of A2^3: untwisted left-handed spinors (s1, s2, s3)/2 with one sign of the product.  A term needs total right charge zero under the turn of ONE plane by 1/3
    (a product of two root reflections that commutes with the string's turn), or opposite charges v.w = 0, +-1/3."""
    for sg in (1, -1):
        S = [np.array(s) / 2 for s in itertools.product((1, -1), repeat=3) if np.prod(s) == sg]
        for a, b in itertools.combinations_with_replacement(S, 2):
            ka, kb = a.sum() / 3 % 1, b.sum() / 3 % 1                    # phase under the string's turn (+ constant 1/2): fixes v.w
            left_ok = abs((ka + kb) % 1 - (2 * sg * .5) % 1) < 1e-9 or abs((ka + kb) % 1) < 1e-9
            planes = all(abs((a + b)[i] / 3 - round((a + b)[i] / 3)) < 1e-9 for i in range(3))
            assert not (left_ok and planes)


def test_twisted_third_turn():
    """Strings A and B of nosusy-htypes: left-handed twisted fermions of one half come from ONE power of the turn, so two of them never have total power 0 mod 3."""
    from nosusy_e6_engine import Left
    from nosusy_e6_masses import M6
    L = Left("E6E6E6A2A2")
    for V in ((3, 23, 23, 3, 3), (23, 23, 23, 3, 18)):
        s, _, r = M6(L, V).massless()["fe"]
        for h in (0, 1):
            k = {int(x) for x in s[(r[:, 0] > 0) & (s[:, 1] == h), 0]}
            assert k == {0, 1 + h}


def test_scalars_are_current_times_fermion():
    from nosusy_half_points import build, flat, stored
    D = stored()
    for i in (0, 206, 222):
        x, dirs = flat(build(D[i][1]))
        assert x[1:] == (0, 0, 0) and set(dirs) <= {"D6": {6}, "D4+A1^2": {2, 4}, "A1^6": {2}}[D[i][0]]


def test_twisted_half_turn():
    """Every left-handed twisted fermion comes from the SAME odd power of g, in all stored spectra: two of them carry power 2 mod 4, never 0."""
    from nosusy_half_points import build, stored
    from origin22_half import summary
    seen = set()
    for _, r in stored():
        seen.add(tuple(sorted({a[0] for a, _ in summary(build(r))["fermions"] if a[0] % 2})))
    assert seen <= {(3,), ()}, seen

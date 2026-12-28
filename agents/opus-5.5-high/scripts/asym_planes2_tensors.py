# ruff: noqa: E501, E741
r"""Exact flavour tensors of a right Z3 turn of the three planes at the E6 point  (task asym-planes-2, part 1)

Right movers: E6 at level 1.  The turn is an inner element with commutant SU(3)^3: 27 = (3,3,3) contains the three commuting currents dX^i (a Cartan subspace, Vinberg), and the point copies are
the triplet of ONE of the three SU(3), chosen by the class g of the left charge in L*/L = Z3.  Therefore
  U_i U_j U_k            -> eps_ijk
  T_a T_b T_c            -> eps_abc if the three classes are equal, zero if not
  U_i T_a T_b T_c        -> C^i_abc if the three classes are different, zero if not;  C^i_abc = 1 for (a, b, c) = (a, a + i, a + 2 i) mod 3
This file checks the last statement twice: with the bracket of E6 and with the finite group that keeps the supercurrent (the invariant is unique).
"""
import itertools

import numpy as np

W3 = np.exp(2j * np.pi / 3)
EPS = np.zeros((3, 3, 3))
for _p in itertools.permutations(range(3)):
    EPS[_p] = np.linalg.det(np.eye(3)[list(_p)])
C = np.zeros((3, 3, 3, 3))                                             # plane i, copies of class 0, 1, 2
for _i, _a in itertools.product(range(3), repeat=2):
    C[_i, _a, (_a + _i) % 3, (_a + 2 * _i) % 3] = 1


def bracket(x, y):
    """[ (3,3,3), (3,3,3) ] -> (3b,3b,3b) in E6."""
    return np.einsum("adg,beh,cfi,abc,def->ghi", EPS, EPS, EPS, x, y)


def centraliser_dimension():
    """Dimension of the elements of (3,3,3) that commute with a generic combination of the three currents: 3 when they span a Cartan subspace."""
    x = np.einsum("i,iabc->abc", [1., .37, -.81], C)
    m = np.array([bracket(x, e.reshape(3, 3, 3)).ravel() for e in np.eye(27)])
    return 27 - np.linalg.matrix_rank(m, tol=1e-9)


def generators():
    """Triples of SU(3) matrices (one per class) that keep the span of the currents, with the matrix R on the planes: g C^i = R_ij C^j."""
    X, Z = np.roll(np.eye(3), 1, 0), np.diag([1, W3, W3**2])
    F = np.array([[W3**(a * b) for b in range(3)] for a in range(3)]) / 3**.5
    F = F / np.linalg.det(F)**(1 / 3)
    S = np.diag([1, 1, W3]) * W3**(-1 / 3)
    one = np.eye(3)
    cand = {"X": (X, X, X), "Z": (Z, Z, Z), "x": (one, X, X @ X), "z": (one, Z, Z @ Z), "F": (F, F, F), "S": (S, S, S)}
    out = {}
    for k, g in cand.items():
        D = np.einsum("ad,be,cf,idef->iabc", *g, C)
        R = np.einsum("iabc,jabc->ij", D, C) / 3
        assert np.abs(D - np.einsum("ij,jabc->iabc", R, C)).max() < 1e-9, k
        out[k] = (g, R)
    return out


def orders():
    """(order of the group on the planes, values of its determinant): the reflection group G25 has order 648."""
    G = [r for _, r in generators().values()]
    def key(a):
        return tuple((np.round(np.r_[a.real.ravel(), a.imag.ravel()], 4) + 0.).tolist())
    e = np.eye(3).astype(complex)
    seen, front = {key(e): e}, [e]
    while front:
        a = front.pop()
        for g in G:
            b = a @ g
            if key(b) not in seen:
                seen[key(b)] = b
                front.append(b)
    return len(seen), sorted({str(complex(np.round(np.linalg.det(d), 3) + 0.)) for d in seen.values()})


def invariants(m, classes):
    """Dimension of the couplings of m plane fields and points of the given classes that transform as W.
    U_i turns with R^-1 (R reverses products), a point with its SU(3) times det(turn)^(1/3), and W with det(turn)."""
    n = m + len(classes)
    A = [np.eye(3**n)]
    for g, R in generators().values():
        d = np.linalg.det(R)
        M = np.eye(1)
        for f in [R.conj().T] * m + [g[c] for c in classes]:             # U_i ~ conjugate of the current, sigma ~ its SU(3)
            M = np.kron(M, f)
        A.append(M.T * (d if m == 3 else 1) - np.eye(3**n))
    s = np.linalg.svd(np.vstack(A[1:]), compute_uv=False)
    return int((s < 1e-8).sum())


def yukawa(h, phi):
    """Mass matrix M_ia of Q_i (planes) and u_a (points) from Q_i u_a H_b phi_c with the light Higgs along h and one vev phi."""
    return np.array([[h[(a + i) % 3] * phi[(a + 2 * i) % 3] for a in range(3)] for i in range(3)])


if __name__ == "__main__":
    print("currents commute:", max(np.abs(bracket(C[i], C[j])).max() for i in range(3) for j in range(3)) < 1e-12, " centraliser dimension", centraliser_dimension())
    print("group on the planes and its determinants:", orders())
    print("invariants UUU", invariants(3, ()), " TTT equal", invariants(0, (0, 0, 0)), " TTT (0,0,1)", invariants(0, (0, 0, 1)), " TTT different", invariants(0, (0, 1, 2)), " UTTT different", invariants(1, (0, 1, 2)), " UTTT equal", invariants(1, (0, 0, 0)))

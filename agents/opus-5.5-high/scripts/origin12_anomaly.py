# ruff: noqa: E501, E731, E741
r"""One-loop relation with legs: turning charge of the matter against the sector that sees a plane (SU(3)^7 model) (task origin-12, step 4).

M_i = sum over massless left-handed fermions of r_i q q^T (r_i = right H-momentum in the eigenplane i, q = left charges): the mixed anomaly of the turn of plane i with the gauge fields.
Planes 1, 2 are turned by every element that is not the identity on the right: M_i should be universal, c_i G^-1-shaped (one constant times the metric).
Plane 3 = z2 - z3 is quiet under g^3: M_3 - (1/3) M_3 of the string divided by g^3 alone should be universal.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE
"""
from fractions import Fraction as Fr

import numpy as np
from origin12_pairs import model

from strings4d import front_a3 as fa
from strings4d import front_a29 as f29


def fermions(m, base):
    """[(r, q in orthonormal coordinates of the fixed left space, multiplicity)], left-handed."""
    out = []
    for a in range(m.N):
        for (ch, r, _), n in m.sector(a).items():
            if r[0] == Fr(1, 2):
                out.append(([float(x) for x in r[1:]], np.array([float(x) for x in ch]) @ base, n))
    return out


def tensor(fs, i, p=None):
    q = np.array([f[1] for f in fs])
    q = q if p is None else q @ p.T
    w = np.array([f[2] * f[0][i] for f in fs])
    return (q * w[:, None]).T @ q


def coords(m):
    """Charges ch = p.basis(I); matrix that turns them into orthonormal coordinates of the ambient left space."""
    I = np.array(m.I.basis.tolist(), float)
    gl, gr = np.array(m.gram_l.tolist(), float), np.array(m.gram_r.tolist(), float)
    e, v = np.linalg.eigh(gl)
    L = (v * np.sqrt(np.clip(e, 0, None))) @ v.T  # rows of Gamma -> left vector (28 coordinates, rank 22)
    B = I @ L
    assert np.abs(I @ gr).max() < 1e-9 or m.N == 2
    g = I @ (gl - gr) @ I.T
    return np.linalg.inv(g) @ B, B


def main():
    m = model()
    two = fa.Orbifold(2, m.gram_l, m.gram_r, m.A**3, [3 * x for x in m.h], [x for x in m.phiL if (3 * x) % 1], [Fr(1, 2), Fr(1, 2), Fr(0)], [3 * x for x in m.v])
    two.lift_z = {d: [Fr(v, 2) for v in vals] for d, vals in f29.lift_characters(two).items() if any(vals)}
    base, B = coords(m)
    P = np.linalg.svd(B)[2][:14]  # orthonormal basis of the charges of the model
    fs = fermions(m, base)
    print("left-handed fermions", sum(f[2] for f in fs))
    M = [tensor(fs, i, P) for i in range(3)]
    dev = lambda x: (round(float(np.trace(x)) / 14, 6), round(float(np.abs(x - np.trace(x) / 14 * np.eye(14)).max()), 6))
    for i in range(3):
        print(f"M_{i + 1}: constant, largest deviation from it", dev(M[i]))
    base2, _ = coords(two)
    ft = fermions(two, base2)
    print("string divided by g^3 alone: left-handed fermions", sum(f[2] for f in ft))
    N = [tensor(ft, i, P) for i in range(3)]
    for i in range(3):
        print(f"   its M_{i + 1}", dev(N[i]))
    A = np.stack([np.eye(14).ravel(), N[2].ravel()], 1)
    x, res, *_ = np.linalg.lstsq(A, M[2].ravel(), rcond=None)
    print("fit M_3 = c + x M_3(g^3):", np.round(x, 6), "residual", np.abs(A @ x - M[2].ravel()).max())
    print("eigenvalues of M_3", np.round(np.linalg.eigvalsh(M[2]), 4), "of the g^3 string", np.round(np.linalg.eigvalsh(N[2]), 4))


if __name__ == "__main__":
    main()

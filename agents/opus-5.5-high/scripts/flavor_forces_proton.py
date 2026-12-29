# ruff: noqa: E501, E741
r"""c 5: couplings of the light extra d pairs to the known particles at the fitted points, exact tensors with three and four fields, and how small the partner coupling must be  (task flavor-forces, step 3)

u e ~d has one term without any neutral value (u1a e1b dt1a, size g).  Q Q ~d, Q d L1a, u d d have none with three or four fields.
Estimate (heuristic, no hadronic matrix element): scalar exchange, tau = M^4 / (c^2 m_p^5), c = product of the two couplings; tau > 2.4e34 years asks c < (M / 3e16 GeV)^2.
Run: python flavor_forces_proton.py
"""
import numpy as np
from flavor_forces_fit import GAM, matter_terms, string
from flavor_forces_look import light, matrix
from flavor_forces_point import points

YEAR = 3.156e7 / 6.582e-25                                             # in 1 / GeV


def partner(M, tau=2.4e34):
    return M**2 / (tau * YEAR * .938**5)**.5


def leptoquark(m, v, K):
    """couplings (light u, light e, massive ~d) over g, and the masses of the ~d."""
    U = light(matrix(m, ("u", "~u"), "~u", "u", v, K))[0]
    E = light(matrix(m, ("e", "~e"), "~e", "e", v, K))[0]
    L, s, _ = np.linalg.svd(matrix(m, ("d", "~d"), "~d", "d", v, K))
    T = np.zeros((len(U), len(E), len(L)), complex)
    for _, terms in matter_terms(m, ("u", "e", "~d")):
        for mon, c, t in terms:
            f = [k for k, _ in mon]
            i = [f.index(a) for a in ("u", "e", "~d")]
            o = [k for k in range(len(mon)) if k not in i]
            t = np.transpose(t, [*i, *o])
            for k in o:
                t = t @ v[mon[k][1]]
            a, b, d = (3 * mon[k][1] for k in i)
            T[a:a + 3, b:b + 3, d:d + 3] += c * (K if o else 1) * t
    # the left singular vectors are conjugate: row vector x with x M = s y
    return np.einsum("abd,ai,bj,dk->ijk", T, U, E, L.conj()), s


if __name__ == "__main__":
    m, _ = string()
    for name, (v, _, g) in points().items():
        T, s = leptoquark(m, v, GAM * g)
        print(name, "masses of the extra d pairs", np.round(s, 6), "largest coupling u e ~d over g", np.round(np.abs(T).max((0, 1)), 3), "norm", np.round(np.sqrt((np.abs(T)**2).sum((0, 1))), 3))
    for M in (1e5, 1e7, 3e9, 1.15e13, 5e13):
        print(f"M = {M:.1e} GeV: product of couplings below {partner(M):.1e}")

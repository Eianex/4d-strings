# ruff: noqa: E501, E741
r"""Steepest fall of the one-loop energy along the exact directions of nosusy_fall_lattice, up to the wall where a scalar of the h sector loses its mass  (task nosusy-fall).

Every step is a boost in the local frame.  The step is cut at the wall; afterwards the point slides along the wall while the energy keeps falling.
"""
import nosusy_fall_lattice as nf
import numpy as np

CAP = 9.


def walls(f, E, below):
    """Scalars of the h sector with level < below: (level, z_L* z_R) - the level changes by 2 Re(w* . second)."""
    out = {}
    for (x, j), (zl, zr) in E.items():
        nl, nr = np.abs(zl)**2, (np.abs(zr)**2).sum(1)
        k = nr - 1 < below
        k[k] = np.abs(f.degeneracy(x, j, 0, (nl - nr)[k])[1]) > 1e-3
        for a, b in zip(nr[k] - 1, zl[k, None].conj() * zr[k], strict=True):
            out[(round(a, 7), *np.round(b, 6))] = a, b
    return sorted(out.values(), key=lambda t: t[0])


def distance(X):
    """Rapidity from the start."""
    return float(np.arccosh(max(1., abs(X.M[0, 0]))))


def fall(f, w0, step=.05, n=60, tell=print):
    """Ascent of P = - V.  Returns [(distance, P, |gradient|, lowest level)], the last frame and whether the end is the wall."""
    X, out, P0 = nf.Eight().at(np.asarray(w0, complex)), [], None
    for i in range(n):
        E = X.vectors(CAP)
        P, g = f.slope(E)
        W = walls(f, E, .25)
        low = W[0][0] if W else .25
        # active walls: remove the components of the gradient that cross them
        u = g.copy()
        act = [b for a, b in W if a < 2e-3]
        for _ in range(200):
            if not act:
                break
            r = [(np.conj(b) @ u).real / np.linalg.norm(b) for b in act]
            k = int(np.argmin(r))
            if r[k] > -1e-9 * np.linalg.norm(g):
                break
            u = u - r[k] * act[k] / np.linalg.norm(act[k])
        out.append((distance(X), P, float(np.linalg.norm(g)), low, float(np.linalg.norm(u)), len(act)))
        tell(i, *(round(float(x), 4) for x in out[-1]), flush=True)
        if (P0 is not None and P < P0 + 1e-3 and step < 2e-3) or np.linalg.norm(u) < .02 * np.linalg.norm(g) or np.linalg.norm(u) < .5:
            break
        if P0 is not None and P < P0:
            step /= 2
        P0 = P
        e, s = u / np.linalg.norm(u), step
        for _ in range(25):
            Y = X.at(s * e)
            low = f.lowest(Y.vectors(3.), np.zeros(3))
            if low > -1e-6:
                break
            s /= 1.6
        else:
            break
        X = Y
    return out, X

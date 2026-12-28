# ruff: noqa: E501, E741
r"""a 17: vacua with F = 0 (all 3- and 4-field terms with their coefficients) and D = 0 (all hidden generators), light quarks and Higgs, Yukawa matrices  (task relations-13, part 1)

W = sum of the cubic terms + K times the quartic ones; physical Yukawa couplings in units of g.  Vevs in units where the cubic coupling is 1; only K |vev| matters, so K = 1 and the size of the vevs is the free number.
"""
import json

import numpy as np
from relations13_a17 import FILE, SHAPE, W, block, dW, slot
from scipy.optimize import least_squares

O = json.loads(FILE.read_text())
CO = O["coefficients"]
NAMES = list(SHAPE)
DIM = {k: (3, *(int(r[0]) for r in SHAPE[k])) for k in NAMES}
CUT = np.cumsum([0, *[int(np.prod(DIM[k])) for k in NAMES]])
N = int(CUT[-1])


def su(n):
    out = []
    for i in range(n):
        for j in range(i):
            a = np.zeros((n, n), complex)
            a[i, j] = a[j, i] = 1
            b = np.zeros((n, n), complex)
            b[i, j], b[j, i] = -1j, 1j
            out += [a, b]
    return out + [np.diag([1. * (j == i) - 1. * (j == i + 1) for j in range(n)]).astype(complex) for i in range(n - 1)]


def generators():
    """Hermitian N x N matrices of the hidden group on the neutral fields.  a 17 has no anomalous U(1): the trace vector A of the string is zero, so there is no Fayet-Iliopoulos term and the size of the vevs is a flat direction."""
    q = {k: np.array(O["charges"][k]) for k in NAMES}
    mean = np.array([q[k].mean(0) for k in NAMES])
    assert np.abs(O["A"]).max() < 1e-6
    _, sv, vt = np.linalg.svd(mean, full_matrices=False)
    B = vt[sv > 1e-6]
    G = [np.diag(np.concatenate([np.full(int(np.prod(DIM[k])), m) for k, m in zip(NAMES, z, strict=True)])).astype(complex) for z in (mean @ B.T).T]
    for grp, n in (("2A", 2), ("2B", 2), ("3A", 3), ("3B", 3)):
        for t in su(n):
            M = np.zeros((N, N), complex)
            for k, lo, hi in zip(NAMES, CUT, CUT[1:], strict=False):
                m = np.eye(3)
                for r in SHAPE[k]:
                    m = np.kron(m, (t if r == grp else -t.conj() if r == grp[0] + "b" + grp[1] else np.eye(int(r[0]))))
                if any(r.replace("b", "") == grp for r in SHAPE[k]):
                    M[lo:hi, lo:hi] = m
            G.append(M)
    return np.array(G)


G = generators()


def pack(x):
    return np.concatenate([x[k].ravel() for k in NAMES])


def unpack(v):
    return {k: v[a:b].reshape(DIM[k]) for k, a, b in zip(NAMES, CUT, CUT[1:], strict=False)}


def hess(x, co=CO):
    """Second derivatives of W."""
    H = np.zeros((N, N), complex)
    for t in W:
        f = t.split()
        for i in range(len(f)):
            for j in range(len(f)):
                if i != j:
                    a, b = NAMES.index(f[i]), NAMES.index(f[j])
                    H[CUT[a]:CUT[a + 1], CUT[b]:CUT[b + 1]] += slot(t, [i, j], x, co[t]).reshape(CUT[a + 1] - CUT[a], -1)
    return H


def residual(r, xi, co=CO, mask=None):
    """F, D and the chosen size xi = sum |v|^2 (a flat direction; it keeps the search away from v = 0)."""
    v = r[:N] + 1j * r[N:]
    F = pack(dW(unpack(v), co))
    D = np.einsum("i,aij,j->a", v.conj(), G, v).real
    return np.r_[F.real, F.imag, D, np.vdot(v, v).real - xi]


def jacobian(r, xi, co=CO, mask=None):
    v = r[:N] + 1j * r[N:]
    H = hess(unpack(v), co)
    d = 2 * np.einsum("aij,j->ai", G, v)
    return np.block([[H.real, -H.imag], [H.imag, H.real], [d.real, d.imag], [2 * v.real, 2 * v.imag]])


def vacuum(v0, xi, co=CO, free=None, tol=1e-15):
    """Nearest vacuum from v0; free = mask of the components that may move."""
    m = np.ones(N, bool) if free is None else free
    m2 = np.r_[m, m]
    base = np.r_[v0.real, v0.imag] * m2
    def full(y):
        r = base.copy()
        r[m2] = y
        return r
    s = least_squares(lambda y: residual(full(y), xi, co), base[m2], jac=lambda y: jacobian(full(y), xi, co)[:, m2], xtol=tol, ftol=tol, gtol=tol, max_nfev=400)
    r = full(s.x)
    return r[:N] + 1j * r[N:], float(np.abs(s.fun).max())


def kernel(M, n):
    _, s, vh = np.linalg.svd(M)
    s = np.r_[s, np.zeros(M.shape[1] - len(s))]
    return vh[-n:].conj().T, s


def physics(v, co=CO):
    """Light states and couplings in units of g; None when the number of light states is not three families and one Higgs pair."""
    x = unpack(v)
    Mu = block(x, co, ["ubar"], ["uU", "u2", "u0"])
    Md = block(x, co, ["dbar"], ["da", "db", "d1"])
    Mh = block(x, co, ["L0", "L2"], ["P", "Ha", "Hb", "H2"])
    U, su_ = kernel(Mu, 3)
    D, sd = kernel(Md, 3)
    H, sh = kernel(Mh, 1)
    L = np.linalg.svd(Mh.T)[2][17:].conj().T                             # the four light doublets of the kind L or H_d
    out = {"u heavy": su_[:6], "d heavy": sd[:6], "H heavy": sh[:18]}
    h = H[:, 0]
    y = {"P": h[:3], "Ha": h[3:12].reshape(3, 3), "Hb": h[12:15], "H2": h[15:]}
    xx = {**x, **y}
    Yu = np.zeros((3, 9), complex)
    for t, c in (("Q uU P", 0), ("Q C0 Ha u2", 1), ("Q u0 Ha C2", 2)):
        f = t.split()
        q = slot(t, [0, next(i for i, k in enumerate(f) if k[0] == "u")], xx, co[t])
        Yu[:, 3 * c:3 * c + 3] += q
        if c == 0:
            pure = Yu.copy()
    out |= {"h": y, "cubic": pure @ U, "Yu": Yu @ U, "plane part of H": float(np.linalg.norm(h[:3])), "plane part of u": np.linalg.svd(U[:3])[1]}
    Yd = []
    for a in range(4):
        l2 = L[12:, a].reshape(3, 3)
        z = {**x, "L2": l2}
        T = np.zeros((3, 9), complex)
        T[:, 3:6] = slot("Q db B1 L2", [0, 1], z, co["Q db B1 L2"])
        T[:, 6:] = slot("Q B0 d1 L2", [0, 2], z, co["Q B0 d1 L2"])
        Yd.append(T @ D)
    out["Yd of the four light doublets"] = np.array(Yd)
    return out


def ranks(v, co=CO, tol=1e-7):
    x = unpack(v)
    r = lambda M: int((np.linalg.svd(M, compute_uv=False) > tol).sum())  # noqa: E731
    return r(block(x, co, ["ubar"], ["uU", "u2", "u0"])), r(block(x, co, ["dbar"], ["da", "db", "d1"])), r(block(x, co, ["L0", "L2"], ["P", "Ha", "Hb", "H2"]))





def force_and_d(v):
    """Largest |dW| and largest |D| of the generators."""
    return float(np.abs(pack(dW(unpack(v), CO))).max()), float(np.abs(np.einsum("i,aij,j->a", v.conj(), G, v)).max())

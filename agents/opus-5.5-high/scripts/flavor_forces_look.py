# ruff: noqa: E501, E741
r"""Everything about one point of c 5 recomputed from the neutral values v alone (frames, Higgs directions and turns are found again)  (task flavor-forces)"""
import numpy as np
from flavor_forces_fit import cubics, matter_terms, pairing
from relations15_vacuum import System, W


def matrix(m, pattern, a, b, vev, K, signs=None, fixed=None):
    """Mass matrix a x b (all states, three copies); fixed = (species, vector): that field contracted with a charged vector (Yukawa matrices)."""
    M = np.zeros((3 * len(m.st[a]), 3 * len(m.st[b])), complex)
    for _, L in matter_terms(m, pattern, signs):
        for mon, c, T in L:
            f = list(mon)
            for i in range(len(f)):
                for j in range(len(f)):
                    if i == j or f[i][0] != a or f[j][0] != b:
                        continue
                    o = [k for k in range(len(f)) if k not in (i, j)]
                    if fixed is None and any(f[k][0] != "N" for k in o):
                        continue
                    t = np.transpose(T, [i, j, *o])
                    for k in reversed(o):
                        x = vev[f[k][1]] if f[k][0] == "N" else fixed[1].reshape(-1, 3)[f[k][1]]
                        t = t @ x
                    M[3 * f[i][1]:3 * f[i][1] + 3, 3 * f[j][1]:3 * f[j][1] + 3] += c * (K if len(f) == 4 else 1) * t
    return M


def light(M, tol=1e-9):
    """(null space of M x = 0 as columns, singular values)."""
    _, s, vh = np.linalg.svd(M)
    k = int((s > tol).sum())
    return vh[k:].conj().T, s


def higgs(m, v, K, signs=None):
    """Mass matrix of all L-type (rows) and H_u-type doublets with the six-field column H2a."""
    M = matrix(m, ("L or H_d", "H_u"), "L or H_d", "H_u", v, K, signs)
    T6 = cubics()
    h, c2 = m.mult["H2a"][1][0], m.mult["N2c"][1][0]
    for (i, j), s in pairing(m, "NPa", "NPa").items():
        for (l, e), r in pairing(m, "LPa", "N2e").items():
            M[3 * l:3 * l + 3, 3 * h:3 * h + 3] += s * r * K**2 / 2 * np.einsum("ljkcab,j,k,a,b->lc", T6, v[i], v[j], v[c2], v[e])
    return M


def quarks(m, v, g, K, signs=None, hint=None):
    """hint = H_u direction (12 numbers: H2b, H0a, H2a) used when two light H_u exist; it is first projected on the null space found here."""
    st = m.st
    Md = matrix(m, ("d", "~d"), "~d", "d", v, K, signs)
    Mu = matrix(m, ("u", "~u"), "~u", "u", v, K, signs)
    Me = matrix(m, ("e", "~e"), "~e", "e", v, K, signs)
    MH = higgs(m, v, K, signs)
    D, sd = light(Md)
    U, su = light(Mu)
    E, se = light(Me)
    hu, sh = light(MH, 1e-9)
    hd = np.linalg.svd(MH.T)[2][int((sh > 1e-9).sum()):].conj().T      # L-type doublets massless
    out = {"d": sd, "u": su, "e": se, "H": sh, "light d": D.shape[1], "light u": U.shape[1], "light e": E.shape[1], "light H_u": hu.shape[1]}
    if hu.shape[1] != 1:
        if hint is None:
            return out
        w = np.zeros(3 * len(st["H_u"]), complex)
        w[np.ravel([[3 * i, 3 * i + 1, 3 * i + 2] for a in ("H2b", "H0a", "H2a") for i in m.mult[a][1]])] = hint
        p = hu @ (hu.conj().T @ w)
        out["part of the asked H_u outside the null space"] = float(np.linalg.norm(p - w))
        hu = p[:, None] / np.linalg.norm(p)
    lep = m.mult["L1a"][1][0]
    P = np.eye(3 * len(st["L or H_d"]))[:, 3 * lep:3 * lep + 3]
    r = hd - P @ (P.T @ hd)
    lp = np.ravel([[3 * i, 3 * i + 1, 3 * i + 2] for i in m.mult["LPa"][1]])
    w, s, wh = np.linalg.svd(r[lp])
    h = r @ wh[0].conj()                                               # the light doublet with the largest part in LPa, without L1a
    h = h / np.linalg.norm(h)
    out["light doublets besides L1a"] = int((np.linalg.svd(r)[1] > 1e-7).sum())
    out["parts in LPa of the light doublets"] = s
    Yu = matrix(m, ("Q", "u", "H_u"), "Q", "u", v, K, signs, ("H_u", hu[:, 0])) @ U
    Yd = matrix(m, ("Q", "d", "L or H_d"), "Q", "d", v, K, signs, ("L or H_d", h)) @ D
    Yl = matrix(m, ("L or H_d", "L or H_d", "e"), "L or H_d", "e", v, K, signs, ("L or H_d", h))
    out["Ye"] = P.T @ Yl @ E
    a, x, _ = np.linalg.svd(Yu)
    b, y, _ = np.linalg.svd(Yd)
    c = np.linalg.svd(out["Ye"])[1]
    V = a[:, :3].conj().T @ b
    out |= {"y_u": x, "y_d": y, "y_e": c, "V": abs(V), "J": float((V[2, 1] * V[1, 0] * (V[2, 0] * V[1, 1]).conj()).imag), "hu": hu[:, 0], "hd": h, "frames": (U, D, E)}
    return out


def residues(m, v, K, seed=0):
    S = System(W(m.N, m.g, K, seed), m.g)
    return float(np.abs(S(v)).max())


def show(o):
    for k in ("light d", "light u", "light e", "light H_u", "light doublets besides L1a", "parts in LPa of the light doublets", "part of the asked H_u outside the null space", "y_u", "y_d", "y_e", "V", "J"):
        if k in o:
            print("  ", k, np.array2string(np.asarray(o[k]), precision=5) if np.ndim(o[k]) else o[k])
    for k in "duHe":
        s = o[k]
        print("   heavy", k, np.array2string(s[s > 1e-9], precision=3, max_line_width=200))


if __name__ == "__main__":
    import sys

    from flavor_forces_fit import ASK, Fit, string
    m, _ = string()
    g = 2.05
    F = Fit(m, g, ASK)
    for f in sys.argv[1:]:
        z = np.load(f)
        v = z[:F.nN].reshape(-1, 3)
        print(f, "F, D residue", residues(m, v, F.K), "|v| of the multiplets", {n: round(float(np.linalg.norm(v[i])), 4) for n, (a, i) in m.mult.items() if a == "N"})
        show(quarks(m, v, g, F.K, hint=z[F.block["hu"]] if len(z) > F.nN else None))

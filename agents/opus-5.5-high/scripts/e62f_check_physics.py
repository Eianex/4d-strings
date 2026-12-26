# ruff: noqa: E501, E741, B007
"""What a point of E62FC0CF2572 gives: masses, light states, Yukawa matrices, neutrinos, one- and two-loop forces (task e62f-check). Own code.

Vevs in units of 1/sqrt(alpha'); generic coefficients of order one, so sizes are examples and ranks and zeros are the content. The cubic top
coefficient is the exact one of the stored tables, 1.26 g. physics(P, v, top) returns a dictionary; print_all shows it.
"""

import numpy as np
from e62f_check_matter import Matter, light

TOP3 = 1.26  # exact cubic coefficient over g_st (data/wide2_filters.json, 'y_t / g')


def block(X, a, b, M, pa, names=False):
    i = [k for k, x in enumerate(M.kind[a]) if M.z3[x] == pa]
    j = [k for k, x in enumerate(M.kind[b]) if (M.z3[x] + pa) % 3 == 0]
    return X[np.ix_(i, j)], i, j


def lift(vec, idx, n):
    out = np.zeros((n, vec.shape[1]), complex)
    out[idx] = vec
    return out


def physics(P, v, top, yuk=None, tol=1e-13, neutrinos=None):
    M = Matter(P)
    yuk = top if yuk is None else yuk
    r = {"max": float(np.abs(v).max()), "on": int((np.abs(v) > 0).sum())}
    L = {}
    for a, b in (("Q", "Qb"), ("db", "d"), ("eb", "e")):
        X = M.mass(a, b, v, top).sum(0)
        na, nb = X.shape
        s = np.linalg.svd(X, compute_uv=False)
        l, x, _ = light(X, tol)
        r[a, b] = s
        L[a], L[b] = l, x
    L["u"] = np.eye(len(M.kind["u"]), dtype=complex)
    X = M.mass("H", "L", v, top)
    g = M.goldstone(v)
    S = X.sum(0)
    r["goldstone"] = (np.linalg.norm(S @ g["L"]), np.linalg.norm(g["H"] @ S), np.linalg.norm(g["L"]), np.linalg.norm(g["H"]))
    A, i, j = block(S, "H", "L", M, 1)
    u, s, vh = np.linalg.svd(A)
    r["H", "Hd"] = s
    L["Hu"] = lift(u[:, -1:].conj(), i, S.shape[0])
    L["Hd"] = lift(vh[-1:].conj().T, j, S.shape[1])
    r["mu by vevs"] = [abs((L["Hu"].T @ X[: k + 1].sum(0) @ L["Hd"])[0, 0]) for k in range(top + 1)]
    r["Hu parts"] = {M.kind["H"][k]: round(abs(L["Hu"][k, 0]), 4) for k in i}
    B, i, j = block(S, "H", "L", M, 2)
    u, s, vh = np.linalg.svd(B)
    r["Hb", "L"] = s
    n = int((s > tol * max(s.max(), 1e-300)).sum())
    L["Lep"] = lift(vh[n:].conj().T, j, S.shape[1])
    r["light"] = {k: x.shape[1] for k, x in L.items()}
    # Yukawa matrices on the light states
    for name, (a, b, c), (la, lb, lc) in (("up", ("Q", "u", "H"), ("Q", "u", "Hu")), ("down", ("Q", "d", "L"), ("Q", "d", "Hd")), ("lepton", ("L", "e", "L"), ("Lep", "e", "Hd"))):
        T = M.trilinear(a, b, c, v, yuk)
        Y = np.einsum("nijk,ia,jb,kc->nabc", T, L[la], L[lb], L[lc])[..., 0]
        if name == "lepton":
            Y = Y * 2 ** 0.5  # both orders of the two L in W; a common factor
        r[name] = np.linalg.svd(Y.sum(0), compute_uv=False)
        r[name + " rank by vevs"] = [int((np.linalg.svd(Y[: k + 1].sum(0), compute_uv=False) > 1e-13).sum()) for k in range(yuk + 1)]
        if name == "up":
            q = L["Q"][M.kind["Q"].index("33.0")]
            h21, h92 = (L["Hu"][M.kind["H"].index(x), 0] for x in ("21.0", "92.0"))
            r["overlaps"] = {"33 in light Q": float(np.linalg.norm(q)), "21 in H_u": abs(h21), "92 in H_u": abs(h92)}
            r["y_t/g cubic"] = TOP3 * float(np.linalg.norm(q)) * float(np.hypot(abs(h21), abs(h92)))
    if neutrinos is not None:
        nk = neutrinos
        m = P.m
        z = np.load("/tmp/e62f-check/z3.npy")[0]
        n1 = [m.name[i] for i in m.neutral if z[i] == 1]
        n2 = [m.name[i] for i in m.neutral if z[i] == 2]
        M.kind["N"], M.kind["Nb"] = n1, n2
        X = M.mass("Nb", "N", v, nk).sum(0)
        # goldstones of the hidden roots
        gold = {"N": [], "Nb": []}
        for _, t in full_roots(m):
            w = np.zeros(m.n, complex)
            w[np.array(P.cl)] = v
            x = t @ w
            for k, l in (("N", n1), ("Nb", n2)):
                y = np.array([x[m.at[q]] for q in l])
                if np.linalg.norm(y) > 1e-12:
                    gold[k].append(y)
        s = np.linalg.svd(X, compute_uv=False)
        r["N goldstones"] = {k: (np.linalg.matrix_rank(np.array(x), tol=1e-9) if x else 0) for k, x in gold.items()}
        r["N goldstone check"] = max([np.abs(X @ y).max() for y in gold["N"]] + [np.abs(y @ X).max() for y in gold["Nb"]] + [0])
        r["N masses"] = s
        _, x, _ = light(X, tol)
        if gold["N"]:
            q, _ = np.linalg.qr(np.array(gold["N"]).T)
            q = q[:, : r["N goldstones"]["N"]]
            x = x - q @ (q.conj().T @ x)
            u, sv, _ = np.linalg.svd(x, full_matrices=False)
            x = u[:, sv > 1e-6]
        r["light N"] = x.shape[1]
        T = M.trilinear("L", "H", "N", v, nk)
        Y = np.einsum("nijk,ia,jb,kc->nabc", T, L["Lep"], L["Hu"], x)[:, :, 0, :]
        r["neutrino Yukawa by vevs"] = [np.linalg.svd(Y[: k + 1].sum(0), compute_uv=False) for k in range(nk + 1)]
    r["light vectors"] = L
    return r


def full_roots(m):
    """Raising and lowering matrices of the hidden roots on all chiral fields."""
    at = {(int(m.mult[i]), *(int(m.idx[k][i][1]) for k in ("c3", "w3", "h3", "s2"))): i for i in range(m.n)}
    out = []
    for k, dim in (("h3", 3), ("s2", 2)):
        j = ("c3", "w3", "h3", "s2").index(k)
        for a in range(dim):
            for b in range(dim):
                if a == b:
                    continue
                t = np.zeros((m.n, m.n))
                for i in range(m.n):
                    kind, ix = m.idx[k][i]
                    if not kind:
                        continue
                    fr, to, sg = (b, a, 1) if kind == 1 else (a, b, -1)
                    if ix != fr:
                        continue
                    l = [int(m.idx[x][i][1]) for x in ("c3", "w3", "h3", "s2")]
                    l[j] = to
                    t[at[(int(m.mult[i]), *l)], i] = sg
                out.append(((k, a, b), t))
    return out


# ------------------------------------------------------------------ forces
MZ = 91.1876
AEM, S2W, AS = 127.95, 0.2312, 0.1180
B1, B2, B3 = 41 / 10, -19 / 6, -7.0
SUSY = np.array([33 / 5, 1.0, -3.0])
SM2 = np.array([[199 / 50, 27 / 10, 44 / 5], [9 / 10, 35 / 6, 12], [11 / 10, 9 / 2, -26]])
MSSM2 = np.array([[199 / 25, 27 / 5, 88 / 5], [9 / 5, 25, 24], [11 / 5, 9, 14]])
PAIR = {"d": np.array([2 / 5, 0, 1.0]), "L": np.array([3 / 5, 1.0, 0]), "e": np.array([6 / 5, 0, 0]), "Q": np.array([1 / 5, 3.0, 2.0])}


def run(msusy, pairs, mstring, two=True, n=400):
    """1/alpha_i (alpha_1 with 5/3) at the string scale; pairs: [(kind, mass in GeV)]. Two loops: gauge terms of SM and MSSM only."""
    a = np.array([3 / 5 * AEM * (1 - S2W), AEM * S2W, 1 / AS])
    marks = sorted({MZ, msusy, mstring, *[x for _, x in pairs if msusy < x < mstring]})
    for lo, hi in zip(marks[:-1], marks[1:], strict=True):
        dt = np.log(hi / lo) / n
        b = (SUSY.copy() if lo >= msusy else np.array([B1, B2, B3])) + sum((PAIR[k] for k, x in pairs if x <= lo and lo >= msusy), np.zeros(3))
        c = (MSSM2 if lo >= msusy else SM2) if two else np.zeros((3, 3))
        for _ in range(n):
            a = a - dt / (2 * np.pi) * (b + c @ (1 / a) / (4 * np.pi))
    return a


def forces(pairs, unit_factor=None):
    """Best miss over the superpartner scale: levels (2, 2, 10/3), so the three 1/alpha_i must meet at M_s ~ 5.27e17 g_st GeV (1/alpha = 2 x)."""
    best = {}
    for two in (False, True):
        res = []
        for ms in np.logspace(3, 12, 37):
            x = 12.0
            for _ in range(12):
                gst = np.sqrt(4 * np.pi / x)
                mstr = 5.27e17 * gst
                unit = gst * 2.435e18 / 2
                p = [(k, max(s * unit * gst, 1.0)) for k, s in pairs]
                a = run(ms, p, mstr, two, 60)
                if not (a > 0).all():
                    break
                x = 0.5 * x + 0.5 * a.mean() / 2
            if (a > 0).all():
                res.append((float(a.max() - a.min()), float(ms), a, x))
        best[2 if two else 1] = min(res, key=lambda t: t[0]) if res else None
    return best

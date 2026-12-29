# ruff: noqa: E501
"""M14, class 61: masses, light Yukawas, proton operators and sneutrino-vev neutrino mass over the scale of the superpartners, from the orders of light_masses_orders.py (task light-masses).

Every entry = (number of order one) x v^n x (m_S / M)^k, M = 4e17 GeV; no coefficient is calculated and none is fitted.  Light states: null spaces of the whole mass matrices (30 digits).
Higgs pair: the lightest H L pair (22-vev set: the one with most 68.1).  G4 = lambda' lambda'' / m_S^2 by exchange of a d scalar; G5 = 3e-3 C / (M m_S), C = QQQL or uude of the light states.
Limit used by the line: G < 8e-33 GeV^-2 (tau 2.4e34 years); tau goes as G^-2.
Run: python FILE ORDERS.json OUT.json [seeds]
"""

import json
import sys

import mpmath as mp
import numpy as np

mp.mp.dps = 40
M, LIM = 4e17, 8e-33
E2, E3 = ["2.1", "5.3", "8.3", "56.1", "58.1"], ["5.0", "8.0", "59.0"]
EATEN = {"e": [E2, E2], "eb": [E3, E3]}                            # one list of fields (its class) for every eaten direction, class 61 of M14


conj = np.vectorize(lambda z: mp.conj(z), otypes=[object])


def field_lists(o):
    pos = {"mass Q": ("Q", "Qb"), "mass d": ("d", "db"), "mass e": ("e", "eb"), "mass L": ("H", "L"), "QuH": ("Q", "u", "H")}
    f = {}
    for op, ty in pos.items():
        for nm in o[op]:
            for t, n in zip(ty, nm.split(), strict=True):
                f.setdefault(t, {})[n] = 1
    return {t: list(v) for t, v in f.items()}


def tensor(o, f, ty, v, x, rng, only=None):
    """Object array of the coefficients of one operator; ONLY = (k, W or not) kept."""
    a = np.zeros([len(f[t]) for t in ty], dtype=object) + mp.mpc(0)
    for nm, (k, hol, n) in o.items():
        c = mp.mpc(complex(rng.uniform(0.5, 1.5) * np.exp(1j * rng.uniform(-np.pi, np.pi))))
        i = tuple(f[t].index(z) for t, z in zip(ty, nm.split(), strict=True))
        if k == 0 and hol is not None:
            a[i] = c * mp.mpf(v) ** hol
        elif n is not None:
            a[i] = c * mp.mpf(v) ** n * mp.mpf(x) ** (k or 2)
    return a


def svd(a, full=True):
    """a = u s w, u and w square."""
    p, q = a.shape
    n = max(p, q)
    z = mp.zeros(n, n)
    for i in range(p):
        for j in range(q):
            z[i, j] = a[i, j]
    u, s, w = mp.svd_c(z)
    g = lambda m: np.array([[m[i, j] for j in range(n)] for i in range(n)], dtype=object)  # noqa: E731
    return g(u), [float(s[i]) for i in range(min(p, q))], g(w)


def rot(a, *us):
    for k, u in enumerate(us):
        if u is not None:
            a = np.moveaxis(np.tensordot(a, u, axes=(k, 0)), -1, k)
    return a


size = np.vectorize(lambda z: float(abs(z)))


def cut(names, dirs, r):
    """Basis of the fields NAMES orthogonal to one random vector for every eaten direction."""
    n = len(names)
    if not dirs:
        return np.array([[mp.mpc(i == j) for j in range(n)] for i in range(n)], dtype=object)
    a = np.array([[mp.mpc(complex(*r.normal(size=2))) if q in d else mp.mpc(0) for q in names] for d in dirs], dtype=object)
    return conj(svd(a)[2]).T[:, len(dirs) :]


def case(o, v, ms, seed, higgs=None, eaten=EATEN):
    r, f, x = np.random.default_rng(seed), field_lists(o), ms / M
    t = lambda op, *ty: tensor(o[op], f, ty, v, x, r)  # noqa: E731
    light, pairs = {}, {}
    for a, op in (("Q", "mass Q"), ("d", "mass d"), ("e", "mass e")):
        z, left = t(op, a, a + "b"), None
        if eaten.get(a) or eaten.get(a + "b"):                     # directions T v eaten by broken gauge roots, here random in their class
            left, right = cut(f[a], eaten.get(a, []), r), cut(f[a + "b"], eaten.get(a + "b", []), r)
            z = left.T @ z @ right
        u, s, _ = svd(z)
        n = z.shape[0]
        light[a], pairs[a] = conj(u[:n, n - 3 :]), s               # light = null space of the mass matrix
        if left is not None:
            light[a] = left @ light[a]
    zl = t("mass L", "H", "L")
    if eaten.get("L") or eaten.get("H"):
        raise NotImplementedError("eaten doublets")
    u, s, w = svd(zl)
    nh = len(f["H"])
    # padded to 7 x 7: the first four singular values are the pairs when all are different from zero
    j = nh - 1 if higgs is None else int(np.argmax([float(abs(u[f["H"].index(higgs), i])) for i in range(nh)]))
    hu, hd, light["L"] = conj(u[:nh, j]), conj(w[j]), conj(w[nh:]).T
    pairs["L"], mu = [q for i, q in enumerate(s) if i != j], s[j]
    yu = np.tensordot(rot(t("QuH", "Q", "u", "H"), light["Q"]), hu, axes=(2, 0))
    qdl = rot(t("QdL", "Q", "d", "L"), light["Q"], light["d"])
    lle = t("LLe", "L", "L", "e")
    lle = rot(lle - np.swapaxes(lle, 0, 1), None, None, light["e"])
    yd, ye = np.tensordot(qdl, hd, axes=(2, 0)), np.tensordot(rot(lle, light["L"]), hd, axes=(1, 0))
    uu, su, wu = svd(yu)
    ud, sd, wd = svd(yd)
    _, se, _ = svd(ye)
    ur, dr = conj(wu).T, conj(wd).T                                 # lightest = column 2
    lp = rot(qdl, conj(uu), dr, light["L"])                         # Q in the basis of the up quarks
    udd = t("udd", "u", "d", "d")
    lpp = rot(udd - np.swapaxes(udd, 1, 2), ur, light["d"] @ dr, light["d"] @ dr)
    amp = np.einsum("ak,bki->abi", lpp[2], lp)                      # u1 d_a d_k times Q_b d_k L_i
    g4 = max(size(amp[a, b]).max() for a, b in ((2, 2), (1, 2), (2, 1))) / ms**2
    qql = t("QQQL", "Q", "Q", "Q", "L")
    qql = sum(np.transpose(qql, p + (3,)) for p in ((0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)))
    ql = light["Q"] @ conj(uu)
    cl = size(rot(qql, ql, ql, ql, light["L"])[2, 2, 1]).max()
    uude = t("uude", "u", "u", "d", "e")
    cr = size(rot(uude + np.swapaxes(uude, 0, 1), ur, ur, light["d"] @ dr, light["e"])[2, 1, 2]).max()
    return {"pairs (GeV)": {k: sorted(float(q) * M for q in z) for k, z in pairs.items()}, "mu (GeV)": mu * M, "y_u": su[:3], "y_d": sd[:3], "y_e": se[:3], "lambda' with light quark, largest": size(lp[2]).max(), "lambda'' with u1, largest": size(lpp[2]).max(),
            "G4": g4, "C QQQL": cl, "C uude": cr, "G5": 3e-3 * max(cl, cr) / M / ms}


def median(rows):
    if isinstance(rows[0], dict):
        return {k: median([q[k] for q in rows]) for k in rows[0]}
    return np.median(np.array(rows, float), 0).tolist()


def main(orders, out, seeds="12"):
    d, res = json.load(open(orders)), {}
    for tag, v in (("all 46 fields on", 0.2), ("all 46 fields on", 0.1), ("25 vevs", 0.15), ("22 vevs", 0.15)):
        for ms in (3e3, 1e5, 1e7, 1e9, 1e10, 1e11, 5e11, 1e12, 1e13):
            z = median([case(d[tag], v, ms, s, "68.1" if tag == "22 vevs" else None) for s in range(int(seeds))])
            g = max(z["G4"], z["G5"])
            z |= {"proton lifetime (years)": 2.4e34 * (LIM / g) ** 2, "sneutrino-vev neutrino, xi = 1 (eV)": 8.3e3 * 0.5 / ms * 1e9}
            res[f"{tag}, v = {v}, m_S = {ms:.0e}"] = z
            e = lambda q: "[" + " ".join(f"{i:.0e}" for i in q) + "]" if isinstance(q, list) else f"{q:.1e}"  # noqa: E731
            print(tag, v, f"{ms:.0e}", {k: ({a: e(b) for a, b in q.items()} if isinstance(q, dict) else e(q)) for k, q in z.items()}, flush=True)
    with open(out, "w") as h:
        json.dump(res, h, indent=0)


if __name__ == "__main__":
    main(*sys.argv[1:])

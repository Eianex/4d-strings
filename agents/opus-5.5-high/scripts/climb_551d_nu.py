# ruff: noqa: E501
"""551D40AD725A, character 39: the neutral fermions at a certified zero, in extended precision (task 551d-climb).

The point is solved again in 113-bit numbers (b565_top_rule_true.fine), the N N and L H_u N tensors are summed in 113-bit numbers at consistent order (N N with at
most k - 2 vevs, L H_u N with at most k - 3) and the linear algebra is done with mpmath, 50 digits. N = odd neutral states orthogonal (hermitian sense) to the
directions eaten by the odd hidden vectors. An N counts as massless if its pivot is below 1e-25 of the largest (complete pivoting on the symmetric matrix).
Light spectrum: Takagi values of [[-D_H M_H^-1 D_H^T, D_Z], [D_Z^T, 0]] (seesaw on the massive N, Dirac terms with the massless ones Z).
nu  X.pkl SOURCE TAG OUT.json K [DRAWS] [HIGH2] [KN]    both laws, seeds 100...; KN: N N terms with at most KN vevs and L H_u N with at most KN - 1 (trend, not consistent)
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE nu ...
"""

import json
import sys

import a2cubed_alist_walk as aw
import a2cubed_b8_walk as bw
import b565_degree9_solve as so
import b565_top_rule_true as tz
import climb_551d as cl
import mpmath as mp
import numpy as np

mp.mp.dps = 50
EV = 1e9


def text(x):
    return np.format_float_scientific(x, unique=True)


def mpc(z):
    return mp.mpc(mp.mpf(text(np.longdouble(z.real))), mp.mpf(text(np.longdouble(z.imag))))


def matrix(a):
    a = np.asarray(a, np.clongdouble)
    m = mp.matrix(*a.shape)
    for i in range(a.shape[0]):
        for j in range(a.shape[1]):
            m[i, j] = mpc(a[i, j])
    return m


def null(a, low=1e-25):
    """(orthonormal null vectors as columns, pivots) of a square mp matrix by elimination with complete pivoting; pivots below LOW times the largest are zero."""
    n = a.rows
    a = [[a[i, j] for j in range(n)] for i in range(n)]
    col, piv, r = list(range(n)), [], 0
    for r in range(n):
        best, bi, bj = mp.mpf(0), r, r
        for i in range(r, n):
            for j in range(r, n):
                z = abs(a[i][j])
                if z > best:
                    best, bi, bj = z, i, j
        if piv and best < low * piv[0] or best == 0:
            break
        a[r], a[bi] = a[bi], a[r]
        for row in a:
            row[r], row[bj] = row[bj], row[r]
        col[r], col[bj] = col[bj], col[r]
        piv.append(best)
        p = a[r][r]
        a[r] = [z / p for z in a[r]]
        for i in range(n):
            if i != r and a[i][r] != 0:
                f = a[i][r]
                a[i] = [x - f * y for x, y in zip(a[i], a[r], strict=True)]
    else:
        r = n
    rank = len(piv)
    vecs = []
    for j in range(rank, n):
        z = [mp.mpc(0)] * n
        z[col[j]] = mp.mpc(1)
        for i in range(rank):
            z[col[i]] = -a[i][j]
        for w in vecs:                                                   # Gram-Schmidt, hermitian
            c = sum(mp.conj(x) * y for x, y in zip(w, z, strict=True))
            z = [y - c * x for x, y in zip(w, z, strict=True)]
        nz = mp.sqrt(sum(abs(x) ** 2 for x in z))
        vecs.append([x / nz for x in z])
    return vecs, piv


def neutral(d, p, y, k, kn=None):
    """One draw (p.c set and cut by the caller): dict of the neutral spectrum. y: vevs in 113-bit numbers."""
    v = y.astype(complex)
    with np.errstate(all="ignore"):
        r = p.numbers(v, True)
    # light L and H_u directions as in b565_walk.Phys.numbers (double precision: 1e-16 of contamination)
    t = p.tensors(v)
    ph = d["phase"]
    ml = t["ML"]
    hu = p.higgs(ml[np.ix_(p.oh, p.ol)])[0]
    la, lb = p.r["L"] != ph["Hu"], p.co["L"] == ph["L"]
    ll = bw.null(ml[np.ix_(la, lb)], 3)
    del la
    # tensors in 113 bits
    w = p.c.astype(np.clongdouble) * np.append(y.astype(np.clongdouble), 1)[d["pos"]].prod(1)
    ten = {}
    for name in ("MN", "yn"):
        kk = p.k[name]
        s = int(np.prod(d["shape"][name]))
        a = np.zeros(s, np.clongdouble)
        np.add.at(a, d["ent"][kk], w[kk])
        ten[name] = a.reshape(d["shape"][name])
    n = ten["MN"] + ten["MN"].T
    yn = np.einsum("abc,ai,b->ic", ten["yn"], ll.astype(np.clongdouble), hu.astype(np.clongdouble))
    gold = [x for a in d["vec N"] if np.linalg.norm(x := a @ v) > 1e-9]
    if gold:
        g = np.array([a @ y.astype(np.clongdouble) for a in d["vec N"] if np.linalg.norm(a @ v) > 1e-9])
        rk = int(np.linalg.matrix_rank(g.astype(complex), 1e-9))
        pr = np.linalg.svd(g.astype(complex))[2][rk:].T                 # columns x with g^dagger-orthogonality: sum conj(g_i) x_i = 0 (hermitian complement of the eaten directions)
    else:
        rk, pr = 0, np.eye(len(n))
    pr = pr.astype(np.clongdouble)
    nn, dd = pr.T @ n @ pr, yn @ pr
    M, D = matrix(nn), matrix(dd) * mp.mpf(aw.VH) / mp.mpf(aw.MS)
    size = M.rows
    Z, piv = null(M)
    kz = len(Z)
    Mp = M.copy()
    for z in Z:
        for i in range(size):
            for j in range(size):
                Mp[i, j] += mp.conj(z[i]) * mp.conj(z[j])
    inv = mp.inverse(Mp) if kz < size else None
    Zm = mp.matrix(size, max(kz, 1))
    for a, z in enumerate(Z):
        for i in range(size):
            Zm[i, a] = z[i]
    DZ = D * Zm if kz else mp.matrix(3, 0)
    see = -(D * inv * D.T) + (DZ * DZ.T if kz else mp.zeros(3))
    eff = mp.matrix(3 + kz, 3 + kz)
    for i in range(3):
        for j in range(3):
            eff[i, j] = see[i, j]
        for a in range(kz):
            eff[i, 3 + a] = DZ[i, a]
            eff[3 + a, i] = DZ[i, a]
    light = sorted(float(x) * aw.MS * EV for x in mp.svd_c(eff, compute_uv=False))
    seesaw = sorted(float(x) * aw.MS * EV for x in mp.svd_c(see, compute_uv=False))
    dirac = sorted(float(x) * aw.MS * EV for x in mp.svd_c(DZ, compute_uv=False)) if kz else []
    # masses of the N themselves: singular values of the symmetric matrix (double precision is enough above 1e-13 of the largest; the small ones from the pivots)
    sv = np.sort(np.linalg.svd(nn.astype(complex), compute_uv=False))
    return {"N": int(size), "eaten": rk, "N without mass": kz, "least pivots over the largest": [float(x / piv[0]) for x in piv[-3:]], "lightest N with mass, GeV (pivot)": float(piv[-1] * aw.MS) if piv else None,
            "N masses GeV, five lightest in double precision": [float(x * aw.MS) for x in sv[:5]], "light states eV": light, "seesaw alone eV": seesaw, "Dirac with the massless N, eV": dirac,
            "first code: N without mass, Dirac eV, nu3 eV": [int(r["N without mass"]), float(r["Dirac, eV"]), float(r["neutrinos, eV"][2])]}


def passes(q):
    """Check 13: the heaviest of the three lightest states in 0.03 to 0.5 eV and no other neutral state between it and 1 MeV... judged on the light spectrum."""
    s = sorted(q["light states eV"])
    return bool(0.03 <= s[2] <= 0.5 and all(x > 1e6 for x in s[3:])) if len(s) >= 3 else False


def nu(path, source, tag, out, k, draws=20, high2=None, kn=None):
    k, draws = int(k), int(draws)
    high2 = None if high2 in (None, "-") else int(high2)
    d, m, p = cl.setup(path, k, high2)
    pts = cl.points(d, source)
    name = next(t for t in pts if tag in t)
    v = pts[name]
    y, V, _, _ = tz.fine(m, v, k, 30, 1e-15, tz.sharp(m))
    res = {"tag": name, "degree": k, "V in 113 bits": V, "order": f"N N with at most {int(kn) if kn else k - 2} vevs, L H_u N with at most {int(kn) - 1 if kn else k - 3}" + (" (NOT the consistent order: trend only)" if kn else " (consistent)"), "digits": mp.mp.dps}
    print(json.dumps(res), flush=True)
    for nm in "AB":
        cl.law(nm)
        rows = []
        for s in range(100, 100 + draws):
            p.draw(np.random.default_rng(s))
            so.cut(p, d, (int(kn) + 2) if kn else k)
            q = neutral(d, p, y, k)
            q["passes"] = passes(q)
            rows.append(q)
            print(nm, s, "N0", q["N without mass"], "lightest N GeV", f"{q['lightest N with mass, GeV (pivot)']:.2e}", "light eV", [f"{x:.2e}" for x in q["light states eV"]], "Dirac", [f"{x:.1e}" for x in q["Dirac with the massless N, eV"]], "first code", q["first code: N without mass, Dirac eV, nu3 eV"], flush=True)
        qs = lambda f, rows=rows: [float(f"{x:.3g}") for x in np.percentile([f(q) for q in rows], [5, 50, 95])]  # noqa: E731
        res[f"law {nm}"] = {"draws": draws, "N without mass (counts)": np.bincount([q["N without mass"] for q in rows]).tolist(), "lightest N with mass GeV, 5 50 95 %": qs(lambda q: q["lightest N with mass, GeV (pivot)"]),
                            "heaviest of the three lightest states eV": qs(lambda q: sorted(q["light states eV"])[2]), "second eV": qs(lambda q: sorted(q["light states eV"])[1]), "lightest eV": qs(lambda q: sorted(q["light states eV"])[0]),
                            "heaviest light state of all, eV": qs(lambda q: max(q["light states eV"])), "check 13 passes": float(np.mean([q["passes"] for q in rows])), "rows": rows}
        print(nm, json.dumps({a: b for a, b in res[f"law {nm}"].items() if a != "rows"}), flush=True)
        json.dump(res, open(out, "w"), indent=0)
    cl.law("A")


if __name__ == "__main__":
    {"nu": nu}[sys.argv[1]](*sys.argv[2:])

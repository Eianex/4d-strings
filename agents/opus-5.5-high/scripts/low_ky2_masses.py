# ruff: noqa: E501, E741
r"""Masses of quarks, leptons and neutrinos, and proton decay by the extra d pair, on the sets of low_ky2_best.py  (task low-ky-2, step 3)

Size of every value .56 sqrt(X/6) (X from the set); every coupling: the allowed product of values of largest size, by an exact integer programme with the rules of m33_orders.least (up to 24 values).
Coefficient of each term: random sign times a factor between 1/3 and 3, 400 draws, fixed seed; Yukawa = g size, mass = UNIT size (low_ky2_m39.py).  All at the string scale: no running of the masses.
Neutrinos: m = 174^2 y M^-1 y^T.  Proton: C(QQQL) and C(uude) in the basis of quark masses (d basis for Q), with squark mass m_S and gaugino mass m_f, loop alpha / 4 pi, |C| < 3e-32 GeV^-2.
Repeated with every exponent multiplied by 0.7 and 1.3: how the numbers follow the sizes.
Run: python low_ky2_masses.py HIT.json BEST.json OUT.json
"""
import itertools
import json
import sys

import numpy as np
from low_ky2_best import Exact
from low_ky2_m39 import LIMIT, UNIT, X0, G
from m33_orders import PLANE, R
from scipy.optimize import Bounds, LinearConstraint, milp
from sixth_lattices_tests import model
from sixth_susy_parity import parities


def largest(S, F, on, lg, top=24, singlet=True, limit=30):
    """(exponent, values used) of the largest allowed product of the fields `on` in front of F; None if there is none."""
    w = S.w
    v = (S.Xs if singlet else S.X)[list(F)].sum(0) / 72
    B, X = S.X[on] / 72, S.X / 72
    U = np.linalg.svd(X[:, :w], full_matrices=False)
    U = U[2][U[1] > 1e-6]
    r = np.concatenate([R[p] for p in PLANE])
    pl, o = np.zeros((3, len(r))), 0
    for a, p in enumerate(PLANE):
        pl[a, o:o + len(p)] = -1
        o += len(p)
    A = np.vstack([np.c_[U @ B[:, :w].T, np.zeros((len(U), len(r)))], np.c_[B[:, w:w + 8].T, r.T], np.c_[B[:, w + 8:].T, pl]])
    b = np.r_[-U @ v[:w], -v[w:w + 8], 1 - v[w + 8:]]
    n = np.r_[np.ones(len(on)), np.zeros(len(r))]
    z = milp(np.r_[lg, np.zeros(len(r))], constraints=[LinearConstraint(A, b - 1e-5, b + 1e-5), LinearConstraint(n[None], max(0, 3 - len(F)), top)], integrality=np.ones(len(n)), bounds=Bounds(0, top), options={"time_limit": limit})
    if z.x is None:
        return None
    k = np.round(z.x[:len(on)]).astype(int)
    return float(k @ lg), {int(on[i]): int(k[i]) for i in np.nonzero(k)[0]}


def equal_families(M, A, B):
    """True if two terms have the same scalar products of left momenta and the same right charges up to order of the planes: then their coefficients have the same modulus."""
    g = [np.round(M.P[list(t)] @ M.P[list(t)].T, 3) for t in (A, B)]
    h = [np.sort(np.round(M.h[list(t)], 3), axis=1) for t in (A, B)]
    return bool(np.allclose(*g) and np.allclose(*h))


def couplings(M, odd, x):
    E, a, on = Exact(M), M.at, sorted(x)
    lg = np.array([1 + np.log(max(x[i], 1e-3) / 6) / 2 / np.log(.56) for i in on])
    f = lambda n, q=True: [int(i) for i in a[n][odd[a[n]] == q]]        # noqa: E731
    Q, Qd, u, d, e, L, N = (f(n) for n in ("Q+", "Q-", "u", "d", "e", "L-", "N"))
    H, Hd, De, Dm = f("Hu-", False), f("L+", False), f("d", False), f("~d", False)
    tab = lambda *K: np.array([(largest(E, c, on, lg) or (np.inf,))[0] for c in itertools.product(*K)]).reshape([len(k) for k in K])   # noqa: E731
    return {"up": tab(Q, u, H)[..., 0], "down": tab(Qd, d, Hd)[..., 0], "lepton": tab(L, e, Hd)[..., 0], "Dirac": tab(L, N, H)[..., 0], "Majorana": tab(N, N), "mu": tab(H, Hd),
            "D~D": tab(De, Dm), "QQ~D": tab(Q, Q, Dm), "QLD": tab(Q, L, De), "ue~D": tab(u, e, Dm), "udD": tab(u, d, De)}


def numbers(z, s=1., draws=400):
    """Medians and 5 to 95 per cent; s: factor on every exponent (1: sizes of the set)."""
    rng, out = np.random.default_rng(1), {}
    size = {k: np.where(np.isfinite(v), .56**(s * np.where(np.isfinite(v), v, 0)), 0.) for k, v in z.items()}
    co = lambda k: size[k] * rng.choice([-1, 1], size[k].shape) * np.exp(rng.uniform(-np.log(3), np.log(3), size[k].shape))   # noqa: E731
    put = lambda k, v: out.setdefault(k, []).append(v)                 # noqa: E731
    sym = lambda A: (np.triu(A) + np.triu(A, 1).T)                     # noqa: E731
    for _ in range(draws):
        U, dd, V = np.linalg.svd(co("down"))
        Uu, uu, Vu = np.linalg.svd(co("up"))
        Ul, ll, Ve = np.linalg.svd(co("lepton"))
        put("up y", G * uu)
        put("down y", G * dd)
        put("lepton y", G * ll)
        K = np.abs(Uu.T @ U)
        put("CKM us, cb, ub", np.array([K[1, 2], K[0, 1], K[0, 2]]))
        Mn, y = UNIT * sym(co("Majorana")), G * 174 * co("Dirac")
        s_ = np.linalg.svd(Mn)[1]
        put("Majorana masses (GeV)", s_)
        if s_[-1] > 1e-12 * s_[0]:
            put("neutrino masses (eV)", 1e9 * np.linalg.svd(y @ np.linalg.inv(Mn) @ y.T)[1])
        inv = np.linalg.pinv(UNIT * co("D~D"))
        A = co("QQ~D")
        C1 = G**2 * np.einsum("ijc,cd,kld->ijkl", A + A.transpose(1, 0, 2), inv, co("QLD"))
        C2 = G**2 * np.einsum("iec,cd,jkd->ijke", co("ue~D"), inv, co("udD"))
        C1 = np.einsum("ijkl,ia,jb,kc->abcl", C1, U, U, U)[::-1, ::-1, ::-1]
        C2 = np.einsum("ijke,ia,jb,kc,ed->abcd", C2, Vu.T, Vu.T, V.T, Ve.T)[::-1, ::-1, ::-1, ::-1]
        C2 = C2 - C2.transpose(1, 0, 2, 3)
        put("QQQL, two lightest families (1/GeV)", max(np.abs(C1[i, j, k]).max() for i, j, k in itertools.product(range(2), repeat=3) if not i == j == k))
        put("uude, u c, d or s, e or mu (1/GeV)", np.abs(C2[0, 1, :2, :2]).max())
        put("uude, u t, d or s, any lepton (1/GeV)", np.abs(C2[0, 2, :2]).max())
    r = {k: [[float(f"{x:.2g}") for x in np.atleast_1d(np.quantile(np.array(v), q, axis=0))] for q in (.5, .05, .95)] for k, v in out.items()}
    r["least m_S^2 / m_f (GeV), QQQL"] = [float(f"{x / X0 / 4 / np.pi / LIMIT:.2g}") for x in np.quantile(out["QQQL, two lightest families (1/GeV)"], [.5, .05, .95])]
    r["least m_S^2 / m_f (GeV), uude with u c"] = [float(f"{x / X0 / 4 / np.pi / LIMIT:.2g}") for x in np.quantile(out["uude, u c, d or s, e or mu (1/GeV)"], [.5, .05, .95])]
    return r


if __name__ == "__main__":
    hit, best, out = json.load(open(sys.argv[1])), json.load(open(sys.argv[2])), []
    for d, b in zip(hit, best, strict=False):
        M = model("a4", d | {"y": np.array(d["y"]), "V": tuple(d["V"])})
        _, X, _ = parities(M)
        for m in b["models"]:
            if not m["set"]:
                continue
            x = {int(k): v for k, v in m["set"].items()}
            z = couplings(M, (X @ np.array(m["z"]) % 2).astype(bool), x)
            r = {"V": d["V"], "kept": m["kept"], "z": m["z"], "exponents": {k: [[None if not np.isfinite(t) else round(float(t), 1) for t in q] for q in np.atleast_2d(v).reshape(-1, v.shape[-1])] for k, v in z.items()}, "numbers": numbers(z), "numbers, exponents x 0.7": numbers(z, .7), "numbers, exponents x 1.3": numbers(z, 1.3)}
            a, odd, r["two heaviest families"] = M.at, (X @ np.array(m["z"]) % 2).astype(bool), {}
            F = {n: [int(i) for i in a[n][odd[a[n]] == q]] for n, q in (("Q+", True), ("Q-", True), ("u", True), ("d", True), ("e", True), ("L-", True), ("Hu-", False), ("L+", False))}
            E, on = Exact(M), sorted(x)
            for n, K in {"up": ("Q+", "u", "Hu-"), "down": ("Q-", "d", "L+"), "lepton": ("L-", "e", "L+")}.items():
                t = [(c, tuple(z_[1])) for c in itertools.product(*[F[k] for k in K]) if (z_ := largest(E, c, on, np.ones(len(on)), 1))]
                r["two heaviest families"][n] = {"terms": t, "equal coefficients": len(t) == 2 and equal_families(M, t[0][0] + t[0][1], t[1][0] + t[1][1])}
            out.append(r)
            print(d["V"], r["two heaviest families"], flush=True)
            print(d["V"], m["kept"], flush=True)
            for k in ("exponents", "numbers", "numbers, exponents x 0.7", "numbers, exponents x 1.3"):
                for p, q in r[k].items():
                    print("  ", k if k != "exponents" else "", p, q, flush=True)
            json.dump(out, open(sys.argv[3], "w"), separators=(",", ":"))

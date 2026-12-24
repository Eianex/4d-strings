# ruff: noqa: E501, E741, UP031
"""Tests added after the start of the task light-vector: Yukawa ranks, proton terms, F = 0. Run: python SETS.json MODEL WIDE.json [KMAX] [vR]

Superpotential terms (three charged fields) v^k, k <= KMAX, every selection rule, hidden invariants exact up to six fields, random coefficients of
modulus 1/3 to 3 (GENERIC: no instanton action is computed). Vevs: the exact D-flat ones, scaled to the geometric mean eps of the forces fit.
Masses and dimension-5 coefficients in units M* = g_st 1.22e18 GeV. Light states = null spaces of the mass matrices of the same set.
F = 0: fields outside the set give equations sum_i c_i v^(m_i) = 0; for generic coefficients all vevs non-zero solve them if the matrix
of exponent ratios has rank = number of equations (test of a2cubed_anneal.py), and no term of W is made of the set alone."""

import itertools
import json
import sys

import a2cubed_check_models as cm
import a2cubed_rank_tests as rt
import light_vector_lib as lv
import numpy as np
from light_vector_orders import Orders


class Extra:
    def __init__(self, M, s, kmax=5, vr=False):
        self.M, self.st, self.f = M, M.st, M.f
        S = [tuple(v["id"]) for v in s["vevs"]]
        x = M.flat(S)
        v = np.sqrt(np.array([float(t) for t in x]))
        eps, g = s["forces"]["eps"], np.sqrt(4 * np.pi / s["forces"]["1/alpha_st"])
        v *= eps / np.exp(np.log(v).mean())
        self.h, self.chi = tuple(s["H_u"]["id"]), tuple(s["chi' (e-type component)"]["id"])
        self.star, self.eps = g * 1.22e18, eps
        self.S0, self.n0 = S, len(S)
        if vr:
            S = [*S, tuple(s["N' (its neutral partner)"]["id"]), tuple(s["N (other small vev, neutral member of its doublet)"]["id"])]
            v = np.r_[v, [s["forces"]["v_R GeV"] / self.star] * 2]
        self.S, self.v, self.k = S, v, kmax
        self.O = Orders(M, S, max(kmax, 6))
        self.O.kmax = kmax
        self.rng = np.random.default_rng(11)

    def mass(self, a, b):
        t = self.O.block(a, b)
        return sum(self.O.matrices(t, (len(a), len(b)), self.v))

    def amp(self, comps):
        """(sum of the terms, lowest k) of three charged components."""
        f, O = self.f, self.O
        ids = [c[0] for c in comps]
        p = sum(f.mult[i]["perp"][c] for i, c in comps)
        z, low = 0j, None
        if (p % 6).any():
            return z, low
        for k in range(self.k + 1):
            for m in O.monomials(ids, -(p // 6), k):
                full = (*ids, *(self.S[n][0] for n in m))
                cc = (*(c for _, c in comps), *(self.S[n][1] for n in m))
                if not self.st.sm_n(full, cc):
                    continue
                if k <= 3:
                    o = sorted(range(len(full)), key=lambda j: full[j])
                    c = self.st.ten(tuple(full[j] for j in o), tuple(cc[j] for j in o))
                else:
                    c = np.exp(2j * np.pi * self.rng.random()) * 3 ** self.rng.uniform(-1, 1)
                if c:
                    z += c * np.prod(self.v[m])
                    low = k if low is None else low
        return z, low

    def tensor(self, A, B, C, sign=0):
        """sign = +1 or -1: (anti)symmetric in the last two lists (the same list twice)."""
        t, low = np.zeros((len(A), len(B), len(C)), complex), {}
        for (i, a), (j, b), (k, c) in itertools.product(enumerate(A), enumerate(B), enumerate(C)):
            if sign and (k < j or (sign < 0 and k == j)):
                continue
            t[i, j, k], n = self.amp((a, b, c))
            if sign:
                t[i, k, j] = sign * t[i, j, k]
            if n is not None:
                low[a, b, c] = n
        return t, low


def light(m):
    """Columns: states x with x^T m = 0 to 1e-9 of the largest entry's scale, and the heavy singular values."""
    if not m.size:
        return np.eye(m.shape[0]), []
    u, s, _ = np.linalg.svd(m)
    r = int((s > 1e-14).sum())
    return u[:, r:].conj(), s[:r]


def main(path, name, wide, kmax=5, vr=""):
    with open(path, encoding="utf8") as fo:
        sets = json.load(fo)[name]["sets"]
    M = lv.LR(lv.load(name, wide))
    for n, s in enumerate(sets):
        X = Extra(M, s, int(kmax), bool(vr))
        report(name, n, X)
        fzero(X)
        print(round(cm.memory()), "MB", flush=True)


def sv(m):
    return ["%.1e" % x for x in np.linalg.svd(m, compute_uv=False)] if m.size else []


def report(name, n, X):
    of = X.M.of
    Q, U, D, L, E = (of(t) for t in (lv.Q, lv.U, lv.D, lv.L, lv.E))
    UB, DB, EB, HU = (of(t) for t in (lv.UB, lv.DB, lv.EB, lv.HU))
    print("====", name, "set", n, "vevs", len(X.S), "eps", X.eps, "M* %.2e" % X.star)
    zu, su = light(X.mass(U, UB)) if UB else (np.eye(len(U)), [])
    md = X.mass(D, DB)
    zd, sd = light(md)
    ze, se = light(X.mass(E, EB))
    ml = X.mass(L, HU)
    zl, sl = light(ml)
    zh, _ = light(ml.T)
    print("light u d e L Hu:", [z.shape[1] for z in (zu, zd, ze, zl, zh)], "heavy d", ["%.0e" % x for x in sd], "L", ["%.0e" % x for x in sl], "e", ["%.0e" % x for x in se])
    for t, A, z in (("u", U, zu), ("d", D, zd), ("e", E, ze), ("L", L, zl)):
        w = (abs(z) ** 2).sum(1)
        print("  light", t, {a[0]: float(round(x, 3)) for a, x in zip(A, w, strict=True) if x > 5e-4})
    print("share of H_u in the light state", np.abs(zh[HU.index(X.h)]).round(3))
    yu, low = X.tensor(Q, U, HU)
    print("up terms (Q, u, H_u):", {(q[0], u[0], h[0]): k for (q, u, h), k in low.items()})
    print("  light up singular values", [sv(np.einsum("quh,ua,h->qa", yu, zu, zh[:, i])) for i in range(zh.shape[1])])
    yd, low = X.tensor(Q, D, L)
    print("Q d L terms", len(low), "lowest", {k: sum(v == k for v in low.values()) for k in sorted(set(low.values()))})
    print("  cubic", [(q, d, l) for (q, d, l), k in low.items() if k == 0])
    ydl = np.einsum("qdl,da,lb->qab", yd, zd, zl)
    rng = np.random.default_rng(5)
    c = rng.normal(size=zl.shape[1]) + 1j * rng.normal(size=zl.shape[1])
    print("  light down, each light L", [sv(ydl[:, :, i]) for i in range(zl.shape[1])], "generic H_d", sv(ydl @ (c / np.linalg.norm(c))))
    ye, low = X.tensor(E, L, L, -1)
    print("L L e terms", len(low), "lowest", {k: sum(v == k for v in low.values()) for k in sorted(set(low.values()))})
    print("  terms (e, L, L'):", {(a[0], b[0], c[0]): k for (a, b, c), k in low.items()})
    yel = np.einsum("ekl,ea,kb,lc->abc", ye, ze, zl, zl)
    print("  light e, each light L", [sv(yel[:, :, i]) for i in range(zl.shape[1])], "generic H_d", sv(yel @ (c / np.linalg.norm(c))))
    ud, low = X.tensor(U, D, D, -1)
    print("u d d terms", len(low), "lowest", {k: sum(v == k for v in low.values()) for k in sorted(set(low.values()))})
    print("  terms (u, d, d'):", {(a[0], b[0], c[0]): k for (a, b, c), k in low.items()})
    udl = np.einsum("uab,ux,ay,bz->xyz", ud, zu, zd, zd)
    print("  dimension 4 with light fields: u d d %.1e, Q d L %.1e" % (abs(udl).max(), abs(ydl).max()))
    qq, l1 = X.tensor(DB, Q, Q, 1)
    ue, l2 = X.tensor(DB, U, E)
    print("Q Q T:", {(a[0], b[0], t[0]): k for (t, a, b), k in l1.items()})
    print("u e T:", {(a[0], b[0], t[0]): k for (t, a, b), k in l2.items()})
    pinv = np.linalg.pinv(md.T, rcond=1e-13)  # D = - pinv(M^T) J_DB
    uel = np.einsum("tue,ux,ey->txy", ue, zu, ze)
    a = np.einsum("dt,tab->dab", pinv, qq)
    b = np.einsum("dt,txy->dxy", pinv, uel)
    zp = zl
    if X.M.r(X.h):  # the partner of H_u is H_d, not a lepton
        i = L.index(X.M.partner(X.h))
        zp = zl[[j for j in range(len(L)) if j != i]]
        zp = np.insert(zp, i, 0, 0)
    ql = np.einsum("qdl,lb->dqb", yd, zp)
    print("  dimension 4 without H_d: Q d L %.1e" % abs(np.einsum("qdl,da,lb->qab", yd, zd, zp)).max())
    udh = np.einsum("uab,ux,by->axy", ud, zu, zd)
    five, right = np.einsum("dab,dqc->abqc", a, ql), 2 * np.einsum("dxy,dzw->xyzw", b, udh)
    print("  dimension 5 in 1/M*: QQQL %.1e, u u d e %.1e" % (abs(five).max(), abs(right).max()), "= %.1e, %.1e per 2.4e18 GeV" % tuple(abs(t).max() * 2.4e18 / X.star for t in (five, right)))
    w, m, vh = np.linalg.svd(md)
    for i, x in enumerate(m):
        t, tb = vh[i].conj(), w[:, i].conj()
        print("  triplet %.1e GeV: QQ %.0e, u e %.0e, Q L %.0e, u d %.0e" % (x * X.star, *(abs(np.tensordot(p, q, (0, 0))).max() for p, q in ((t, qq), (t, uel), (tb, ql), (tb, udh)))))


def fzero(X, kw=7):
    """W made of the set alone up to degree kw, and the equations of the other neutral fields."""
    M, f, st = X.M, X.f, X.st
    st.set_vevs(X.S0)
    O = Orders(M, X.S0, kw)
    on = set(X.S0)
    alone = []
    for d in range(3, kw + 1):
        for m in O.monomials([], np.zeros(22, int), d):
            full, cc = tuple(X.S0[n][0] for n in m), tuple(X.S0[n][1] for n in m)
            if st.sm_n(full, cc) and (d > 6 or st.ten(*(tuple(t[j] for j in sorted(range(d), key=lambda j: full[j])) for t in (full, cc)))):
                alone.append(tuple(int(n) for n in m))
    eq = {}
    for c in M.of(rt.ONE, 0):
        if c in on:
            continue
        for k in range(2, kw):
            for m in O.monomials([c[0]], -f.mult[c[0]]["high"][c[1]], k):
                full, cc = (c[0], *(X.S0[n][0] for n in m)), (c[1], *(X.S0[n][1] for n in m))
                if st.sm_n(full, cc) and (k > 5 or st.ten(*(tuple(t[j] for j in sorted(range(k + 1), key=lambda j: full[j])) for t in (full, cc)))):
                    eq.setdefault(c, []).append(m)
    rng, rows, single = np.random.default_rng(3), [], []
    for c, ms in eq.items():
        lo = min(len(m) for m in ms)
        e = [np.bincount(m, minlength=len(X.S0)) for m in ms if len(m) <= lo + 1]
        if len(ms) == 1:
            single.append((c, lo))
        r = rng.normal(size=len(e))
        rows.append(sum(a * (b - e[0]) for a, b in zip(r, e, strict=True)))
    rk = int(np.linalg.matrix_rank(np.array(rows, float), 1e-7)) if rows else 0
    print(f"F: terms of W of the set alone up to degree {kw}:", len(alone), {len(m) for m in alone} or "", "| equations", len(rows), "rank", rk, "| with a single term", single, flush=True)


if __name__ == "__main__":
    lv.guard()
    main(*sys.argv[1:])

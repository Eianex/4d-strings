# ruff: noqa: E501, E741
r"""One-loop scalar masses and estimates for the strings of nosusy_e6_engine  (task nosusy-e6).

Same integrals as nosusy_z3_masses (its functions are reused); only the left lattice sum changes: components of planes joined by the words of L*.
`estimate`: S of every scalar multiplet (nosusy_z3_count) and the smallest mean of S over flat directions.
Run: python FILE check V   |  python FILE run V OUT.json    V = five indices separated by commas
"""
import json
import pickle
import sys
import time

import e6_z6i_masses as ms
import nosusy_z3_masses as nm
import numpy as np
from nosusy_e6_engine import GLUE, PHI, RG, SR, Left, Model, combine, states, vec
from nosusy_z3_model import AL, AR, WL, WR, lift

PI = np.pi
TMP = "/tmp/nosusy-e6/"
_RT = {}


def right_full():
    """{(k, a, fermion): [(class j, 13 numbers)]}."""
    if not _RT:
        M = Model("E", np.r_[1, 1, -2, np.zeros(22)] / 3, np.r_[np.zeros(8), 1., np.zeros(16)])
        for k in range(3):
            for a in range(2):
                for f in (False, True):
                    rows = []
                    for cl, cr in GLUE["E"]:
                        if cl == cr:
                            y = M.right(np.array([k, a]), cr, 1., f)
                            rows += [((cr[1] - cr[0]) % 3, z) for z in y[np.abs((y * y).sum(1) - 1) < 1e-6]]
                    _RT[k, a, f] = rows
    return _RT


class M6:
    """The attributes that nosusy_z3_masses needs."""

    def __init__(self, L, V):
        self.L, self.label = L, V
        x = vec(L, V)
        self.V = np.stack([4 * x, 3 * x])
        self.r = np.array([[0, *PHI], [1, 0, 0, 0]])
        self.s = np.array([np.tile(SR, 3), np.zeros(9)])
        self.g = self.V @ self.V.T - RG
        self.sec = [(a, b) for a in range(3) for b in range(2)]

    def massless(self):
        """Same format as Model.massless (both helicities, both orientations)."""
        L, V = self.L, self.label
        s = states(L, V, ("gauge", "tachyon"))
        out = {"roots": s["gauge"], "tachyons": s["tachyon"]}
        x = vec(L, V)
        for name, f in (("fe", True), ("sc", False)):
            A, P, R = [], [], []
            for (k, a, ff), rows in right_full().items():
                if ff != f:
                    continue
                left = {(w, j): combine(L, V, w, 4 * k + 3 * a) for w, j in L.star} if rows else {}
                for j, z in rows:
                    if not f and abs(z[0]) > .1:
                        continue
                    for (_, i), (p, pv) in left.items():
                        if i != j:
                            continue
                        X = 4 * pv - z[:4] @ self.r[0] - z[4:] @ self.s[0] - (k * self.g[0, 0] + a * self.g[1, 0]) / 2
                        Y = 3 * pv - z[0] - (k * self.g[0, 1] + a * self.g[1, 1]) / 2
                        ok = (np.abs(X - np.round(X)) < 1e-5) & (np.abs(Y - np.round(Y)) < 1e-5)
                        if ok.any():
                            P.append(p[ok])
                            A.append(np.tile((k, a), (int(ok.sum()), 1)))
                            R.append(np.tile(z, (int(ok.sum()), 1)))
            out[name] = (np.vstack(A), np.vstack(P), np.vstack(R))
        n = len(s["gauge"]) * 2 + len(out["sc"][0]) - len(out["fe"][0])
        # neutral states: 22 left oscillators with the right massless states of p = 0 kept by the projections, minus the space-time ones: 24 x (vectors) - as in Model
        nb = nf = 0
        for (k, a, ff), rows in right_full().items():
            if k or a:
                continue
            for j, z in rows:
                if j:
                    continue
                X, Y = z[:4] @ self.r[0] + z[4:] @ self.s[0], z[0]
                if abs(X - round(X)) < 1e-6 and abs(Y - round(Y)) < 1e-6:
                    nb, nf = nb + (not ff), nf + ff
        for w, j in L.star:                                             # p = 0 in the sector twisted by h
            p, pv = combine(L, V, w, 3, 0.)
            for i, z in right_full()[0, 1, True]:
                if i == j:
                    X = 4 * pv - z[:4] @ self.r[0] - z[4:] @ self.s[0] - self.g[1, 0] / 2
                    Y = 3 * pv - z[0] - self.g[1, 1] / 2
                    nf += int(((np.abs(X - np.round(X)) < 1e-6) & (np.abs(Y - np.round(Y)) < 1e-6)).sum())
        out["n"], out["neutral"] = n + 24 * (nb - nf), (nb, nf)
        return out


def lam(M, src_l, src_r, tau):
    out, memo, L = 0, {}, M.L

    def left(i, sh, ph):
        """Classes 0, 1, 2 of component i."""
        k = i, tuple(np.round(sh, 6)), tuple(np.round(ph, 6))
        if k not in memo:
            o, n = L.off[i], L.dim[i] // 3
            t = [nm.plane(AL, WL, src_l[..., o + 3 * c:o + 3 * c + 3], tau, sh[3 * c:3 * c + 3], ph[3 * c:3 * c + 3]) for c in range(n)]
            memo[k] = t[0] if n == 1 else [sum(t[0][x] * t[1][(x + g) % 3] * t[2][(x + 2 * g) % 3] for x in range(3)) for g in range(3)]
        return memo[k]
    words = [[cr for cl, cr in M_GLUE if (cr[1] - cr[0]) % 3 == j] for j in range(3)]
    for a in M.sec:
        for b in M.sec:
            sa, sb = np.array(a) @ M.V, np.array(b) @ M.V
            ra, rb, pa, pb = np.array(a) @ M.r, np.array(b) @ M.r, np.array(a) @ M.s, np.array(b) @ M.s
            phase = np.exp(-1j * PI * (np.array(b) @ M.g @ np.array(a)))
            f = 0
            for half, sign, w in ((0, 1, .5), (0, -1, -.5), (.5, 1, -.5), (.5, -1, -.5)):
                f = f + w * np.prod([nm.th(half, sign, src_r[..., j], tau, ra[j], rb[j]) for j in range(4)], axis=0)
            R = [nm.plane(AR, WR, src_r[..., 4 + 3 * i:7 + 3 * i], tau, pa[3 * i:3 * i + 3], pb[3 * i:3 * i + 3]) for i in range(3)]
            T = [left(i, sa[L.off[i]:L.off[i + 1]], sb[L.off[i]:L.off[i + 1]]) for i in range(len(L.types))]
            rt = [np.conj(f * sum(R[0][c[0]] * R[1][c[1]] * R[2][c[2]] for c in words[j])).mean(-1) for j in range(3)]
            t = 0
            for w, j in L.star:
                t = t + np.prod([T[i][g] for i, g in enumerate(w)], axis=0) * rt[j]
            out = out + phase * t
    return out / len(M.sec)


M_GLUE = [(cl, cr) for cl, cr in GLUE["E"] if cl == cr]
nm.lam = lam


def fields(M):
    st = M.massless()
    a, q, R = st["sc"]
    roots = st["roots"]
    pos = roots[roots @ np.random.default_rng(8).normal(size=q.shape[1]) > 0]
    k = (R[:, 1:4].sum(1) > 0) & ~(q @ pos.T < -1e-4).any(1)
    x = np.c_[a, np.round(q, 4)][k] + 0.
    _, i, n = np.unique(x, axis=0, return_index=True, return_counts=True)
    return [(a[k][t], q[k][t], R[k][t], int(m), nm.weights(q[k][t], roots)) for t, m in zip(i, n, strict=True)], st


def fi(st):
    """T with pole part of the mass = q.T."""
    sg, sa = st["fe"][2][:, 1:4].sum(1) / 3, st["sc"][2][:, 1:4].sum(1) / 3
    return sa @ st["sc"][1] - sg @ st["fe"][1]


def run(M, name, verbose=True, keep=None):
    """keep: indices of the fields to integrate (all by default)."""
    fl, st = fields(M)
    if keep is not None:
        fl = [fl[i] for i in keep]
    q, w = np.array([x[1] for x in fl]), np.array([lift(x[2]) for x in fl])
    print(name, "roots", len(st["roots"]), "scalars", len(st["sc"][0]), "fermions", len(st["fe"][0]), "N_b - N_f", st["n"], "fields", len(fl), flush=True)
    kept = f"{TMP}G_{name}.pkl"
    try:
        with open(kept, "rb") as f:
            done = pickle.load(f)
    except FileNotFoundError:
        done = {}
    f, nd, T = nm.func(M, q, w), ms.nodes(), fi(st)
    for i, (x, y, _) in enumerate(nd):
        if i in done:
            continue
        t, tau = time.time(), complex(x, y)
        g = ms.zint(lambda z, tau=tau: f(z, tau), tau)
        vac = (lam(M, np.zeros((1, q.shape[1])), np.zeros((1, 1, 13)), tau) * nm.etas(tau))[0].real * tau.imag
        done[i] = g, vac
        with open(kept, "wb") as h:
            pickle.dump(done, h)
        if verbose:
            print(i, round(x, 3), round(y, 3), "Z", round(vac, 3), round(time.time() - t), "s", flush=True)
    v = np.array([done[i][0] for i in range(len(nd))])
    tot, err = ms.integrate(v, nd)[0] * nm.FAC, ms.spread(v, nd) * abs(nm.FAC)
    return [{"sector": [int(s) for s in x[0]], "dim": x[4], "copies": x[3], "q": x[1].round(6).tolist(), "smooth": float(tot[k]), "error": float(err[k]), "pole": float(x[1] @ T)} for k, x in enumerate(fl)]


if __name__ == "__main__":
    M = M6(Left("E6E6E6A2A2"), tuple(int(x) for x in sys.argv[2].split(",")))
    if sys.argv[1] == "check":
        fl, st = fields(M)
        print("N_b - N_f", st["n"], "neutral", st["neutral"], "fields", len(fl))
        o, w0 = np.zeros((1, 33)), np.zeros((1, 1, 13))

        def Z(t):
            return (lam(M, o, w0, t) * nm.etas(t))[0]
        t = .13 + 1.07j
        print("Z", [complex(np.round(Z(x), 6)) for x in (t, t + 1, -1 / t)])
        # massless level: Z / tau_2 -> N_b - N_f for large tau_2, averaged over tau_1
        v = np.mean([(lam(M, o, w0, complex(x, 4.)) * nm.etas(complex(x, 4.)))[0] * 4. for x in np.arange(32) / 32])
        print("level zero from theta functions", np.round(v, 3))
        f = nm.func(M, np.array([x[1] for x in fl[:4]]), np.array([lift(x[2]) for x in fl[:4]]))
        z = np.array([.21 + .17j])
        for x in (f(z, t), f(z + 1, t), f(z + t, t), f(-z, t), f(z, t + 1), f(-z / t, -1 / t) / abs(t)**4):
            print(np.round(x[0], 5))
    else:
        name = sys.argv[2].replace(",", "_")
        rows = run(M, name)
        with open(sys.argv[3], "w") as h:
            json.dump({"V": sys.argv[2], "rows": rows}, h)
        for r in rows:
            print(r["sector"], "dim", r["dim"], "x", r["copies"], "smooth", round(r["smooth"], 2), "+-", round(r["error"], 2), "pole", round(r["pole"], 2), "total", round(r["smooth"] + r["pole"], 2))

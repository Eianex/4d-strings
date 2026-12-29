# ruff: noqa: E501, E741
r"""a 17: independent check of the quark fit of astra (R2437 to R2439) and of what the nine pending signs change  (task flavor-forces, step 1)

signs: a sign is removable if a change of phases of the fields undoes it; the number of physical ones = terms - rank of the table (terms x multiplets), over integers and over F2.
check: from the neutral values alone: residue, ranks, light Higgs pair, couplings, mixing, J, and the masses of the other pairs of quarks and doublets.
turn: the coefficients of the mass terms chosen by a seed go from +1 to -1 along the circle exp(i theta); the nine asked numbers are kept at every step (least-norm Newton).
Run: python flavor_forces_a17.py signs | check POINTS.json | turn POINTS.json POINT OUT.json seed ...
"""
import json
import sys

import numpy as np
from flavor_forces_fit import Poly, ckm
from relations13_a17 import FULL, MASS, MATTER, SHAPE, W, block
from relations13_vacuum import CO, CUT, NAMES, G, N, force_and_d, unpack

UP, DOWN, PLUS, MINUS = ["uU", "u2", "u0"], ["da", "db", "d1"], ["P", "Ha", "Hb", "H2"], ["L0", "L2"]
GOAL = (.77, .77 * .003, .77 * .012, .77 * .012 * .019, .77 * .012 * .019 * .05)


def dim(k):
    return 3 * int(np.prod([int(r[0]) for r in {**SHAPE, **MATTER}[k]], dtype=int))


def offsets(names):
    o, n = {}, 0
    for k in names:
        o[k] = n
        n += dim(k)
    return o, n


def physical_signs():
    T = W + MASS
    f = sorted({k for t in T for k in t.split()})
    M = np.array([[t.split().count(k) for k in f] for t in T])
    A, r = M % 2, 0
    for c in range(A.shape[1]):
        p = np.flatnonzero(A[r:, c])
        if len(p):
            A[[r, r + p[0]]] = A[[r + p[0], r]]
            for i in range(len(A)):
                if i != r and A[i, c]:
                    A[i] ^= A[r]
            r += 1
        if r == len(A):
            break
    return {"terms": len(T), "fields": len(f), "rank": int(np.linalg.matrix_rank(M)), "rank F2": r, "terms of W": len(W), "rank of W": int(np.linalg.matrix_rank(M[:len(W)]))}


class Fit17:
    """Unknowns v, hu, hd, U (9 x 3), D (9 x 3), A (3 x 3); co = coefficients of all terms (complex)."""

    def __init__(self, co, up=GOAL[:2], down=GOAL[2:], V=None, size=1.):
        self.co, self.size = co, size
        self.b, n = {}, 0
        for k, d in (("v", N), ("hu", 18), ("hd", 21), ("U", 27), ("D", 27), ("A", 9)):
            self.b[k] = n
            n += d
        self.n = n
        self.at = {k: self.b["v"] + CUT[i] for i, k in enumerate(NAMES)}
        P = self.P = Poly(n)
        F = P.new(N)
        for t in W:
            f, T = FULL[t]
            for ix in zip(*np.nonzero(T), strict=True):
                for i in range(len(f)):
                    P.add(F[CUT[NAMES.index(f[i])] + ix[i]], co[t] * T[ix], *[self.at[f[j]] + ix[j] for j in range(len(f)) if j != i])
        self.pair(MINUS, PLUS, right="hu")
        self.pair(MINUS, PLUS, left="hd")
        self.pair(["ubar"], UP, right="U", cols=3)
        self.pair(["dbar"], DOWN, right="D", cols=3)
        V = ckm(.225, .044, .0037, 1.2) if V is None else V
        for sp, h, hs, fr, y, turn in ((UP, "hu", PLUS, "U", (*up, 0), np.eye(3)), (DOWN, "hd", MINUS, "D", down, V)):
            E = P.new(9).reshape(3, 3)
            o, _ = offsets(sp)
            q, _ = offsets(hs)
            for t in MASS:
                f, T = FULL[t]
                if "Q" not in f or not any(k in sp for k in f):
                    continue
                a, i, j = f.index("Q"), next(z for z, k in enumerate(f) if k in sp), next(z for z, k in enumerate(f) if k in hs)
                r = [z for z in range(len(f)) if z not in (a, i, j)]
                for ix in zip(*np.nonzero(T), strict=True):
                    for k in range(3):
                        P.add(E[ix[a], k], co[t] * T[ix], self.b[fr] + 3 * (o[f[i]] + ix[i]) + k, self.b[h] + q[f[j]] + ix[j], *[self.at[f[z]] + ix[z] for z in r])
            for i in range(3):
                for j in range(3):
                    for k in range(3):
                        P.add(E[i, k], -turn[j, k] * y[k], self.b["A"] + 3 * i + j)
        P.done()

    def pair(self, rows, cols_, right=None, left=None, cols=1):
        P = self.P
        o, n = offsets(rows)
        q, m = offsets(cols_)
        E = P.new((n if right else m) * cols).reshape(-1, cols)
        for t in MASS:
            f, T = FULL[t]
            i, j = next((z for z, k in enumerate(f) if k in rows), None), next((z for z, k in enumerate(f) if k in cols_), None)
            if i is None or j is None or "Q" in f:
                continue
            r = [z for z in range(len(f)) if z not in (i, j)]
            for ix in zip(*np.nonzero(T), strict=True):
                V = [self.at[f[z]] + ix[z] for z in r]
                a, b = o[f[i]] + ix[i], q[f[j]] + ix[j]
                for k in range(cols):
                    if right:
                        P.add(E[a, k], self.co[t] * T[ix], self.b[right] + cols * b + k, *V)
                    else:
                        P.add(E[b, k], self.co[t] * T[ix], self.b[left] + a, *V)

    def __call__(self, z):
        p, J = self.P(z)
        v = z[:N]
        d = np.einsum("aij,j->ai", G, v)
        f = [p.real, p.imag, (v.conj() @ d.T).real, [np.vdot(v, v).real - self.size]]
        top = np.zeros((len(G) + 1, 2 * self.n))
        top[:-1, :N], top[:-1, self.n:self.n + N] = 2 * d.real, 2 * d.imag
        top[-1, :N], top[-1, self.n:self.n + N] = 2 * v.real, 2 * v.imag
        Js = [np.hstack([J.real, -J.imag]), np.hstack([J.imag, J.real]), top]
        for k, (r, c) in {"hu": (18, 1), "hd": (21, 1), "U": (9, 3), "D": (9, 3), "A": (3, 3)}.items():
            s = self.b[k]
            X = z[s:s + r * c].reshape(r, c)
            H = X.conj().T @ X - np.eye(c)
            for a in range(c):
                for b in range(a, c):
                    dr, di = np.zeros(self.n, complex), np.zeros(self.n, complex)
                    ia, ib = s + c * np.arange(r) + a, s + c * np.arange(r) + b
                    dr[ia] += X[:, b]
                    dr[ib] += X[:, a].conj()
                    di[ia] += -1j * X[:, b]
                    di[ib] += 1j * X[:, a].conj()
                    row = np.r_[dr, di]
                    f.append([H[a, b].real])
                    Js.append(row.real[None])
                    if a != b:
                        f.append([H[a, b].imag])
                        Js.append(row.imag[None])
        return np.concatenate(f), np.vstack(Js)


def kernel(M, n):
    s, vh = np.linalg.svd(M)[1:]
    return vh[len(vh) - n:].conj().T, s


def begin(F, v, hu, hd):
    """All the unknowns from the neutral values and the two Higgs directions."""
    x, co = unpack(v), F.co
    U, D = kernel(block(x, co, ["ubar"], UP), 3)[0], kernel(block(x, co, ["dbar"], DOWN), 3)[0]
    yu, yd = yukawas(x, co, hu, hd)
    a, _, c = np.linalg.svd(yu @ U)
    b, _, e = np.linalg.svd(yd @ D)
    V = a.conj().T @ b
    W_ = ckm(.225, .044, .0037, 1.2)
    # phases: V = p W q
    q = np.exp(1j * np.angle(V[0] / W_[0]))
    p = np.exp(1j * np.angle((V / q)[:, 0] / W_[:, 0]))
    D, U, A = D @ e.conj().T / q, U @ c.conj().T * p, a * p
    return np.r_[v, hu, hd, U.ravel(), D.ravel(), A.ravel()]


def yukawas(x, co, hu, hd):
    out = []
    for sp, hs, h in ((UP, PLUS, hu), (DOWN, MINUS, hd)):
        o, n = offsets(sp)
        q, _ = offsets(hs)
        Y = np.zeros((3, n), complex)
        for t in MASS:
            f, T = FULL[t]
            if "Q" not in f or not any(k in sp for k in f):
                continue
            keep = [f.index("Q"), next(z for z, k in enumerate(f) if k in sp)]
            for z in reversed(range(len(f))):
                if z not in keep:
                    T = np.tensordot(T, h[q[f[z]]:q[f[z]] + dim(f[z])] if f[z] in hs else x[f[z]].ravel(), (z, 0))
            Y[:, o[f[keep[1]]]:o[f[keep[1]]] + dim(f[keep[1]])] += co[t] * (T if keep[0] < keep[1] else T.T)
        out.append(Y)
    return out


def check(v, hu, hd, co=CO):
    """All from v; the Higgs directions are only compared with the null spaces found here."""
    x = unpack(v)
    U, su = kernel(block(x, co, ["ubar"], UP), 3)
    D, sd = kernel(block(x, co, ["dbar"], DOWN), 3)
    MH = block(x, co, MINUS, PLUS)
    H, sh = kernel(MH, 1)
    L, _ = kernel(MH.T, 4)
    yu, yd = yukawas(x, co, H[:, 0], hd)
    a, up, _ = np.linalg.svd(yu @ U)
    b, down, _ = np.linalg.svd(yd @ D)
    V = a.conj().T @ b
    T = np.array([yukawas(x, co, H[:, 0], L[:, i])[1] @ D for i in range(4)])
    sing = np.linalg.svd(T.reshape(4, 9), compute_uv=False)
    return {"F, D": force_and_d(v), "size of v": float(np.linalg.norm(v)), "massive u, d, H": [int((s > 1e-9).sum()) for s in (su, sd, sh)], "lightest massive u, d, H": [float(s[s > 1e-9].min()) for s in (su, sd, sh)],
            "masses u": su.tolist(), "masses d": sd.tolist(), "masses H": sh.tolist(), "hu in the null space": float(abs(np.vdot(H[:, 0], hu))), "hd in the null space": float(np.linalg.norm(L.conj().T @ hd)),
            "up": up.tolist(), "down": down.tolist(), "V": abs(V).tolist(), "J": float((V[2, 1] * V[1, 0] * (V[2, 0] * V[1, 1]).conj()).imag), "down couplings of the four doublets": sing.tolist()}


def newton(F, z, steps=20, tol=1e-12, limit=.5):
    z0 = z
    for _ in range(steps):
        f, J = F(z)
        e = np.abs(f).max()
        if e < tol:
            return z, e
        d = -np.linalg.lstsq(J, f, rcond=1e-9)[0]
        z = z + d[:F.n] + 1j * d[F.n:]
        if np.linalg.norm(z - z0) > limit:
            return z, np.inf
    return z, float(np.abs(F(z)[0]).max())


def turn(z, flips, say=print, dt=.05):
    t = 0.
    while t < 1 - 1e-12:
        s = min(1., t + dt)
        co = {k: c * (np.exp(1j * np.pi * s) if k in flips else 1) for k, c in CO.items()}
        n, r = newton(Fit17(co), z)
        if r < 1e-11:
            z, t, dt = n, s, min(1.6 * dt, .2)
        else:
            dt /= 3
            if dt < 1e-3:
                break
        say(round(t, 4), f"{r:.0e}", flush=True)
    return z, t


def get(p):
    return [np.array(p[k][0]) + 1j * np.array(p[k][1]) for k in ("v", "hu", "hd")]


if __name__ == "__main__":
    if sys.argv[1] == "signs":
        print(physical_signs())
    if sys.argv[1] == "check":
        for k, p in json.load(open(sys.argv[2])).items():
            print(k)
            for a, b in check(*get(p)).items():
                print("   ", a, np.array2string(np.array(b), precision=6, max_line_width=180))
    if sys.argv[1] == "turn":
        out = {}
        p = get(json.load(open(sys.argv[2]))[sys.argv[3]])
        z0 = begin(Fit17(CO), *p)
        print("start residue", np.abs(Fit17(CO)(z0)[0]).max())
        for s in sys.argv[5:]:
            pick = np.random.default_rng(int(s)).choice([1, -1], len(MASS))
            fl = [k for k, x in zip(MASS, pick, strict=True) if x < 0]
            z, t = turn(z0, fl, say=lambda *a, **k: None)
            co = {k: c * (-1 if k in fl else 1) for k, c in CO.items()}
            if t > 1 - 1e-9:
                o = check(z[:N], z[N:N + 18], z[N + 18:N + 39], co)
                out[s] = {"flipped": fl, **o, "v": [z[:N].real.tolist(), z[:N].imag.tolist()], "hu": [z[N:N + 18].real.tolist(), z[N:N + 18].imag.tolist()], "hd": [z[N + 18:N + 39].real.tolist(), z[N + 18:N + 39].imag.tolist()]}
                print(s, "reached", o["F, D"], o["massive u, d, H"], o["lightest massive u, d, H"], np.round(o["up"], 7), np.round(o["down"], 9), "J", o["J"], "down of the four", np.round(o["down couplings of the four doublets"], 5), flush=True)
            else:
                out[s] = {"flipped": fl, "stopped at": t}
                print(s, "stopped at", t, flush=True)
            json.dump(out, open(sys.argv[4], "w"))

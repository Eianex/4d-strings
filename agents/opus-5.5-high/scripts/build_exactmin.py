# ruff: noqa: E501, E731, E741, N803, N806
"""build-exactmin: exact moduli of the strings of one operation of order twelve, turn (1,7,4)/12, and the whole one-loop energy on them (report build-exactmin.md)

Needs build_stopfall.py and what it needs
list NAME...  : triangles (three roots of box 0, plane 3, sum zero), greatest number of perpendicular ones, the same neutral for our forces and for the lock; planes 1 and 2: is there a sum of fields with charge zero
    NAME = T70:0 | N8 | Tall (the 115) | N8,N34 ...
rank NAME...  : number of exact moduli of each plane (greatest orbit of the force that stays, acting on the fields of that plane): all, neutral for our forces, neutral for the lock too
coef NAME IDS FILE : the 36 functions of tau that multiply the lattice sums of the modulus (left SU(3) plane of the three fields IDS, plane 3); saved in FILE
every FOLDER NAME... : coef for one triangle of each kind; strings with equal functions share a file fnN.npz
point FILE ETA ANGLE [STEP GRID CUT] : energy, slope and mass^2 of the modulus there
whole NAME...  : energy of the whole string at the origin
light FILE ETA:ANGLE... : change of massless bosons minus fermions
left NAME IDS : scalars that stay without mass along the modulus
corners FILE... : symmetry of the compact space and energy at its corners
falls NAME IDS : steepest neutral group at the origin and with the fields that stay
flat NAMES FILE : mean mass^2 of the exact moduli of planes 1 and 2 (exact masses read from FILE)
map FILE...   : the energy over the disc, point = (t = 4 sinh^2 eta, angle 0 to 60 degrees); tachyon where a state of box 3 has v^2 < 1/2
"""
import ast
import contextlib
import io
import itertools
import sys

import build_stopfall as F
import numpy as np
from scipy.optimize import linprog

PI = np.pi


def ours(s):
    """colour roots, weak root, hypercharge, roots of the lock"""
    a, b, x, c = s.sel
    y = x - (x @ a) * (2 * a + b) / 3 - (x @ b) * (a + 2 * b) / 3 - (x @ c) * c / 2
    return {"colour": np.array([a, b]), "weak": c[None], "Y": y[None], "lock": np.vstack([r for _, r, w in s.G if w == 2] or [np.zeros((1, len(a)))])}


def triangles(Q, n=12):
    v = [int(i) for i in np.flatnonzero((Q.sec[:, 0] == 0) & (Q.r[:, 8] == n))]
    at = {tuple(Q.w[i].tolist()): i for i in v}
    return [(i, j, at[k]) for i in v for j in v if i < j and (k := tuple((-Q.w[i] - Q.w[j]).tolist())) in at and at[k] > j]


def most(Q, L):
    """greatest set of mutually perpendicular triangles"""
    best = []
    P = [Q.p[list(t)] for t in L]
    ok = np.array([[np.abs(a @ b.T).max() < 1e-6 for b in P] for a in P]) if L else np.zeros((0, 0))

    def go(now, rest):
        nonlocal best
        if len(now) > len(best):
            best = list(now)
        if len(now) + len(rest) <= len(best) or len(best) == 4:
            return
        for q, i in enumerate(rest):
            go([*now, i], [j for j in rest[q + 1:] if ok[i, j]])
    go([], list(range(len(L)))[:400])
    return [L[i] for i in best]


def zero(P):
    """is there a sum of these charges, sizes >= 0, that vanishes"""
    if not len(P):
        return False
    r = linprog(np.zeros(len(P)), A_eq=np.r_[P.T, np.ones((1, len(P)))], b_eq=np.r_[np.zeros(P.shape[1]), 1.], bounds=[(0, None)] * len(P))
    return r.status == 0


def names(arg):
    if arg == "Tall":
        return ["T" + x.split(" |")[0] for x in open("local/onetest/twelve_strings.txt") if x[0] != "#"]
    return arg.split(",")


def list_(*args):
    memo = {}
    for name in itertools.chain(*map(names, args)):
        with contextlib.redirect_stdout(io.StringIO()):
            s, Q, n = F.load(name)
        O = ours(s)
        L = triangles(Q)
        free = {k: [t for t in L if np.abs(Q.p[list(t)] @ v.T).max() < 1e-6] for k, v in O.items()}
        sm = [t for t in L if all(t in free[k] for k in ("colour", "weak", "Y"))]
        good = [t for t in sm if t in free["lock"]]
        key = tuple(np.round(72 * s.v).astype(int))
        if key not in memo:
            pl = [Q.p[(Q.sec[:, 0] == 0) & (Q.r[:, 6 + i] == n)] for i in range(3)]
            memo[key] = len(most(Q, L)), [(len(p), zero(p)) for p in pl[:2]]
        m3, pl = memo[key]
        print(name, "| triangles", len(L), "perpendicular", m3, "| neutral for colour, weak, Y", len(sm), "perpendicular", len(most(Q, sm)), "| lock too", len(good), "perpendicular", len(most(Q, good)), "| planes 1, 2: fields, sum zero", pl, end=" ")
        kinds = {}
        for t in good or sm:
            hit = tuple(f"{a}@{w}" for a, r, w in s.raw if np.abs(Q.p[list(t)] @ r.T).max() > 1e-6) if hasattr(s, "raw") else tuple(f"{a}@{w}" for a, r, w in s.G if np.abs(Q.p[list(t)] @ r.T).max() > 1e-6)
            k = hit, round(F.rule(Q, t, np.ones(3)), 4)
            kinds.setdefault(k, t)
        print("|", "; ".join(f"{t} breaks {h or 'only U(1)'} mean mass^2 by the rule {m}" for (h, m), t in kinds.items()), flush=True)


def basis(R):
    """simple roots of the root system R and a cocycle of signs"""
    h = np.random.default_rng(1).normal(size=R.shape[1])
    P = R[R @ h > 0]
    key = {tuple(np.round(36 * p).astype(int)) for p in P}
    S = np.array([p for p in P if not any(tuple(np.round(36 * (p - q)).astype(int)) in key for q in P)])
    G = np.round(S @ S.T).astype(int)
    B = np.tril(G, -1) + np.eye(len(S), dtype=int)
    inv = np.linalg.pinv(S)
    return lambda a, b: (-1) ** int(np.round(a @ inv).astype(int) @ B @ np.round(b @ inv).astype(int))


def rank(*args):
    from build_noswap import T
    memo = {}
    for name in itertools.chain(*map(names, args)):
        with contextlib.redirect_stdout(io.StringIO()):
            s, Q, n = F.load(name)
        O = ours(s)
        us = np.vstack([O[k] for k in ("colour", "weak", "Y")])
        R = np.vstack(T.ROOT)
        sg = memo.setdefault("sign", basis(R))
        out = []
        for keep in (np.zeros((1, 33)), us, np.vstack([us, O["lock"]])):
            g0 = s.roots[np.abs(s.roots @ keep.T).max(1) < 1e-6]
            u, d, H = np.linalg.svd(np.vstack([R, keep]), full_matrices=False)
            H = H[d > 1e-6]
            row = []
            for i in range(3):
                P = Q.p[(Q.sec[:, 0] == 0) & (Q.r[:, 6 + i] == n)]
                P = P[np.abs(P @ keep.T).max(1) < 1e-6]
                if not len(P):
                    row.append(0)
                    continue
                at = {tuple(np.round(36 * p).astype(int)): j for j, p in enumerate(P)}
                x = np.random.default_rng(2).normal(size=len(P))
                M = np.zeros((len(g0) + len(H), len(P)))
                for a, r in enumerate(g0):
                    for j, p in enumerate(P):
                        k = at.get(tuple(np.round(36 * (r + p)).astype(int)))
                        if k is not None:
                            M[a, k] += sg(r, p) * x[j]
                M[len(g0):] = H @ P.T * x
                row.append(len(P) - int(np.linalg.matrix_rank(M, tol=1e-8)))
            out.append(tuple(row))
        print(name, "| moduli of planes 1, 2, 3: all", out[0], "neutral for colour, weak, Y", out[1], "and the lock", out[2], flush=True)


# ---------------------------------------------------------------- the energy on the disc
A1, A2 = np.array([np.sqrt(2), 0]), np.array([-1 / np.sqrt(2), np.sqrt(1.5)])
F1 = (2 * A1 + A2) / 3
NN = np.array([(i, j) for i in range(-24, 25) for j in range(-24, 25)])
L2 = NN @ np.array([A1, A2])
HALF = [np.zeros(2), A1 / np.sqrt(2), A2 / np.sqrt(2), (A1 + A2) / np.sqrt(2)]


def cu(j):
    return L2 + j * F1


def cv(g, d):
    return np.sqrt(2) * L2 + HALF[d] + g * np.sqrt(2) * F1


def points(nx=10, ny=12, NX=16, NY=16, Y=5.):
    """the whole fundamental domain, weights for d^2 tau / tau2^2 up to Y; last points: three rows at Y - 1, Y - 1/2, Y for the tail"""
    gx, wx = np.polynomial.legendre.leggauss(nx)
    gy, wy = np.polynomial.legendre.leggauss(ny)
    t, w = [], []
    for x, a in zip(gx / 2, wx / 2, strict=True):
        lo = np.sqrt(1 - x * x)
        for y, b in zip(lo + (gy + 1) / 2 * (1.2 - lo), wy / 2 * (1.2 - lo), strict=True):
            t.append(x + 1j * y)
            w.append(a * b / y**2)
    gu, wu = np.polynomial.legendre.leggauss(NY)
    for u, b in zip(1 / Y + (gu + 1) / 2 * (1 / 1.2 - 1 / Y), wu / 2 * (1 / 1.2 - 1 / Y), strict=True):
        for i in range(NX):
            t.append((i + .5) / NX - .5 + 1j / u)
            w.append(b / NX)
    for y in (Y - 1, Y - .5, Y):
        t += [(i + .5) / NX - .5 + 1j * y for i in range(NX)]
        w += [0.] * NX
    return np.array(t), np.array(w)


_right = {}


def right(S, tau):
    """right movers and the pieces that no string changes: {(a, k): (g?, d) arrays}"""
    from build_exact73 import L20
    if _right:
        return _right
    rt = L20.Theta(-tau.conj(), 0 * tau)
    D = np.array([z for z in itertools.product(range(-4, 5), repeat=4) if sum(z) % 2 == 0 and sum(q * q for q in z) <= 22], float)
    dc = np.array([[0, 0, 0, 0], [1, 0, 0, 0], [.5, .5, .5, .5], [.5, .5, .5, -.5]])
    sh4 = np.array([.5, .25, .25, 0])
    th = [sum(np.exp(1j * PI * tau * q) for q in (cu(j)**2).sum(1) if q < 16) for j in range(3)]
    den = tau.imag * L20.eta(tau)**24 * L20.eta(tau).conj()**12
    for a in range(0, 12, 3):
        aa = a if a <= 6 else a - 12
        for k in range(0, 12, 3):
            ph = np.exp(2j * PI * (k // 3) * (aa // 3) * (sh4 @ sh4) / 2) / 12 / den
            so = S.so8(rt, aa * S.v, -k * S.v, np.zeros(4))
            for d in range(4):
                P = D + dc[d] + aa // 3 * sh4
                n = (P**2).sum(1)
                P, n = P[n < 15], n[n < 15]
                _right[a, k, d] = ph * so * sum(np.exp(-1j * PI * tau.conj() * q) * np.exp(-2j * PI * (k // 3) * (p @ sh4)) for p, q in zip(P, n, strict=True))
    _right["th"] = th
    return _right


def coefs(s, Q, ids, tau):
    import build_exact73 as E
    import build_onetest12 as T12
    L20 = E.L20
    T12.string = lambda *_: s
    S = E.Loop(s)
    al = Q.p[ids] @ S.FL
    assert np.abs(al.sum(0)).max() < 1e-9 and np.abs(al @ S.V * 3 - np.round(al @ S.V * 3)).max() < 1e-6
    be_, R = (al[0] - al[1]) / 3, right(S, tau)
    lt, O, X, memo = L20.Theta(tau, 0 * tau), np.zeros(22), np.zeros((3, 3, 4, len(tau)), complex), {}

    def e8(o, aa, be):
        key = o, aa, tuple(np.round(be[o:o + 8] * 1e6))
        if key not in memo:
            memo[key] = S.e8(lt, aa * S.V[o:o + 8], be[o:o + 8], O[:8])
        return memo[key]
    for a in range(0, 12, 3):
        aa = a if a <= 6 else a - 12
        for k in range(0, 12, 3):
            w = np.exp(2j * PI * k * aa * (S.r2 - s.V2 - S.x @ S.x) / 2)
            lef = [[e8(0, aa, k * S.V + l * be_) * e8(8, aa, k * S.V + l * be_) * S.e6(lt, g, aa * S.V[16:], (k * S.V + l * be_)[16:], O[16:]) for g in range(3)] for l in range(3)]
            for g in range(3):
                for j in range(3):
                    lj = w * sum(lef[l][g] * np.exp(-2j * PI * l * j * 2 / 3) for l in range(3)) / 3 / R["th"][j]
                    for d in range(4):
                        X[j, g, d] += lj * R[a, k, d]
    return X


def coef(name, ids, file):
    s, Q, _ = F.load(name)
    tau, wt = points()
    X = coefs(s, Q, [int(i) for i in ids.split(",")], tau)
    np.savez(file, X=X, tau=tau, wt=wt, name=name, ids=[int(i) for i in ids.split(",")])
    print(name, ids, "saved; three halves of plane 3 alike:", f"{max(np.abs(X[:, :, 1] - X[:, :, d]).max() / np.abs(X[:, :, 1]).max() for d in (2, 3)):.1e}", flush=True)


def every(where, *args):
    """one file for each different energy function among the neutral triangles of the strings (equal coefficients = same function)"""
    tau, wt = points()
    seen, V0 = {}, set()
    for name in itertools.chain(*map(names, args)):
        with contextlib.redirect_stdout(io.StringIO()):
            s, Q, n = F.load(name)
        O = ours(s)
        key = (*np.round(72 * s.v).astype(int), *np.round(72 * s.sel).astype(int).ravel())
        if key in V0:
            continue
        V0.add(key)
        sm = [t for t in triangles(Q) if all(np.abs(Q.p[list(t)] @ O[k].T).max() < 1e-6 for k in ("colour", "weak", "Y"))]
        kinds = {}
        for t in sm:
            hit = tuple(f"{a}@{w}" for a, r, w in s.raw if np.abs(Q.p[list(t)] @ r.T).max() > 1e-6)
            lk = bool(np.abs(Q.p[list(t)] @ O["lock"].T).max() > 1e-6)
            kinds.setdefault((hit, lk, round(F.rule(Q, t, np.ones(3)), 4)), t)
        for (hit, lk, m), t in kinds.items():
            X = coefs(s, Q, list(t), tau)
            h = tuple(np.round([X[:, :, 1, i].real.sum() for i in (0, 3, 40)], 4)) + tuple(np.round(np.abs(X[:, :, 0, 3]).ravel(), 3))
            if h not in seen:
                seen[h] = len(seen)
                np.savez(f"{where}/fn{seen[h]}.npz", X=X, tau=tau, wt=wt, name=name, ids=list(t))
            print(name, t, "function", seen[h], "breaks", hit or "only U(1)", "| touches the lock" if lk else "| lock untouched", "| rule", m, flush=True)


def sums(tau, e, ang, cut=13.):
    """lattice sums of the 36 classes at the point (eta, angle)"""
    c, h, ph = np.cosh(e), np.sinh(e), np.exp(1j * ang)
    m, out = cut * np.exp(2 * e), np.zeros((3, 3, 4, len(tau)), complex)
    z = lambda a: a[:, 0] + 1j * a[:, 1]
    for j in range(3):
        u = z(cu(j))
        u = u[abs(u)**2 < m]
        for g in range(3):
            for d in range(4):
                v = z(cv(g, d))
                v = v[abs(v)**2 < m]
                l = abs(c * u[:, None] + h * ph * v[None])**2
                r = abs(c * v[None] + h * ph.conjugate() * u[:, None])**2
                k = l + r < cut
                q = np.round(np.c_[l[k], r[k]], 9)
                q, n = np.unique(q, axis=0, return_counts=True)
                for o in range(0, len(q), 400):
                    b = q[o:o + 400]
                    out[j, g, d] += n[o:o + 400] @ np.exp(1j * PI * (np.multiply.outer(b[:, 0], tau) - np.multiply.outer(b[:, 1], tau.conj())))
    return out


def energy(wt, X, B, Y=5., NX=16):
    """energy of the sectors of t^3 minus the origin in M_s^4 (integral up to Y and tail), and growth of the last rows (> 1: tachyon)"""
    Z = (X * B).sum((0, 1, 2))
    a, b, c = Z[-3 * NX:].reshape(3, NX).mean(1).real
    q = (c - b) / (b - a) if abs(b - a) > 1e-9 else 0.                       # rows = A + B q^n
    y = np.linspace(Y, 200, 20001)
    if 0 < q < 1:
        A = (a * c - b * b) / (a + c - 2 * b)
        tail = np.trapezoid((A + (c - A) * q ** ((y - Y) / .5)) / y**2, y)
    else:
        tail = np.trapezoid(np.full(len(y), c) / y**2, y)
    return -((Z * wt).sum().real + tail) / (32 * PI**4), q


def rests(name, ids):
    """box 3: {(j, g): squares R^2 <= 2 of the left part without the plane}"""
    from build_noswap import T
    s, Q, _ = F.load(name)
    pl = Q.p[[int(i) for i in ids]]
    be_, on = (pl[0] - pl[1]) / 3, pl
    out = {}
    B = T.B
    bl = [[B.short(t, 0, 3 * s.v[o:p]) for t, o, p in zip(T.TYPES[:2], (0, 12), (12, 24), strict=True)], [B.short("E6", g, 3 * s.v[24:33]) for g in range(3)]]
    u, d, v = np.linalg.svd(on, full_matrices=False)
    pr = v[d > 1e-6]
    off = [0, 12, 24, 33]
    for g in range(3):
        tab = None
        for i, x in enumerate([bl[0][0], bl[0][1], bl[1][g]]):
            o = slice(off[i], off[i + 1])
            j = x @ be_[o]
            R = (x * x).sum(1) - ((x @ pr[:, o].T)**2).sum(1)
            it = np.unique(np.round(np.c_[j % 1 % 1, R], 6)[R < 2.01], axis=0)
            if tab is None:
                tab = it
            else:
                z = np.array([((a[0] + b[0]) % 1, a[1] + b[1]) for a in tab for b in it])
                tab = np.unique(np.round(z[z[:, 1] < 2.001], 5), axis=0)
        for j, r in tab:
            c = round(j * 3) * 2 % 3                                       # P . be_ = 2 j / 3
            assert abs(j * 3 - round(j * 3)) < 1e-3
            out.setdefault((c, g), set()).add(round(float(r), 4))
    return out


def tachyons(R, top=40.):
    """[(u, v)] : states of box 3 that are a tachyon somewhere on the disc; -v^2 < 1/2 at the best point"""
    z = lambda a: a[:, 0] + 1j * a[:, 1]
    out = {}
    for (j, g), rs in R.items():
        u = z(cu(j))
        u = u[abs(u)**2 < top]
        for d in range(4):
            v = z(cv(g, d))
            v = v[abs(v)**2 < top]
            q = abs(u[:, None])**2 - abs(v[None])**2
            for r in rs:
                if 1.5 - r > -.5 + 1e-6:
                    a, b = np.nonzero((abs(q - 1.5 + r) < 1e-4) & (abs(u[:, None])**2 + abs(v[None])**2 > 1e-6))   # u = v = 0 does not depend on the point, and t removes it at the origin
                    if len(a):
                        out.setdefault(round(1.5 - r, 4), []).append(np.c_[u[a], v[b]])
    return {q: np.vstack(x) for q, x in out.items()}


def small(T, e, ang):
    """smallest v^2 among those states at a point"""
    c, h, ph = np.cosh(e), np.sinh(e), np.exp(1j * ang)
    return min([(abs(c * x[:, 1] + h * ph.conjugate() * x[:, 0])**2).min() for x in T.values()] or [9.])


def disc(a, b):
    """move the point b of the disc by the boost that takes 0 to a"""
    return (b + a) / (1 + np.conj(a) * b)


def point(file, eta, angle, step=".06", grid="", cut="13"):
    """energy, slope and the two mass^2 (units g^2 M_s^2) of the modulus at a point: V = sum mu_i 4 d_i^2 with d = half the distance; grid = nx,ny,NX,NY repeats the coefficients with other points"""
    d = np.load(file)
    name, ids, X, tau, wt, NX = str(d["name"]), d["ids"].tolist(), d["X"], d["tau"], d["wt"], 16
    if grid:
        n = [int(x) for x in grid.split(",")]
        tau, wt = points(*n)
        NX = n[2]
        s, Q, _ = F.load(name)
        X = coefs(s, Q, ids, tau)
    c0, h, B0 = np.tanh(float(eta)) * np.exp(1j * np.radians(float(angle))), np.tanh(float(step)), sums(tau, 0., 0., float(cut))

    def V(z):
        return energy(wt, X, sums(tau, np.arctanh(abs(z)), np.angle(z), float(cut)) - B0, NX=NX)[0]
    v0 = V(c0)
    w = [V(disc(c0, h * np.exp(1j * PI * k / 4))) for k in range(8)]
    e = float(step)
    g = np.array([w[0] - w[4], w[2] - w[6]]) / (2 * e)
    xx, yy, pp, mm = (w[0] + w[4] - 2 * v0) / e**2, (w[2] + w[6] - 2 * v0) / e**2, (w[1] + w[5] - 2 * v0) / e**2, (w[3] + w[7] - 2 * v0) / e**2
    M = np.array([[xx, (pp - mm) / 2], [(pp - mm) / 2, yy]]) / 8
    print(name, ids, "eta", eta, "t", round(4 * np.sinh(float(eta))**2, 4), "angle", angle, "grid", grid or "standard", "cut", cut, "| V - V(origin)", f"{v0:+.6f}", "slope", np.round(g, 6), "| mass^2", np.round(np.linalg.eigvalsh(M), 5), flush=True)


def whole(*args):
    """energy of the whole string at the origin, M_s^4, and massless bosons minus fermions"""
    import build_exact73 as E
    import build_onetest12 as T12
    tau, wt = points(Y=3.)
    y = np.linspace(3, 200, 20001)
    for name in itertools.chain(*map(names, args)):
        with contextlib.redirect_stdout(io.StringIO()):
            s, Q, _ = F.load(name)
        T12.string = lambda *_, s=s: s
        Z = np.real(E.L20.Zfun(E.Loop(s), tau))
        r = Z[-48:].reshape(3, 16).mean(1) * np.array([2., 2.5, 3.])
        n = [len(s.out[q][0]) for q in "fsv"]
        print(name, "energy at the origin", f"{-((Z * wt).sum() + np.trapezoid(r[2] / y**3, y)) / (32 * PI**4):+.6f}", "| bosons - fermions from the rows", np.round(r, 4), "counted", n[1] + 2 * (n[2] + 22) + 4 - 2 * n[0], flush=True)


def light(file, *pts):
    """bosons - fermions without mass at points eta:angle, minus the origin, from the rows of the sectors of t^3"""
    d = np.load(file)
    B0 = sums(d["tau"], 0., 0.)
    for p in pts:
        e, a = map(float, p.split(":"))
        Z = (d["X"] * (sums(d["tau"], e, np.radians(a)) - B0)).sum((0, 1, 2))[-48:].reshape(3, 16).mean(1).real
        print(d["name"], "eta", e, "angle", a, "change of (bosons - fermions) from tau2 = 4, 4.5, 5:", np.round(Z * np.array([4., 4.5, 5.]), 4), flush=True)


def left(name, ids):
    """scalars of the origin that stay without mass along the modulus: every one of the boxes where the operation turns plane 3, and those of boxes 0, 3, 6, 9 that do not feel the left SU(3); masses by the rule at the origin"""
    from scipy.sparse.csgraph import connected_components
    with contextlib.redirect_stdout(io.StringIO()):
        s, Q, _ = F.load(name)
    al, O = Q.p[[int(i) for i in ids.split(",")]], ours(s)
    _, comp = connected_components(Q.root)
    out = {}
    for c in sorted(set(comp)):
        v = np.flatnonzero(comp == c)
        if c > comp[Q.conj[v[0]]]:
            continue
        b = int(Q.sec[v[0]][0])
        b = min(b, 12 - b)
        feel = np.abs(Q.p[v] @ al.T).max(1) > 1e-6
        tag = " ".join(k for k in ("colour", "weak", "Y", "lock") if np.abs(Q.p[v] @ O[k].T).max() > 1e-6) or "neutral"
        for st, n in (("stays", int(((b % 3 != 0) | ~feel).sum())), ("gets mass or moves", int(((b % 3 == 0) & feel).sum()))):
            if n:
                out.setdefault((st, b, "odd" if Q.hand[v[0]] == 0 else "", tag), []).append((round(float(Q.mass(v[0])[0]), 4), n))
    for k, v in sorted(out.items()):
        v.sort()
        print("   ", *k, "| scalars", sum(n for _, n in v), "| lowest (mass^2 by the rule, number)", v[:4], flush=True)


def corners(*files):
    """the compact space is a rhombus seen twice: corners o (t = 0), p (t = 4, angle 0), O' (t = 8, 30), p' (t = 4, 60), all angles 60 degrees.  Checks the symmetry: turns of 120 degrees at o and p, mirror on the side o p; and the energy at the corners and at the centre"""
    D = [np.load(f) for f in files]
    tau, wt = D[0]["tau"], D[0]["wt"]
    P, h = 1 / np.sqrt(2), np.tanh(.3)
    t8 = np.sqrt(2 / 3)
    om, w = np.exp(2j * PI / 3), np.exp(.35j)
    pts = {"o": 0., "p": P, "O'": t8 * np.exp(1j * PI / 6), "p'": P * np.exp(1j * PI / 3), "centre": np.tanh(np.arctanh(t8) / 2) * np.exp(1j * PI / 6)}
    pts |= {"near o": h * w, "turned": h * w * om, "mirror": h / w, "near p": disc(P, h * w), "turned at p": disc(P, h * w * om), "mirror at p": disc(P, h / w)}
    B0 = sums(tau, 0., 0.)
    B = {k: sums(tau, np.arctanh(abs(z)), np.angle(z)) - B0 for k, z in pts.items()}
    for d in D:
        print(d["name"], d["ids"], "| energy minus the origin", {k: f"{energy(wt, d['X'], b)[0]:+.6f}" for k, b in B.items()}, flush=True)


def falls(name, ids, most="30"):
    """steepest neutral group by the rule at the origin, and the steepest one made only of fields that stay without mass along the modulus"""
    import build_onetest12 as T12
    from build_whofirst import steepest
    with contextlib.redirect_stdout(io.StringIO()):
        s, Q, _ = F.load(name)
        m, _ = T12.O.rule_masses(s, Q)
        W = T12.O.Small(s, Q, m, 12)
    al, g = Q.p[[int(i) for i in ids.split(",")]], Q.conj[W.F]
    bad = (Q.N[np.ix_(g, g)] > 0) | Q.root[np.ix_(g, g)]
    stay = (Q.sec[g][:, 0] % 3 != 0) | (np.abs(Q.p[g] @ al.T).max(1) < 1e-6)
    for what, on in (("all", W.neutral), ("only those that stay", W.neutral & stay)):
        b, cut = steepest(W, bad, W.mu, on, None, most=int(most))
        print(name, what, round(float(b[0]), 4), "cut" if cut else "closed", [(int(g[i]), "box", int(Q.sec[g[i]][0]), "stays" if stay[i] else "gets mass", round(float(W.mu[i]), 4), round(float(y), 3)) for i, y in zip(b[1], b[2], strict=True)], flush=True)


def flat(*args):
    """planes 1 and 2: sets of fields of one plane of box 0 with charge zero and no two of them joined by a root (exact moduli): mean mass^2 by the rule; the exact one must be zero"""
    import re
    rng = np.random.default_rng(4)
    ex, same = {}, {}
    with contextlib.suppress(OSError), open(args[-1]) as fh:
        for x in fh:
            m = re.match(r"(\S+)\s+(\d+) box \d+ \| exact (\S+) rule (\S+)", x)
            if " CLASSES " in x:
                same = {i: c for c in ast.literal_eval(x.split(" CLASSES ")[1]) for i in c}
            if m:
                for i in same.get(int(m[2]), [int(m[2])]):
                    ex[m[1], 0, i] = float(m[3])
    for name in args[0].split(","):
        with contextlib.redirect_stdout(io.StringIO()):
            s, Q, n = F.load(name)
        from scipy.sparse.csgraph import connected_components
        comp = connected_components(Q.root)[1]
        got = {}
        for (nm, _, i), v in ex.items():
            if nm == name[1:]:
                got[comp[i]] = got[comp[Q.conj[i]]] = v
        for i in range(2):
            v = np.flatnonzero((Q.sec[:, 0] == 0) & (Q.r[:, 6 + i] == n))
            P, seen = Q.p[v], set()
            m = np.array([float(Q.mass(a)[0]) for a in v])
            for _ in range(400):
                r = linprog(rng.normal(size=len(v)), A_eq=np.r_[P.T, np.ones((1, len(v)))], b_eq=np.r_[np.zeros(33), 1.], bounds=[(0, None)] * len(v))
                if r.status:
                    break
                k = np.flatnonzero(r.x > 1e-7)
                if Q.root[np.ix_(v[k], v[k])].any():
                    continue
                e = [got.get(comp[a]) for a in v[k]]
                seen.add((len(k), tuple(sorted(np.round(r.x[k] / r.x[k].min(), 2).tolist())), round(float(r.x @ m), 4), None if None in e else round(float(r.x[k] @ e), 5)))
            print(name, "plane", i + 1, "(fields, sizes, mean mass^2 by the rule, exact)", sorted(seen, key=str)[:6], flush=True)


def map_(*files, etas=None, angles=(0, 10, 20, 30, 40, 50, 60)):
    etas = np.arange(0, 1.26, .15) if etas is None else etas
    D = [np.load(f) for f in files]
    N = [(str(d["name"]), d["ids"].tolist()) for d in D]
    T = [tachyons(rests(*n)) for n in N]
    for n, t in zip(N, T, strict=True):
        print(*n, "box 3: u^2 - v^2 of possible tachyons", {q: len(x) for q, x in t.items()}, "| smallest v^2 at the origin", round(small(t, 0., 0.), 4))
    tau, wt = D[0]["tau"], D[0]["wt"]
    V, B0 = np.zeros((len(D), len(etas), len(angles))), sums(tau, 0., 0.)
    G, M = V.copy(), V.copy()
    for a, e in enumerate(etas):
        for b, an in enumerate(angles):
            if a == 0:
                M[:, 0, b] = [small(t, 0., 0.) for t in T]
                continue
            B = sums(tau, e, np.radians(an)) - B0
            for i, d in enumerate(D):
                V[i, a, b], G[i, a, b] = energy(wt, d["X"], B)
                M[i, a, b] = small(T[i], e, np.radians(an))
    for i, n in enumerate(N):
        print(*n, "| 1000 (V - V at the origin) / M_s^4 | * = tachyon; columns: angle", angles)
        for a, e in enumerate(etas):
            print(f"    eta {e:.2f} t {4 * np.sinh(e)**2:6.3f} |", " ".join(f"{1000 * x:+8.3f}{'*' if m < .5 - 1e-6 else ' '}" for x, m in zip(V[i, a], M[i, a], strict=True)), flush=True)
    return V, M


if __name__ == "__main__":
    globals()[{"list": "list_", "map": "map_"}.get(sys.argv[1], sys.argv[1])](*sys.argv[2:])

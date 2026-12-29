# ruff: noqa: E501, E741
r"""CORE-23, point 1: M51 recounted with the method of core_check (the right turn written as a shift, so the string is one lattice with shifts)  (R11140-R11159).

Nothing is imported from core_families*, core_level2* or the stored engines.  Input: g = exp(2 pi i Y) in both E8, h = diag(1, w, w, w, w, w^2) in both SU(6) and the elements of order 3 of E6 that leave SU(6) x U(1); every phase between g and h.
D = 0 for the whole group without cocycles: every field has p^2 = 2, so every representation is minuscule and all simple raising operators can have coefficient +1; the other generators are commutators.
F = 0 at cubic order: terms by momentum conservation, one free number per gauge invariant.      python core_m51_recount.py [OUT.json]
"""
import itertools
import json
import sys
from collections import Counter

import core_check as C
import numpy as np
from scipy.optimize import least_squares

TURN, ORDER = (1, 1, 2), 6
key = lambda *x: tuple((np.round(36 * np.concatenate(x)).astype(int)).tolist())   # noqa: E731


def states(u, H, n):
    """Left-handed massless chiral fields one by one: rows (p, k, y, r), y and r = right momenta, spinor r; the phases of core_check.string."""
    V = (C.V8, C.V8, np.zeros(8))
    v = np.array([0, TURN[0], TURN[1], -TURN[2]], float) / ORDER
    G2 = sum(x @ x for x in V) - u @ u - v @ v
    H2, GH = sum(x @ x for x in H), sum(x @ y for x, y in zip(V, H, strict=True))
    out = []
    for k in range(ORDER):
        y, yn, yc = C.e6_star_shell(k * u, 1.)
        right = [(r, a, c) for r in C.spinors(k * v) for a, b, c in zip(y, yn, yc, strict=True) if r[0] < 0 and abs(b + r @ r - 1) < 1e-6]
        for m in range(3) if right else ():
            (A, an), (B, bn) = (C.shell(C.E8V, k * V[i] + m * H[i]) for i in (0, 1))
            z, zn, zc = C.e6_star_shell(k * V[2] + m * H[2])
            for i in range(len(A)):
                for j in np.flatnonzero(an[i] + zn < 2 + 1e-6):
                    t = np.flatnonzero(abs(an[i] + zn[j] + bn - 2) < 1e-5)
                    pg = A[i] @ V[0] + B[t] @ V[1] - k * G2 / 2 + m * n / 3
                    ph = A[i] @ H[0] + B[t] @ H[1] + z[j] @ H[2] - m * H2 / 2 - k * GH - k * n / 3
                    t, pg = t[ok := abs(ph - np.round(ph)) < 1e-6], pg[ok]
                    for r, yy, c in right:
                        if c == zc[j] and not (abs(yy).max() < 1e-6 and abs(r[1:] - r[1]).max() < 1e-6 and k == 0):
                            q = pg - yy @ u - r @ v
                            out += [(np.r_[A[i], B[b], z[j]], k, yy, r) for b in t[abs(q - np.round(q)) < 1e-6]]
    return out


class Gauge:
    def __init__(self, F, roots, simple):
        self.P = np.array([f[0] for f in F])
        full = [key(f[0], f[2], f[3]) for f in F]
        self.at = at = {x: i for i, x in enumerate(full)}
        assert len(at) == len(F)
        ip = self.P @ roots.T
        assert np.abs(ip).max() < 1 + 1e-6, "minuscule"
        n = len(F)
        E = {}
        for a in simple:
            m = np.zeros((n, n), np.int8)
            for i, f in enumerate(F):
                j = at.get(key(f[0] + a, f[2], f[3]))
                if j is not None:
                    m[j, i] = 1
            E[key(a)] = m
        # every positive root by commutators with the simple ones
        pos, todo = dict(E), list(E)
        have = {key(r) for r in roots}
        while todo:
            x = todo.pop()
            for a in simple:
                y = tuple(p + q for p, q in zip(x, key(a), strict=True))
                if y in have and y not in pos:
                    c = E[key(a)] @ pos[x] - pos[x] @ E[key(a)]
                    pos[y] = c.astype(np.int8)
                    todo.append(y)
        assert 2 * len(pos) == len(roots), (len(pos), len(roots))
        self.E, self.simple = pos, [E[key(a)] for a in simple]


def invariant_cubic(F, G):
    """Momentum conserving triples and a coefficient of absolute value one for each, constant on every gauge invariant; the number of invariants."""
    X = np.array([np.r_[f[0], f[2], f[3]] for f in F])                       # spinor momenta: two fermions and a scalar => sum r = (-1/2; +-1/2 ...) of one supercharge
    goal = None
    r = np.array([f[3] for f in F])
    # the supercharge Q: r_scalar = r_fermion + s with s the one spinor weight that makes every scalar a vector weight of first number 0
    for s in itertools.product((-.5, .5), repeat=3):
        h = r[:, 1:] + np.array(s)
        if np.allclose(np.abs(h.sum(1)), 1) and np.allclose(r[:, 0] + .5, 0):
            goal = -np.r_[np.array(s)]
            break
    assert goal is not None
    sg = np.sign((r[0, 1:] + np.array(s)).sum())
    Y = np.c_[X[:, :32], r[:, 1:] + np.array(s)]
    at = {key(y): i for i, y in enumerate(Y)}
    end = np.r_[np.zeros(32), sg * np.ones(3)]
    T = []
    for i in range(len(Y)):
        S = end - Y[i] - Y[i:]
        for j in np.flatnonzero(abs((S[:, :24]**2).sum(1) - 2) < 1e-5):
            l = at.get(key(S[j]))
            if l is not None and l >= i + j:
                T.append((i, i + int(j), l))
    # signs: E_a W = 0 relates triples two by two
    where = {}
    for t, x in enumerate(T):
        where.setdefault(x, t)
    adj = [[] for _ in T]
    raise_ = [{int(i): int(j) for j, i in zip(*np.nonzero(m), strict=True)} for m in G.simple]
    for up in raise_:
        rel = {}
        for t, x in enumerate(T):
            for c in range(3):
                for lo in [i for i, j in up.items() if j == x[c]]:
                    rel.setdefault(tuple(sorted((*x[:c], *x[c + 1:], lo))), []).append(t)
        for v in rel.values():
            assert len(v) == 2, v
            adj[v[0]].append(v[1])
            adj[v[1]].append(v[0])
    c = np.zeros(len(T))
    n = 0
    for t in range(len(T)):
        if not c[t]:
            c[t], st, n = 1, [t], n + 1
            while st:
                a = st.pop()
                for b in adj[a]:
                    if not c[b]:
                        c[b] = -c[a]
                        st.append(b)
                    assert c[b] == -c[a]
    return np.array(T), c, n


def flat(F, G, dat, T, c, kill=(), tries=12, seed=1):
    """D = 0 for the whole group and cubic F = 0 with Standard Model singlets only and both pairs of copies joined.  Returns violation / (sum |v|^2)^2, unbroken generators, point."""
    _, t1, t2, b, Y = dat
    P, n = G.P, len(F)
    zero = np.flatnonzero(np.abs(P @ np.array([t1, t2, b, Y]).T).max(1) < 1e-6)
    # generators of the diagonal colour and weak force: sum of the roots of G that read (2,-1), (-1,2) of colour or 2 of the weak force
    rows = []
    col = [(np.array(x) / 36, m) for x, m in G.E.items()]
    for w in ((2, -1, 0), (-1, 2, 0), (0, 0, 2)):
        for sg in (1, -1):
            ms = [m if d == 1 else m.T for x, m in col for d in (1, -1) if np.allclose(np.r_[x @ t1, x @ t2, x @ b] * d, sg * np.array(w)) and abs(x @ Y) < 1e-6]
            # the two copies: the pair of roots that adds up to t1, t2 or b
            xs = [x * d for x, m in col for d in (1, -1) if np.allclose(np.r_[x @ t1, x @ t2, x @ b] * d, sg * np.array(w)) and abs(x @ Y) < 1e-6]
            target = sg * (t1 if w == (2, -1, 0) else t2 if w == (-1, 2, 0) else b)
            pair = [(i, j) for i in range(len(xs)) for j in range(i + 1, len(xs)) if np.allclose(xs[i] + xs[j], target)]
            assert len(pair) == 1, pair
            rows += [sum(ms[i].astype(float) for i in pair[0])]
    M = np.vstack([m[:, zero] for m in rows])
    _, s, vh = np.linalg.svd(M)
    B = vh[int((s > 1e-9).sum()):].T
    if len(kill):
        z = [list(zero).index(i) for i in kill]
        _, s, vh = np.linalg.svd(B[z])
        B = B @ vh[int((s > 1e-9).sum()):].T
    r = B.shape[1]
    pos = {int(x): i for i, x in enumerate(zero)}
    Ds = np.array([q for m in G.E.values() if (q := B.T @ m[np.ix_(zero, zero)] @ B) is not None and np.abs(q).max() > 1e-9])
    U = np.linalg.svd(P, full_matrices=False)
    U = U[2][U[1] > 1e-6]
    H = np.array([B.T @ np.diag(P[zero] @ x) @ B for x in U])
    want = -U @ P.sum(0)
    Fs = {}
    for t, x in zip(T.tolist(), c, strict=True):
        for a in range(3):
            i, j = (t[(a + 1) % 3], t[(a + 2) % 3])
            if i in pos and j in pos:
                q = Fs.setdefault(t[a], np.zeros((len(zero),) * 2))
                q[pos[i], pos[j]] += x / 2
                q[pos[j], pos[i]] += x / 2
    Fs = np.array([B.T @ q @ B for q in Fs.values()])
    cop = [np.array([[float(i == j and np.abs(P[zero[i]] @ np.array(o)).max() > .5) for j in range(len(zero))] for i in range(len(zero))]) for o in dat_copies(G, t1, t2, b, Y)]
    N = np.array([B.T @ q @ B for q in cop])

    def res(x):
        w = x[:r] + 1j * x[r:]
        d, f = (Ds @ w) @ w.conj(), (Fs @ w) @ w
        return np.r_[((H @ w) @ w.conj()).real - want, np.minimum(((N @ w) @ w.conj()).real - 1, 0), d.real, d.imag, f.real, f.imag]
    g, best = np.random.default_rng(seed), None
    for _ in range(tries):
        q = least_squares(res, g.normal(size=2 * r) * .5, method="trf", xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=300)
        if best is None or q.cost < best.cost:
            best = q
        if best.cost < 1e-22:
            break
    z = np.zeros(n, complex)
    z[zero] = B @ (best.x[:r] + 1j * best.x[r:])
    cols = [P[:, a] * z for a in range(24)] + [m @ z for m in G.E.values()] + [m.T @ z for m in G.E.values()]
    rk = int((np.linalg.svd(np.array(cols).T, compute_uv=False) > 1e-6).sum())
    return 2 * best.cost / (np.abs(z)**2).sum()**2, 22 + 2 * len(G.E) - rk, z, r


def dat_copies(G, t1, t2, b, Y):
    """One root of the first copy of colour and one of the first copy of the weak force."""
    xs = [np.array(x) / 36 * d for x in G.E for d in (1, -1)]
    a = next(x for x in xs if any(np.allclose(x + y, t1) for y in xs) and abs(x @ Y) < 1e-6)
    w = next(x for x in xs if any(np.allclose(x + y, b) for y in xs) and abs(x @ Y) < 1e-6)
    return a, w


def main():
    u = C.turn_shift(TURN, ORDER)[0][0][0]
    d = C.su6_diag((0, 1, 1, 1, 1, 2))
    out = []
    for x, n in itertools.product(C.e6_shifts(3), range(3)):
        z = C.R6 @ x
        if C.components(C.R6[abs(z - np.round(z)) < 1e-6]) != ["SU(6)"]:
            continue
        H = (d, d, x)
        st = C.string(TURN, ORDER, u, H=H, n=n)
        if st is None:
            continue
        e = C.describe(st)
        print("E6 part, 3 x^2 =", round(3 * x @ x, 3), "phase", n, e, flush=True)
        if e["chiral"] != 358:
            continue
        e["left_vacua"] = C.left_vacua(H, n)
        nw, res, sample = C.survey(st, H, levels=((2, 2),))
        print("   left vacua g^k", e["left_vacua"], "| readings at levels (2, 2) by (k_Y, families):", {k[2:]: v for k, v in res.items() if k[3] == 3}, flush=True)
        F = states(u, H, n)
        assert Counter(key(f[0]) for f in F) == Counter(key(np.array(p)) for (p, _, _), c in st["fields"].items() for _ in range(c))
        G = Gauge(F, st["roots"], C.simple_of(st["roots"]))
        T, c, inv = invariant_cubic(F, G)
        print("   fields", len(F), "cubic terms", len(T), "gauge invariants", inv, flush=True)
        shapes = {}
        for k, l in sample.items():
            if k[3] == 3:
                for _, dat in l:
                    s = str(C.content(st, dat, 2, 2))
                    shapes.setdefault(s, []).append(dat)
        e["shapes"] = {s: len(v) for s, v in shapes.items()}
        e["points"] = []
        for s, v in shapes.items():
            print("   ", len(v), s, flush=True)
            for dat in v[:2]:
                try:
                    V, left, z, r = flat(F, G, dat, T, c, tries=4)
                except (StopIteration, AssertionError) as q:
                    print("        no field joins the copies" if isinstance(q, StopIteration) else f"        {q}")
                    continue
                e["points"].append([s, V, left])
                print("        singlets", r, "| D (whole group) and cubic F violation", f"{V:.1e}", "| unbroken generators", left, flush=True)
        out.append(e)
    if len(sys.argv) > 1:
        json.dump(out, open(sys.argv[1], "w"), indent=0, default=str)


if __name__ == "__main__":
    main()

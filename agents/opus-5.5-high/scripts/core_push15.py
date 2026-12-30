# ruff: noqa: E501, E741
r"""core-push15: is any of the 15 free directions of the 28-value point of M56 pushed outwards when only the dilaton breaks supersymmetry?  (report core-push15.md, R12640 to R12659)

kinds   : what the 15 directions are: which switch on fields that are off, which move the 28 values, which one is a size (sets of zero charge inside one right-moving class, linear programme)
matrix  : flat projection, only a first look: matrix over the free directions of m^2 / gravitino^2: 1 - 6 K1, K1 = one-loop Kaehler potential with every mass of the point (chiral, vector); two treatments of the finite part; 1/alpha 15 to 25
charged : the dilaton shifts under the anomalous force: least extra energy 2 xi N^-1 xi, its matrix and its slope
margin  : what turns the lowest sign: longer logarithms, lighter partners, loop size, string scale, the four half-charged pairs, other patterns of breaking
slope   : which of the 28 sizes grow or shrink when the point is released, first instant; runaway test (linear programme)
bend    : the matrix on the curved surface D = F = 0 (Lagrange multipliers, that is, the D-term and F-term masses): the one that decides
half    : how much the free directions meet pairs of particles without mass
payer   : another way to pay the charge of the dilaton, by powers of the values
dilaton : the only hidden force left, its scale and the pull on the dilaton
The first call reads the string (about a minute) and stores what is needed in CORE_TMP; the rest takes seconds.
Run: PYTHONPATH=../../../src:. CORE_DATA=<folder with the stored data> CORE_TMP=<scratch> python core_push15.py kinds | matrix | charged | bend | margin | slope | payer | half | dilaton   (CHOICE=0..7: sign choice of the broken root)
"""
import os
import pickle
import sys
import warnings
from functools import lru_cache
from pathlib import Path
from types import SimpleNamespace

import numpy as np

PAIR, MS, MP = (289, 297), 8.6e17, 2.4e18
XS = (15., 19., 25.)


def signs(L, cubic):
    """signs of the links i <- j of a root (the engine stores +1) for which every three-field coupling is invariant: a linear system modulo 2.  Returns one solution and the free changes"""
    n, idx, rows = len(L), {(i, j): k for k, (i, j, _) in enumerate(L)}, []
    for link in ({j: i for i, j, _ in L}, {i: j for i, j, _ in L}):
        inv, seen = {i: j for j, i in link.items()}, set()
        for t in cubic:
            for k in range(3):
                if t[k] in inv:
                    q = tuple(sorted((inv[t[k]], *t[:k], *t[k + 1:])))
                    if q in seen:
                        continue
                    seen.add(q)
                    T = [(link[q[m]], q[m], cubic[u]) for m in range(3) if q[m] in link and (u := tuple(sorted((link[q[m]], *q[:m], *q[m + 1:])))) in cubic]
                    assert len(T) == 2                                                        # every coupling has exactly one partner
                    r = np.zeros(n + 1, int)
                    for i, j, _ in T:
                        r[idx.get((i, j), idx.get((j, i)))] ^= 1
                    r[n] = (T[0][2] / T[1][2]).real > 0
                    rows.append(r)
    M, p, piv = np.array(rows, int).reshape(-1, n + 1), 0, []
    for c in range(n):
        w = np.flatnonzero(M[p:, c])
        if len(w):
            M[[p, p + w[0]]] = M[[p + w[0], p]]
            o = np.flatnonzero(M[:, c])
            M[o[o != p]] ^= M[p]
            piv.append(c)
            p += 1
    assert not M[p:, n].any()                                                                  # the system has a solution
    x, ker = np.zeros(n, int), []
    x[piv] = M[:p, n]
    for f in set(range(n)) - set(piv):
        v = np.zeros(n, int)
        v[f], v[piv] = 1, M[:p, f]
        ker.append(v)
    return x, ker


@lru_cache(None)
def broken(choice=0):
    """(roots with signs, directions of the broken roots on the even fields, really free directions).  choice: which of the sign choices that W to four fields allows"""
    D = raw()
    at, out, e = {f: i for i, f in enumerate(D.E)}, {}, []
    for key, L in D.roots.items():
        x, ker = signs(L, D.cubic)
        ins = [k for k, (i, j, _) in enumerate(L) if i in at and j in at]
        if ins:
            gen, good = [v for v in ker if v[ins].any()], []
            for n in range(2**len(gen)):
                y = (x + sum((v for i, v in enumerate(gen) if n >> i & 1), 0 * x)) % 2
                E = []
                for up in (0, 1):
                    v = np.zeros(len(at), complex)
                    for k in ins:
                        a, b = L[k][up], L[k][1 - up]
                        v[at[a]] += (-1)**y[k] * D.z.get(b, 0)
                    E.append(v / np.linalg.norm(v))
                if np.abs(D.H @ np.array(E).T).max() < 1e-9 and not any(np.allclose(E, g[1]) for g in good):
                    good.append((y, np.array(E)))
            y, e = good[choice % len(good)]
            x = y
            broken.choices = len(good)
        out[key] = [(i, j, (-1)**int(x[k])) for k, (i, j, _) in enumerate(L)]
    inside = np.linalg.norm(e @ D.B.conj().T, axis=1)**2
    assert np.abs(inside - 1).max() < 1e-9 and np.linalg.matrix_rank(e) == 2
    q = np.linalg.svd(e, full_matrices=False)[2]
    r = np.linalg.svd(D.B - (D.B @ q.conj().T) @ q, full_matrices=False)
    return out, e, r[2][r[1] > 1e-6]


@lru_cache(None)
def data():
    D = raw()
    roots, e, B = broken(int(os.environ.get("CHOICE", "0")))
    return SimpleNamespace(**{**vars(D), "roots": roots, "eaten": e, "B0": D.B, "B": B})


@lru_cache(None)
def raw():
    p = Path(os.environ.get("CORE_TMP", "/tmp")) / "core_push15.pkl"
    if p.exists():
        return SimpleNamespace(**pickle.loads(p.read_bytes()))
    import core_push
    from core_charm56 import ETA, Point
    from core_stop import free, start
    D = core_push.data()
    C, W, o, E, on, x, _ = start()
    z = dict(zip(on, x.tolist(), strict=True))
    H, B, s, g = free(Point(C, W, o, on, E, E), E, z)
    T, q, H4 = C.terms(o, E, 2), D.P @ np.vstack([C.M.c, C.M.w, C.M.Y]).T, {}                 # mass terms with two even fields, one of them on at least
    for a in range(len(D.P)):
        for b in range(a, len(D.P)):
            if o[a] == o[b] and np.abs(q[a] + q[b]).max() < 1e-5:
                for m in T.coupled((a, b), lo=2, top=2).get(2, []):
                    if set(m) & set(on):
                        H4[a, b, tuple(m)] = W(a, b, *m) * ETA
    ro = {k: [(int(i), int(j), complex(v[i, j])) for i, j in zip(*np.nonzero(v), strict=True)] for k, v in C.G.E.items()}   # positive roots, on the 310 fields
    d = dict(P=D.P, K=D.K, k=D.k, h=D.h, g=D.g, al=D.al, o=np.array(o), E=E, on=on, z=z, cubic=D.cubic, H4=H4, B=B, H=H, U=C.G.U, roots=ro, name=D.name, ours=np.vstack([C.M.c, C.M.w, C.M.Y]))
    p.write_bytes(pickle.dumps(d))
    return SimpleNamespace(**d)


@lru_cache(None)
def tensors():
    """M (mass matrix of the 310 fields) and dM / dz_i for the 50 even fields; generators of the hidden group on them, sum of squares = c"""
    D = data()
    n, at = len(D.P), {f: i for i, f in enumerate(D.E)}
    M, A = np.zeros((n, n), complex), np.zeros((len(D.E), n, n), complex)

    def put(X, a, b, v):
        X[a, b] += v
        if a != b:
            X[b, a] += v
    for t, v in D.cubic.items():
        for a in range(3):
            if t[a] in at:
                b, c = t[(a + 1) % 3], t[(a + 2) % 3]
                put(A[at[t[a]]], b, c, v)
                put(M, b, c, v * D.z.get(t[a], 0))
    for (a, b, (i, j)), v in D.H4.items():
        put(M, a, b, v * D.z.get(i, 0) * D.z.get(j, 0))
        put(A[at[i]], a, b, v * D.z.get(j, 0))
        put(A[at[j]], a, b, v * D.z.get(i, 0))
    keep = np.linalg.svd(D.P, full_matrices=False)
    G = [np.diag(D.P @ u).astype(complex) for u, s in zip(keep[2], keep[1], strict=True) if s > 1e-6]
    for r in D.roots.values():
        X = np.zeros((n, n), complex)
        for i, j, v in r:
            X[i, j] = v
        G += [(X + X.conj().T) / 2**.5, 1j * (X - X.conj().T) / 2**.5]
    G = np.array(G)
    c = np.einsum("aij,aji->i", G, G).real
    assert np.abs(c - 2 - (np.round(D.P @ D.g.T, 5) == -1).sum(1) - (np.round(D.P @ D.g.T, 5) == 1).sum(1) * 0).max() < 1e-6
    return M, A, G[:, D.E]


def dd(f, s):
    """divided differences of f over the list s"""
    a, b = np.meshgrid(s, s, indexing="ij")
    c = np.abs(a - b) > 1e-7 * (a + b)
    m = (a + b) / 2
    e = 1e-4 * m
    return np.where(c, (f(a) - f(b)) / np.where(c, a - b, 1), (f(m + e) - f(m - e)) / (2 * e))


@lru_cache(None)
def modes():
    """spectrum of the point once: chiral U s V, vector eigenvalues, and all couplings in those bases (units g M_P g / 4 pi)"""
    D = data()
    M, A, G = tensors()
    U, s, V = np.linalg.svd(M)
    z = np.array([D.z.get(f, 0) for f in D.E], complex)
    At = np.einsum("ka,iab,lb->ikl", U.conj().T, A, V.conj(), optimize=True)
    S = np.einsum("aij,bkj->abik", G, G.conj(), optimize=True)                                  # G hermitian on the 310 fields
    S = (S + S.transpose(1, 0, 2, 3)) / 2                                                      # M_AB = z* S_AB z
    N = np.einsum("i,abij,j->ab", z.conj(), S, z).real
    w, Q = np.linalg.eigh(N)
    S = np.einsum("ap,abij,bq->pqij", Q, S, Q, optimize=True)
    return s**2, At, np.maximum(w, 0), S, z


def loop(x, low=1e8, ms=MS, full=True, shift=0., light=1., parts=False):
    """K1_ij in canonical fields, and its first derivative; light: factor on all chiral masses; shift: added to every logarithm ln(MS / m)"""
    s, At, w, S, z = modes()
    g2 = 4 * np.pi / x
    unit = (g2 * MP / 4 / np.pi / ms)**2
    fl = (low / ms)**2
    a, v = np.maximum(s * unit * light**2, fl), np.maximum(w * unit, fl)
    a, v = np.minimum(a, 1) if not full else a, np.minimum(v, 1) if not full else v
    F = lambda t: np.log(t) - 2 * shift   # noqa: E731                                          # F' of t (ln t - 1)
    if full:
        L = dd(lambda t: t * F(t), a)
        Lv = dd(np.log, v) * unit
        zero = (w * unit < fl)
        Lv[np.ix_(zero, zero)] = 0
    else:
        L = F(np.maximum.outer(a, a))
        Lv = np.zeros((len(v), len(v)))
    X = At.reshape(len(At), -1)
    ch = -g2 / 32 / np.pi**2 * (X * L.ravel()) @ X.conj().T
    d1, d2 = np.einsum("pqij,i->pqj", S, z.conj()), np.einsum("pqij,j->pqi", S, z)             # dM/dz_i, dM/dz*_j
    ve = g2 / 16 / np.pi**2 * (np.einsum("p,ppji->ij", F(v), S, optimize=True) + np.einsum("pqi,pq,qpj->ij", d1, Lv, d2, optimize=True))
    grad = -g2 / 32 / np.pi**2 * np.einsum("ikk,k,k->i", At, np.sqrt(s) * light, F(a)) + g2 / 16 / np.pi**2 * np.einsum("p,ppi->i", F(v), d1)
    return (ch, ve, grad) if parts else (ch + ve, grad)


def eig(K, B=None):
    B = data().B if B is None else B
    e, V = np.linalg.eigh(B.conj() @ K.T @ B.T)                                                # d K d*, d = combination of the rows of B
    return e, V.T @ B


def show(v, k=6):
    D = data()
    q = np.abs(v)**2
    return {D.E[i]: round(float(q[i]), 2) for i in np.argsort(-q)[:k] if q[i] > .03}


def flat(F, cost):
    """least mean cost over combinations X >= 0, sum X = 1, of zero total charge"""
    from scipy.optimize import linprog
    D = data()
    r = linprog(cost, A_eq=np.vstack([D.P[F].T, np.ones(len(F))]), b_eq=np.r_[np.zeros(D.P.shape[1]), 1], bounds=(0, None), method="highs")
    return (r.fun, {F[i]: round(float(t), 3) for i, t in enumerate(r.x) if t > 1e-7}) if r.status == 0 else (None, None)


def pairdir():
    """unit vector of the free space that moves 289 x 297"""
    D = data()
    e = np.array([1 / D.z[f] if f in PAIR else 0 for f in D.E], complex)
    y = D.B @ e
    return y.conj() @ D.B / np.linalg.norm(y)


def kinds():
    D = data()
    on, off = [i for i, f in enumerate(D.E) if f in D.on], [i for i, f in enumerate(D.E) if f not in D.on]
    print("directions of broken hidden roots inside the 15 stored:", [show(v, 9) for v in D.eaten], "| sign choices left by W to four fields:", broken.choices)
    print("free directions stored", len(D.B0), "really free", len(D.B), "| weight of fields that are off:", {D.E[i]: round(float(np.linalg.norm(D.B[:, i])**2), 2) for i in off if np.linalg.norm(D.B[:, i]) > .1})
    s = np.linalg.svd(D.B[:, on], compute_uv=False)
    print("part on the 28 values, singular values", s.round(3).tolist(), "| pure switching on:", int((s < 1e-6).sum()))
    J = np.abs(np.array([D.z[D.E[i]] for i in on])) * 0 + np.array([1 / D.z[D.E[i]] for i in on])
    ph = np.linalg.svd(D.B[:, on] * J, compute_uv=False)
    print("independent changes of the 28 sizes:", int((ph > 1e-6).sum()))
    cl = {}
    for f in D.E:
        cl.setdefault((int(D.K[f]), *np.round(D.k[f], 3).tolist(), *np.round(D.h[f], 3).tolist()), []).append(f)
    print("right-moving classes among the 50 even fields:", len(cl))
    for c, F in sorted(cl.items()):
        r = flat(F, np.zeros(len(F)))
        if r[1] is not None:
            print("   sector", c[0], F, "holds a set of zero charge:", r[1])
    print("classes among the 28 values:", sorted([[f for f in F if f in D.on] for F in cl.values() if any(f in D.on for f in F)]))
    X = [f for f in D.on]
    print("combinations of the 28 sizes of zero charge:", len(X) - np.linalg.matrix_rank(D.P[X], 1e-6), "| can grow without limit by charges alone:", {f: flat(X, -np.eye(len(X))[i])[0] is not None and round(-flat(X, -np.eye(len(X))[i])[0], 3) > 0 for i, f in enumerate(X)})


def matrix():
    D = data()
    I = np.eye(len(D.E))
    v = pairdir()
    s, _, w, *_ = modes()
    for x in XS:
        u = (4 * np.pi / x) * MP / 4 / np.pi
        print(f"1/alpha {x:g}: chiral masses {np.sqrt(s[s > 1e-16].min()) * u:.1e} to {np.sqrt(s.max()) * u:.1e} GeV, left without mass {int((s < 1e-16).sum())}; vectors {np.sqrt(w[w > 1e-12].min()) * u:.1e} to {np.sqrt(w.max()) * u:.1e}")
        for full in (False, True):
            K, _ = loop(x, full=full)
            assert np.abs(K - K.conj().T).max() < 1e-9
            e, V = eig(I - 6 * K)
            print("  ", "with finite parts" if full else "cut logarithms   ", "| eigenvalues", e.round(2).tolist(), "| pair", round(float((v @ (I - 6 * K) @ v.conj()).real), 2), "| lowest is made of", show(V[0]))
            on = [i for i, f in enumerate(D.E) if f in D.on]
            m = np.diag(I - 6 * K).real
            print("      each of the 28 fields alone, lowest", {D.E[i]: round(float(m[i]), 2) for i in sorted(on, key=lambda i: m[i])[:6]}, "| 50 x 50 lowest", np.linalg.eigvalsh(I - 6 * K)[:3].round(2).tolist())


def extra():
    """least energy due to the charge of the dilaton: T = 2 xi N^-1 xi in units X.  Returns T, slope dT/dz_i, matrix d_i d*_j T, matrix d_i d_j T"""
    D = data()
    P = D.P[D.E]
    z = np.array([D.z.get(f, 0) for f in D.E], complex)
    q = abs(z)**2
    xi, N = -P.T @ q, (P.T * q) @ P                                                             # sign of xi: D = 0 is sum P X + A / 12 = 0
    Ni = np.linalg.pinv(N, rcond=1e-9)
    y = Ni @ xi
    c, R = P @ y, P @ Ni @ P.T
    f = z.conj() * c
    out = [i for i in range(len(z)) if np.linalg.norm(P[i] - N @ Ni @ P[i]) > 1e-6]
    return 2 * float(xi @ y), -2 * z.conj() * c**2, -2 * np.diag(c**2) + 4 * np.outer(f, f.conj()) * R, 4 * np.outer(f, f) * R, out


def hessian(A, Bh):
    """least eigenvalue over real directions: d A d* + Re(d Bh d), A hermitian, Bh symmetric"""
    B = data().B
    a, b = B @ A @ B.conj().T, B @ Bh @ B.T
    h = np.block([[a.real + b.real, a.imag - b.imag], [-a.imag - b.imag, a.real - b.real]])
    e, V = np.linalg.eigh((h + h.T) / 2)
    n = len(B)
    return e, (V[:n] + 1j * V[n:]).T @ B


def charged():
    D = data()
    T, g, A, H, out = extra()
    z = np.array([D.z.get(f, 0) for f in D.E], complex)
    print("sum of X", round(float((abs(z)**2).sum()), 1), "| extra energy 2 xi N^-1 xi", round(T, 1), "| even fields with a charge the 28 values leave unbroken:", [D.E[i] for i in out])
    # numerical check of the derivatives
    P = D.P[D.E]
    xi = -P.T @ abs(z)**2
    t = lambda u: 2 * float(xi @ np.linalg.pinv((P.T * abs(u)**2) @ P, rcond=1e-9) @ xi)   # noqa: E731
    r = np.random.default_rng(0)
    d = np.where(abs(z) > 0, r.normal(size=len(z)) + 1j * r.normal(size=len(z)), 0)
    e = 1e-3
    print("   derivatives against differences:", round((t(z + e * d) - t(z - e * d)) / 2 / e - 2 * float((g @ d).real), 6), round((t(z + e * d) - 2 * t(z) + t(z - e * d)) / e**2 / 2 - float((d @ A @ d.conj() + d @ H @ d).real), 4))
    I, v = np.eye(len(D.E)), pairdir()
    print("tree level, with the extra energy: eigenvalues", eig(I + A)[0].round(2).tolist(), "| pair", round(float((v @ (I + A) @ v.conj()).real), 3), "| real directions, lowest", hessian(I + A, H)[0][:4].round(2).tolist())
    for x in XS:
        for full in (False, True):
            K, _ = loop(x, full=full)
            m = I - 6 * K + A
            e, V = eig(m)
            r, R = hessian(m, H)
            print(f"1/alpha {x:g}", "finite" if full else "cut   ", "| eigenvalues", e.round(2).tolist(), "| pair", round(float((v @ m @ v.conj()).real), 2), "| lowest is", show(V[0]), "| real directions, lowest", r[:3].round(2).tolist(), show(R[0]))


@lru_cache(None)
def surface():
    """tangent space (complex rows), the constraints D = 0 and F = 0 to four fields and their second derivatives"""
    D = data()
    M, A, G = tensors()
    z = np.array([D.z.get(f, 0) for f in D.E], complex)
    GE = G[:, :, D.E]
    W2, W3 = M[np.ix_(D.E, D.E)], A[:, D.E][:, :, D.E]
    assert np.abs(W2 - D.H).max() < 1e-9 and np.abs(W3 - W3.transpose(1, 0, 2)).max() < 1e-9   # the same W as core-stop
    dD = np.einsum("aij,j->ai", GE, z).conj()                                                  # dD_a / dz_i
    keep = np.linalg.norm(dD, axis=1) > 1e-9
    return z, W2, W3, dD[keep], GE[keep]


def second(g, A, H):
    """energy with slope g = dV/dz, A = d d* V, H = d d V, restricted to the surface D = F = 0: (matrix over real directions, slope along the free directions)"""
    B = data().B
    z, W2, W3, dD, GE = surface()
    n = len(z)
    R = np.block([[dD.real.T, W2.real, -W2.imag], [dD.imag.T, W2.imag, W2.real]])              # unknowns: lambda real, kappa complex
    u = np.linalg.lstsq(R, np.r_[g.real, g.imag], rcond=1e-9)[0]
    lam, kap = u[:len(dD)], u[len(dD):len(dD) + n] + 1j * u[len(dD) + n:]
    rest = g - lam @ dD - W2 @ kap
    slope = B @ g
    assert np.abs(rest - slope @ B.conj()).max() < 1e-3 * max(1, np.abs(g).max())              # to 1e-13 at tree level, 2e-4 for the loop; normal part + part along the surface = everything
    A = A - np.einsum("a,aij->ji", lam, GE)
    H = H - np.einsum("a,aij->ij", kap, W3)
    a, b = B @ A @ B.conj().T, B @ H @ B.T
    return np.block([[a.real + b.real, a.imag - b.imag], [-a.imag - b.imag, a.real - b.real]]), slope


def loop2(x, low=1e8, ms=MS, light=1.):
    """-6 K1 as energy: (slope in units of z, d d*, d d) and the change of the three per unit added to every chiral logarithm"""
    D = data()
    s, At, w, S, z = modes()
    g2 = 4 * np.pi / x
    unit, fl = (g2 * MP / 4 / np.pi / ms)**2, (low / ms)**2
    a, v = np.maximum(s * unit * light**2, fl), np.maximum(w * unit, fl)
    r = np.sqrt(s) * light
    L1 = dd(np.log, a) * unit
    zero = s * unit * light**2 < fl
    L1[np.ix_(zero, zero)] = 0
    C = At * r[None, :, None]                                                                  # M+ dM_i in the basis of V
    H = np.einsum("ikl,kl,jlk->ij", C, L1, C, optimize=True)
    U, r0, V = np.linalg.svd(tensors()[0])
    at, H1 = {f: i for i, f in enumerate(D.E)}, np.zeros_like(H)
    for lg, out in ((np.log(a), H), (np.ones(len(a)), H1)):
        X = (V.conj().T * (r0 * light * lg)) @ U.conj().T
        for (p, q, (i, j)), c in D.H4.items():
            t = c * (X[q, p] + (X[p, q] if p != q else 0))
            out[at[i], at[j]] += t
            out[at[j], at[i]] += t
    k = -g2 / 32 / np.pi**2
    d1 = np.einsum("pqij,i->pqj", S, z.conj())
    Lv = dd(np.log, v) * unit
    zv = w * unit < fl
    Lv[np.ix_(zv, zv)] = 0
    Hv = g2 / 16 / np.pi**2 * np.einsum("pqi,pq,qpj->ij", d1, Lv, d1, optimize=True)
    K, g = loop(x, low, ms, True, 0., light)
    X = At.reshape(len(At), -1)
    one = [-6 * k * -2 * t for t in (np.einsum("ikk,k->i", At, r), X @ X.conj().T, H1)]
    return (-6 * g, -6 * K, -6 * (k * H + Hv)), one


def tilt(j):
    """energy sum h_j |z|^2: share of plane j in the pattern of breaking"""
    D = data()
    h = D.h[D.E][:, j]
    return h * np.array([D.z.get(f, 0) for f in D.E], complex).conj(), np.diag(h).astype(complex), np.zeros((len(h),) * 2, complex)


def ours():
    """which of the 310 mass eigenstates feel colour, the weak force or hypercharge"""
    D = data()
    U = np.linalg.svd(tensors()[0])[0]
    return np.abs(U[np.abs(D.P @ D.ours.T).max(1) > 1e-6]).max(0) > 1e-6


@lru_cache(None)
def pieces(x, low=1e8, ms=MS, light=1., only=False):
    z, n = surface()[0], len(surface()[0])
    if only:
        light = np.where(ours(), light, 1.)
    T = extra()
    lo, one = loop2(x, low, ms, light)
    return {k: second(*v) for k, v in {"one": (z.conj(), np.eye(n, dtype=complex), np.zeros((n, n), complex)), "charged": T[1:4], "loop": lo, "log": one, **{f"h{j}": tilt(j) for j in range(3)}}.items()}


def least(M):
    e, V = np.linalg.eigh((M + M.T) / 2)
    n = len(e) // 2
    return e, (V[:n] + 1j * V[n:]).T @ data().B


def pairnum(M):
    d = data().B.conj() @ pairdir()
    return [round(float(u @ M @ u), 2) for u in (np.r_[d.real, d.imag], np.r_[-d.imag, d.real])]


def bend():
    for x in XS:
        p = pieces(x)
        for lab, M in (("equal masses at the start", p["one"][0]), ("the same + one loop", p["one"][0] + p["loop"][0]), ("the same + charge of the dilaton", p["one"][0] + p["charged"][0]), ("all three", p["one"][0] + p["loop"][0] + p["charged"][0])):
            if x != 19. and "loop" not in lab and lab != "all three":
                continue
            e, V = least(M)
            print(f"1/alpha {x:g} {lab}: real directions, lowest {e[:8].round(2).tolist()} highest {e[-1]:.2f}, negative {int((e < 0).sum())} | pair (size, phase) {pairnum(M)} | lowest:", show(V[0]), show(V[2]), show(V[4]))
    print("asymmetry of the matrices:", max(float(np.abs(v[0] - v[0].T).max()) for v in p.values()))


def slope():
    """release the point: d ln X / d ln(time) of the 28 values along the steepest descent on the surface, for all three energies"""
    D = data()
    for x in XS:
        p = pieces(x)
        for lab, k in (("equal masses + loop", ("one", "loop")), ("with the charge of the dilaton", ("one", "loop", "charged"))):
            t = -sum(p[i][1] for i in k)                                                        # - dV/dz along B
            dz = t.conj() @ D.B
            r = {f: 2 * float((dz[i] / D.z[f]).real) for i, f in enumerate(D.E) if f in D.z}
            print(f"1/alpha {x:g} {lab}: relative growth of each size X, lowest and highest", {f: round(r[f], 2) for f in sorted(r, key=r.get)[:4]}, {f: round(r[f], 2) for f in sorted(r, key=r.get)[-6:]}, "| pair", [round(r[f], 2) for f in PAIR], "| sum of X", round(sum(r[f] * abs(D.z[f])**2 for f in r) / sum(abs(w)**2 for w in D.z.values()), 2))
    from scipy.optimize import linprog
    on = [f for f in D.E if f in D.z]
    r = linprog(np.ones(len(on)), A_eq=D.P[on].T, b_eq=-D.P.sum(0) / 12, bounds=(0, None), method="highs")
    print(f"least sum of X that the charges allow with these 28 fields (F not asked): {r.fun:.1f}, now {sum(abs(v)**2 for v in D.z.values()):.1f}; fields on there: {({f: round(float(v), 1) for f, v in zip(on, r.x, strict=True) if v > 1e-7})}")
    # least mean mass over every growth without limit allowed by the charges
    for x in XS:
        m = np.diag(np.eye(len(D.E)) - 6 * loop(x)[0]).real
        on = [i for i, f in enumerate(D.E) if f in D.z]
        a, b = flat([D.E[i] for i in on], m[on]), flat(D.E, m)
        print(f"1/alpha {x:g} least mean m^2 over all combinations of zero charge: the 28 values {a[0]:.2f} {a[1]} | the 50 even fields {b[0]:.2f} {b[1]}")


def margin():
    """how much must change before the lowest sign turns"""
    D = data()

    def low(*t, only=None):
        return least(sum(a * p[k][0] for a, k in t))[0][0]

    def turn(f, a, b):
        from scipy.optimize import brentq
        return brentq(f, a, b) if f(a) * f(b) < 0 else None
    for x in XS:
        p = pieces(x)
        base = [(1, "one"), (1, "loop")]
        n = turn(lambda u, base=base: low(*base, (u, "log")), 0, 40)
        m = turn(lambda u: low((1, "one"), (u, "loop")), 1, 60)
        d = D.B.conj() @ pairdir()
        d = np.r_[d.real, d.imag]
        print(f"1/alpha {x:g}: lowest {low(*base):.2f}; turns if every chiral logarithm grows by", n and round(n, 2), f"(masses {np.exp(n):.0f} times smaller)" if n else "", "| if the loop is", m and round(m, 1), "times larger | pair alone turns at", round(float(-(d @ (p["one"][0] + p["loop"][0]) @ d) / (d @ p["log"][0] @ d)), 2))
    for lab, kw in (("string scale 4e17", {"ms": 4e17}), ("string scale 2e18", {"ms": 2e18}), ("massless loops to 1e5 GeV", {"low": 1e5}), ("massless loops to 1e12 GeV", {"low": 1e12}), ("all masses / 10", {"light": .1}), ("all masses / 100", {"light": .01}), ("all masses / 1e7", {"light": 1e-7})):
        q = pieces(19., **kw)
        M = q["one"][0] + q["loop"][0]
        e, V = least(M)
        print(f"   {lab}: lowest {e[0]:.2f}, negative {int((e < 0).sum())}, pair {pairnum(M)}, lowest made of", show(V[0]), "| with the charge of the dilaton", round(float(least(M + q["charged"][0])[0][0]), 2))
    f = lambda u: (lambda q: least(q["one"][0] + q["loop"][0])[0][0])(pieces(19., light=float(np.exp(-u)), only=True))   # noqa: E731
    print("   only particles that feel our forces made lighter, 1/alpha 19: lowest", {k: round(float(f(np.log(k))), 2) for k in (3, 10, 30, 100, 1e4, 1e7)}, "| their number with mass", int((ours() & (modes()[0] > 1e-16)).sum()))
    # pattern: tree mass 1 - 3 c sum h_j t_j, loop times (1 - c)
    p = pieces(19.)
    for lab, t in (("three equal planes", (1 / 3, 1 / 3, 1 / 3)), ("only the 1/3 plane", (0, 0, 1)), ("only the two 1/6 planes", (.5, .5, 0))):
        f = lambda c, t=t: low((1, "one"), (1 - c, "loop"), *((-3 * c * t[j], f"h{j}") for j in range(3)))   # noqa: E731
        c = turn(f, 0, 1)
        M = p["one"][0] + (1 - (c or 1)) * p["loop"][0] - 3 * (c or 1) * sum(t[j] * p[f"h{j}"][0] for j in range(3))
        print(f"   breaking shared with the sizes, {lab}: lowest sign turns at c =", c and round(c, 2), "| made of", show(least(M)[1][0]))


def payer():
    """W of the hidden sector must carry the charge that the dilaton lacks: W ~ prod z_i^p_i.  Energy sum |z*_i + p_i / z_i|^2 = sum X_i + p_i^2 / X_i + const.  Example p_i = (+-sqrt 3 - 1) X_i"""
    D = data()
    z = surface()[0]
    X = abs(z)**2
    p1 = pieces(19.)
    for s in (1, -1):
        c = s * 3**.5 - 1
        f1 = np.where(X > 0, 1 - c**2, 1.)
        f2 = np.where(X > 0, 2 * c**2 / np.where(X > 0, X, 1), 0)
        M, t = second(z.conj() * f1, np.diag(f1 + X * f2).astype(complex), np.diag(z.conj()**2 * f2))
        e = least(M + p1["loop"][0])[0]
        dz = -(t + p1["loop"][1]).conj() @ D.B
        g = {f: round(2 * float((dz[i] / z[i]).real), 2) for i, f in enumerate(D.E) if f in PAIR}
        q = {f: float(X[i]) for i, f in enumerate(D.E) if f in PAIR}
        u = np.linspace(-min(q.values()) + 1e-3, 40, 400001)                                  # the pair alone grows by the same amount u in both sizes (zero charge)
        E = sum(v + u + (c * v)**2 / (v + u) for v in q.values())
        r = min(q.values()) + float(u[E.argmin()])
        L = lambda v: float(np.exp(2 * np.sqrt(4 * np.pi / 19 * v) / 4 / np.pi))   # noqa: E731
        print(f"paid by the 28 values in proportion, sign {s:+d}: push on each size 1 - p^2 / X^2 = {f1[X > 0][0]:.2f}, lowest second derivative {e[0]:.2f}, relative growth of the pair at first {g}; the pair alone rests at X289 = {r:.1f} (now {min(q.values()):.1f}), length of the direction x {L(r):.2f} (now {L(min(q.values())):.2f})")


def half():
    """the four half-charged pairs without a checked mass: do they meet the free directions?"""
    D = data()
    s, At, *_ = modes()
    V = np.linalg.svd(tensors()[0])
    q = D.P @ D.ours[-1]
    zero = np.flatnonzero(s < 1e-16)
    w = (np.abs(V[2][zero])**2)
    odd = np.abs(w.sum(0))
    print("massless to two values:", len(zero), "| all are treated as massless down to `low`, so the four pairs are already as light as possible")
    A = np.einsum("di,ikl->dkl", D.B, At)
    full = np.array([np.linalg.norm(a)**2 for a in A])
    part = np.array([np.linalg.norm(a[np.ix_(zero, zero)])**2 for a in A])
    cross = np.array([np.linalg.norm(a[:, zero])**2 for a in A])
    print("share of the couplings of each free direction with two massless partners:", (part / full).round(3).tolist(), "| with one at least", (cross / full).round(2).tolist(), "|", round(float(odd.sum())), len(q))


def dilaton():
    D = data()
    s, *_ = modes()
    d4 = next(a for n, a in D.al if n == "D4")
    oct_ = [i for i in range(len(D.P)) if np.abs(d4 @ D.P[i]).max() > .1]
    U, r, V = np.linalg.svd(tensors()[0][np.ix_(oct_, oct_)])
    print("hidden groups:", [n for n, _ in D.al], "| fields that feel SO(8):", len(oct_), "| their masses to two values, in units g sqrt(X):", np.unique(r.round(3)).tolist())
    X = sum(abs(v)**2 for v in D.z.values())
    for x in XS:
        for n, lab in ((3, "three octets light"), (0, "octets heavy")):
            b = 18 - 2 * n
            L = MS * np.exp(-2 * np.pi * x / b)
            print(f"1/alpha {x:g}, {lab}: b = {b}, scale of SO(8) {L:.1e} GeV, L^3 / M_P^2 = {L**3 / MP**2:.1e} GeV | one exponential: F of the dilaton / gravitino = 1 + 2 x 2 pi x / {6} = {1 + 2 * np.pi * x * 2 / 6:.0f}, zero energy needs 1.73")
        print(f"   sum |field|^2 = {X * 4 * np.pi / x / 16 / np.pi**2:.2f} M_P^2, proportional to alpha: d energy / d ln(1/alpha) = -{X * 4 * np.pi / x / 16 / np.pi**2:.2f} gravitino^2 M_P^2, towards weaker coupling")


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    for a in sys.argv[1:]:
        print("==", a)
        globals()[a]()

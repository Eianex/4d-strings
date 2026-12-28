# ruff: noqa: E501, E741
r"""Half turn of ALL the right planes, right momenta in a D-type lattice, left side a piece of a Niemeier lattice: spectrum by enumeration  (task origin-22).

D = 10 - 2k, k = 2 or 3 planes.  Narain lattice = {(w_L; u)}: N Niemeier contains D_(8-2k) = D2 (k = 3) or D4 (k = 2); w_L = projection of N orthogonal to it, u in D_(2k)* of the same class.
g = e(v.w_L) x (-1 on the 2k right directions).  -1 is inner on D_(2k): shift u0 = (1/2^k, 0^k); on the fermions (0^(4-k), 1/2^k).   All is then a lattice with a shift V = (v; u0, s0):
sector a: p = lambda + a V, kept when p.V - a V^2/2 is an integer (Lorentzian products);  E_L = w^2/2 + N - 1,  E_R = (u^2 + r^2)/2 + N - 1/2.
k = 3: g^2 = (-1)^F x shift, group of order 4.   k = 2: g^2 is a pure shift; supersymmetry has to be broken by a second element h (see Model.extra).
"""
import itertools
import sys

import numpy as np
from origin20_energy import coset
from origin21_quarter import basis, niemeier, split

TOL = 1e-6


def dual_classes(n):
    """Representatives of D_n*/D_n: 0, v, s, c."""
    h = np.full(n, .5)
    c = h.copy()
    c[-1] = -.5
    return [np.zeros(n), np.r_[1., np.zeros(n - 1)], h, c]


def dvec(n, cls, sh, top):
    """Vectors of D_n + class + sh with norm <= top."""
    c = dual_classes(n)[cls] + sh
    m = int(np.sqrt(top)) + 2
    r = np.arange(-m, m + 1)
    X = np.zeros((1, 0))
    for i in range(n):
        x = c[i] + r
        x = x[x * x <= top + TOL]
        X = np.c_[np.repeat(X, len(x), 0), np.tile(x, len(X))]
        X = X[(X * X).sum(1) <= top + TOL]
    return X[np.round((X - c).sum(1)).astype(int) % 2 == 0]


class Left:
    """Orthogonal complement of D_m (m = 2 or 4, spanned by orthogonal unit frame f, rows) in a Niemeier lattice; coordinates of the 24-dimensional frame are kept."""

    def __init__(self, B, f):
        self.f, m = f, len(f)
        c = np.round(2 * B @ f.T).astype(int)                          # twice the D_m coordinates
        assert np.abs(2 * B @ f.T - c).max() < TOL
        self.cls = np.where(c[:, 0] % 2 == 0, np.where((c.sum(1) // 2) % 2 == 0, 0, 1), np.where((c.sum(1) - m) % 4 == 0, 2, 3))
        P = np.eye(B.shape[1]) - f.T @ f
        self.rep, seen = [None] * 4, {0: np.zeros(B.shape[1])}
        for x, k in itertools.product(B, range(1)):
            seen.setdefault(self.kind(x), x)
        for a, b in itertools.product(B, B):
            seen.setdefault(self.kind(a + b), a + b)
        assert len(seen) == 4, "classes"
        self.rep = [seen[i] @ P for i in range(4)]
        # vectors of N with D_m part zero:   kernel of the integer map x -> (x.f)
        from origin20_room import pari
        q = pari.matrix(len(B), m, [int(x) for x in c.ravel()]).mattranspose()
        K = np.array([[int(x) for x in col] for col in q.matkerint()])
        self.L = basis(K @ B)
        self.G = self.L @ self.L.T
        assert len(self.L) == 24 - m and abs(np.linalg.det(self.G) - 4) < 1e-3
        self.roots = self.near(np.zeros(B.shape[1]), 2.)
        self.roots = self.roots[(self.roots**2).sum(1) > 1]

    def kind(self, x):
        c = np.round(2 * self.f @ x).astype(int)
        return (0 if c.sum() // 2 % 2 == 0 else 1) if c[0] % 2 == 0 else (2 if (c.sum() - len(c)) % 4 == 0 else 3)

    def near(self, x, top):
        """Vectors of L + x with norm <= top (x in the span of L)."""
        c = np.linalg.solve(self.G, self.L @ x)
        z = coset(self.G, c, top + TOL)
        return z @ self.L


class Model:
    """shifts: list of (left shift, right shift on D_(2k), shift on the fermions); orders."""

    def __init__(self, left, shifts, orders):
        self.left, self.sh, self.ord = left, [tuple(np.asarray(x, float) for x in s) for s in shifts], orders
        self.n = 8 - len(left.f)                                       # 2k
        self.g = np.array([[a[0] @ b[0] - a[1] @ b[1] - a[2] @ b[2] for b in self.sh] for a in self.sh])

    def sector(self, a, lmax=1., rmax=.5, keep=True):
        """States with w^2/2 <= lmax and (u^2 + r^2)/2 <= rmax, level matched up to oscillators:  (w, u, r, boson, E_L - N, E_R - N)."""
        a = np.array(a)
        s = [sum(x * y[i] for x, y in zip(a, self.sh, strict=True)) for i in range(3)]
        out = []
        for c in range(4):
            U = dvec(self.n, c, s[1], 2 * rmax)
            R = [(b, dvec(4, 1 if b else 2, s[2], 2 * rmax)) for b in (1, 0)]
            pairs = [(u, r, b) for b, RR in R for u in U for r in RR if u @ u + r @ r <= 2 * rmax + TOL]
            if not pairs:
                continue
            W = self.left.near(self.left.rep[c] + s[0], 2 * lmax)
            if not len(W):
                continue
            for u, r, b in pairs:
                er = (u @ u + r @ r) / 2 - .5
                el = (W * W).sum(1) / 2 - 1
                d = er - el
                ok = (d > -TOL) & (np.abs(d - np.round(d)) < TOL)
                for w, e in zip(W[ok], el[ok], strict=True):
                    ph = np.array([w @ x[0] - u @ x[1] - r @ x[2] for x in self.sh]) - self.g @ a / 2
                    out.append((w, u, r, b, e, er, ph))
        if keep:
            out = [x for x in out if np.abs(x[6] - np.round(x[6])).max() < TOL]
        return out

    def light(self):
        """All tachyons and massless states: dict sector -> list; the left oscillator of w = 0 counted by its phase (22 or 20 neutral currents)."""
        res = {}
        for a in itertools.product(*(range(o) for o in self.ord)):
            res[a] = [x for x in self.sector(a) if x[5] < TOL]
        return res


def helicity(r):
    return r[0]


def summary(M, verbose=True):
    """Tachyons, massless scalars and chiral fermions."""
    st = M.light()
    tach = {a: sum(x[5] < -TOL for x in s) for a, s in st.items()}
    sca, fer, vec, neu = [], [], [], [0, 0]
    k = M.n // 2
    for a, s in st.items():
        for w, _u, r, b, el, er, _ph in s:
            if abs(er) > TOL:
                continue
            if el < -.5:                                               # w = 0, one left oscillator: neutral under everything
                hel = np.abs(r[:4 - k]).max()
                if b and hel < .5:
                    neu[0] += 1
                elif not b:
                    neu[1] += 1
                continue
            if b:
                (vec if np.abs(r[:4 - k]).max() > .5 else sca).append((a, w))
            elif r[0] > 0:
                fer.append((a, w))
    return {"tachyons": {a: t for a, t in tach.items() if t}, "scalars": sca, "fermions": fer, "roots": len(vec) // (2 if k == 3 else 4), "vec": vec, "neutral": neu}


def anomaly(F):
    """Largest violation of  sum q^3 = c T q^2  and of  T = sum q  (D = 4)."""
    q = np.array([x[1] for x in F])
    if not len(q):
        return 0., 0.
    rng = np.random.default_rng(3)
    P = np.linalg.pinv(q, rcond=1e-9) @ q
    a = rng.normal(size=(6, q.shape[1])) @ P
    T = q.sum(0)
    c3 = ((q @ a.T)**3).sum(0)
    return float(np.abs(c3 - (a @ T) * (a * a).sum(1) / 4).max()), float(np.abs(T).max())


def frames(name, m):
    """Orthogonal unit frames of D_m inside N, one per type of the remaining root system."""
    B, off, cs = niemeier(name)
    N = split(name)
    axes = {i: [off[i] + j for j in cs[i][2]] for i in range(len(N))}
    out = {}
    E = np.eye(off[-1])
    if m == 4:
        cand = [E[a[:4]] for a in axes.values() if len(a) >= 4]
    else:
        G = B @ B.T
        z = coset(G, np.zeros(24), 2 + TOL) @ B
        R = z[(z * z).sum(1) > 1]
        rng = np.random.default_rng(1)
        cand = []
        for _ in range(60):
            p = R[rng.integers(len(R))]
            o = R[np.abs(R @ p) < TOL]
            q = o[rng.integers(len(o))]
            cand.append(np.array([(p + q) / 2, (p - q) / 2]))
    for f in cand:
        try:
            L = Left(B, f)
        except AssertionError as e:
            if "classes" in str(e) or m == 2:
                continue
            raise
        p = L.roots @ L.roots.T
        key = len(L.roots), tuple(np.unique(np.abs(np.round(p)).astype(int).sum(1), return_counts=True)[1]), np.linalg.matrix_rank(L.roots, tol=1e-6) if len(L.roots) else 0
        out.setdefault(key, L)
    return out


def components(R):
    """Simple roots of a root system, grouped."""
    rng = np.random.default_rng(5).normal(size=R.shape[1])
    pos = R[R @ rng > 0]
    key = {tuple(np.round(x, 4)) for x in pos}
    simple = [x for x in pos if not any(tuple(np.round(x - y, 4) + 0.) in key for y in pos if (x @ y) > .5)]
    S = np.array(simple)
    C = np.abs(np.round(S @ S.T)) > .5
    left, out = set(range(len(S))), []
    while left:
        c, new = set(), [left.pop()]
        while new:
            i = new.pop()
            c.add(i)
            for j in list(left):
                if C[i, j]:
                    left.discard(j)
                    new.append(j)
        out.append(S[sorted(c)])
    return out


def highest(S, R):
    """Marks of the highest root of the component with simple roots S."""
    X = R[np.abs(np.linalg.lstsq(S.T, R.T, rcond=None)[0].T @ S - R).max(1) < 1e-6]
    c = np.round(np.linalg.lstsq(S.T, X.T, rcond=None)[0].T).astype(int)
    return c[c.sum(1).argmax()]


def shifts(L, order=4, tries=400, seed=0, values=(0, 1), need=.5):
    """Left shifts v (order v in L) with v.alpha in {0, 1/4, -1/4} mod 1 on every root:  no untwisted scalar.  v = sum over the factors of a cominuscule coweight / 4 + t, t.alpha whole."""
    rng = np.random.default_rng(seed)
    S = components(L.roots)
    allS = np.concatenate(S)
    P = np.linalg.pinv(allS).T                                         # coweights
    choice = []
    i = 0
    for s in S:
        m = highest(s, L.roots)
        choice.append([None] + [i + j for j in np.flatnonzero(m == 1)])
        i += len(s)
    # t: combinations of L / order whose product with every root is whole
    D = np.round(L.L @ allS.T).astype(int)                             # L basis . simple roots
    for _ in range(tries):
        pick = [c[rng.integers(len(c))] for c in choice]
        tgt = np.zeros(len(allS), int)                                 # 4 v.alpha_i mod 4
        for p in pick:
            if p is not None:
                tgt[p] = rng.choice([1, 3])
        # x in Z^22 with x D = tgt mod 4:  v = x L / 4
        x = solve_mod(D.T, tgt, 4, rng)
        if x is not None:
            yield x @ L.L / 4, tgt


def solve_mod(A, b, n, rng):
    """Random solution of A x = b mod n (n = 4), by Smith form with pari."""
    from origin20_room import pari
    m = pari.matrix(A.shape[0], A.shape[1], [int(t) for t in A.ravel()])
    U, V, D = m.matsnf(1)
    U, V, D = (np.array([[int(z) for z in r] for r in M]).T for M in (U, V, D))   # pari iterates over columns
    assert (U @ A @ V == D).all()
    c = U @ b
    y = np.zeros(A.shape[1], int)
    r, k = D.shape
    used = set()
    for i in range(r):
        j = np.flatnonzero(D[i])
        if not len(j):
            if c[i] % n:
                return None
            continue
        j = j[0]
        used.add(j)
        d = D[i, j] % n
        s = [t for t in range(n) if (d * t - c[i]) % n == 0]
        if not s:
            return None
        y[j] = rng.choice(s)
    for j in range(k):
        if j not in used:
            y[j] = rng.integers(n)
    return (V @ y) % n


def factors(R):
    """[(name, simple roots)] of a root system."""
    out = []
    for S in components(R) if len(R) else []:
        m, r = np.abs(np.linalg.lstsq(S.T, R.T, rcond=None)[0].T @ S - R).max(1) < 1e-6, len(S)
        m = int(m.sum())
        if m == r * (r + 1):                                           # along the chain
            C = np.abs(np.round(S @ S.T)).astype(int) - 2 * np.eye(r, dtype=int)
            o = [int(np.argmin(C.sum(1)))]
            while len(o) < r:
                o.append(next(int(j) for j in np.flatnonzero(C[o[-1]]) if int(j) not in o))
            S = S[o]
        out.append((f"A{r}" if m == r * (r + 1) else f"E{r}" if (r, m) in ((6, 72), (7, 126), (8, 240)) else f"D{r}", S))
    return sorted(out, key=lambda x: (x[0][0], -len(x[1])))


def multiplets(F, fac):
    """{(sector, Dynkin labels by factor, U(1) part): multiplicity} of the highest weights."""
    S = np.concatenate([s for _, s in fac]) if fac else np.zeros((0, 24))
    P = np.linalg.pinv(S) @ S if len(S) else np.zeros((24, 24))
    out = {}
    for a, w in F:
        d = np.round(S @ w).astype(int)
        if (d >= 0).all():
            j, lab = 0, []
            for _, s in fac:
                lab.append(tuple(int(x) for x in d[j:j + len(s)]))
                j += len(s)
            k = a, tuple(lab), tuple(np.round(w - w @ P, 4) + 0.)
            out[k] = out.get(k, 0) + 1
    return out


def net(F):
    """Net number of left-handed fermions by weight."""
    c = {}
    for _, w in F:
        k = tuple(np.round(w, 4) + 0.)
        c[k] = c.get(k, 0) + 1
    return {k: n - c.get(tuple(-np.array(k) + 0.), 0) for k, n in c.items() if n > c.get(tuple(-np.array(k) + 0.), 0)}


def half4(L, v):
    u = np.r_[np.full(3, .5), np.zeros(3)]
    return Model(L, [(v, u, np.r_[0, np.full(3, .5)])], [4])


def scan(name, tries=60):
    for key, L in frames(name, 2).items():
        cnt, tot = {}, 0
        for v, _tgt in shifts(L, tries=tries):
            t = 2 * v @ v
            if abs(t - round(t)) > TOL:
                continue
            M = half4(L, v)
            tot += 1
            tc = sum(x[5] < -TOL for x in M.sector((2,)))
            if tc:
                cnt["tachyon"] = cnt.get("tachyon", 0) + 1
                continue
            s = summary(M)
            k = (s["roots"], len(s["scalars"]), len(s["fermions"]), tuple(s["neutral"]), tuple(s["tachyons"].items()), tuple(np.round(anomaly(s["fermions"]), 6)))
            if k not in cnt:
                print(name, key, "v", np.round(v, 4).tolist(), k, flush=True)
            cnt[k] = cnt.get(k, 0) + 1
        print(name, key, "level matched", tot, "tachyon", cnt.get("tachyon", 0), "clean", tot - cnt.get("tachyon", 0), flush=True)


if __name__ == "__main__":
    for nm in sys.argv[2:]:
        scan(nm, int(sys.argv[1]))

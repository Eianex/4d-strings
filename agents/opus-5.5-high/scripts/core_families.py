# ruff: noqa: E501, E741
r"""CORE-7: families from the common element, by an index computed without the stored string engine  (task core-families, R10820-R10839).

Left lattice E8 + E8 + E6 glued to the right E6, right turn (1/6, 1/6, 1/3), generator g = left shift V x turn, and optionally a second left shift U of order 3 (it replaces the left lattice by the neighbour L').
Net number n(p) = left-handed minus right-handed massless fermions of left momentum p.  Only right movers of zero energy contribute, and they are constants R[a, b][c] (c = glue class modulo 3):
    R[0, b][c] = delta(c, 0) x (trace of g^b on the 3 minus on the 3-bar);      T: R[a, a + b][c] = e(q_c) R[a, b][c];      S: R[b, -a][c'] = i s / sqrt(3) sum_c R[a, b][c] e(-c.c'),
    n(p) = 1/6 sum_b R[a, b][c] e(b p.V - a b V^2 / 2),   p in L' + a V, p^2 = 2.
Whole charges: the charge operator W = Y + colour weight + weak weight must be a vector of L' with W.V whole.  W^2 = 2 only inside SU(5) at level 1, so W^2 = 4 is the first case with the Standard Model forces alone.
"""
import functools
import itertools
from collections import Counter, defaultdict

import numpy as np

TOL = 1e-6
e = lambda x: np.exp(2j * np.pi * x)   # noqa: E731
whole = lambda x: np.abs(x - np.round(x)) < 1e-5   # noqa: E731


# ---------------------------------------------------------------- lattices, from coordinates
def e8_vectors(top):
    out = []
    for h in (0., .5):
        m = int(np.sqrt(top)) + 1
        vals = [x + h for x in range(-m, m + 1) if (x + h)**2 <= top + TOL]
        part = [((), 0.)]
        for i in range(8):
            part = [(p + (x,), n + x * x) for p, n in part for x in vals if n + x * x + (7 - i) * h * h <= top + TOL]
        out += [p for p, _ in part if round(sum(p)) % 2 == 0]
    return np.array(out)


E8 = e8_vectors(8)
N8 = (E8 * E8).sum(1)
ROOT8 = E8[np.abs(N8 - 2) < TOL]
assert [int((np.abs(N8 - n) < TOL).sum()) for n in (0, 2, 4, 6, 8)] == [1, 240, 2160, 6720, 17520]
T1 = np.array([1., -1, 0, 0, 0, 0, 0, 0])
T2 = np.array([0., 1, -1, 0, 0, 0, 0, 0])                                                                     # the A2 whose complement is E6
E6 = E8[(np.abs(E8 @ T1) < TOL) & (np.abs(E8 @ T2) < TOL)]
N6 = (E6 * E6).sum(1)
ROOT6 = E6[np.abs(N6 - 2) < TOL]
assert len(ROOT6) == 72
G = np.array([[2., -1], [-1, 2]])
off = lambda x: x - np.linalg.solve(G, np.stack([x @ T1, x @ T2])).T @ np.array([T1, T2])   # noqa: E731
GLUE = [np.zeros(8), off(next(r for r in ROOT8 if round(r @ T1) == 1 and round(r @ T2) == 0))]
GLUE.append(-GLUE[1])
QC = [0, 2 / 3, 2 / 3]


def near(y, top, X, N, R):
    y = np.array(y, float)
    while True:
        m = R @ y
        i = int(m.argmax())
        if m[i] <= 1 + 1e-9:
            break
        y = y - R[i]
    z = X[N <= (np.sqrt(top) + np.linalg.norm(y))**2 + TOL] + y
    return z[(z * z).sum(1) <= top + TOL]


@functools.lru_cache(4096)
def _near(name, key, top):
    y = np.array(key) / 36
    return near(y, top, *((E8, N8, ROOT8) if name == 8 else (E6, N6, ROOT6)))


def vectors(y, c, norm, exact=True):
    """All of (E8 + y1) + (E8 + y2) + (E6 + glue c + y3) with this norm (or up to it)."""
    k = lambda x: tuple((np.round(36 * x) + 0.).tolist())   # noqa: E731
    A, B, C = _near(8, k(y[0]), norm), _near(8, k(y[1]), norm), near(y[2] + GLUE[c], norm, E6, N6, ROOT6)
    na, nb, nc = ((t * t).sum(1) for t in (A, B, C))
    i, j = np.nonzero(na[:, None] + nb <= norm + TOL)
    if not len(i) or not len(C):
        return np.zeros((0, 24))
    s = (na[i] + nb[j])[:, None] + nc - norm
    m, n = np.nonzero(np.abs(s) < TOL if exact else s < TOL)
    return np.c_[A[i[m]], B[j[m]], C[n]]


# ---------------------------------------------------------------- right constants
def right():
    t = (1 / 6, 1 / 6, -1 / 3)
    cc = np.array([[x @ y for y in GLUE] for x in GLUE])
    good = []
    for s in (1, -1):
        R = {(0, b): np.array([sum(e(b * x) - e(-b * x) for x in t), 0, 0]) for b in range(6)}
        ok, grow = True, True
        while grow:
            grow = False
            for (a, b), r in list(R.items()):
                for ab, z in (((a, (a + b) % 6), e(np.array(QC)) * r), ((b, -a % 6), 1j * s / np.sqrt(3) * e(-cc) @ r)):
                    if ab not in R:
                        R[ab] = z
                        grow = True
                    elif np.abs(R[ab] - z).max() > 1e-9:
                        ok = False
        if ok:
            good.append(R)
    return good


# ---------------------------------------------------------------- one string
class Net:
    def __init__(self, V, U=None):
        self.V, self.U = np.asarray(V, float).reshape(3, 8), None if U is None else np.asarray(U, float).reshape(3, 8)
        self.v = self.V.ravel()
        self.V2 = self.v @ self.v
        assert abs(3 * self.V2 - round(3 * self.V2)) < TOL, "level matching"
        if U is not None:
            u = self.U.ravel()
            assert abs(u @ u / 2 - round(u @ u / 2)) < TOL and whole(6 * self.v @ u), "level matching with U"

    def points(self, a, c, norm, exact=True):
        out = []
        for b in range(1 if self.U is None else 3):
            p = vectors(a * self.V + (0 if self.U is None else b * self.U), c, norm, exact)
            if self.U is not None:
                p = p[whole((p - a * self.v) @ self.U.ravel())]
            out.append(p)
        return np.concatenate(out)

    def roots(self):
        p = self.points(0, 0, 2)
        return p[whole(p @ self.v)]

    def operators(self, norm=4):
        """Candidates W: vectors of L' (glue 0) with W.V whole."""
        p = self.points(0, 0, norm)
        return p[whole(p @ self.v)]

    def net(self, R):
        P, n, s = [], [], []
        for a in range(6):
            for c in range(3):
                p = self.points(a, c, 2)
                m = sum(R[a, b][c] * e(b * (p @ self.v) - a * b * self.V2 / 2) for b in range(6)) / 6
                assert np.abs(m.imag).max(initial=0) < 1e-6 and np.abs(m.real - np.round(m.real)).max(initial=0) < 1e-6, "index not whole"
                k = np.round(m.real).astype(int)
                P.append(p[k != 0])
                n.append(k[k != 0])
                s.append(np.full((k != 0).sum(), a))
        self.P, self.n, self.s = np.concatenate(P), np.concatenate(n), np.concatenate(s)
        return self

    def anomaly(self):
        """Largest failure of sum n (p.t)^3 = (T.t) t^2 / 4, T = sum n p: zero T is no anomaly, one T is the Green-Schwarz U(1).  t runs over the 22 left directions."""
        T, out = self.n @ self.P, []
        for t in np.random.default_rng(1).normal(size=(5, 24)):
            t[16:] = off(t[16:])
            out.append(abs((self.n * (self.P @ t)**3).sum() - (T @ t) * (t @ t) / 4))
        self.T2 = float(T @ T)
        return max(out)


# ---------------------------------------------------------------- groups and readings
def comps(R):
    left, out = set(range(len(R))), []
    A = np.round(R @ R.T).astype(int)
    while left:
        st = [left.pop()]
        c = set(st)
        while st:
            i = st.pop()
            for j in np.flatnonzero(A[i]):
                if j in left:
                    left.discard(j)
                    c.add(j)
                    st.append(j)
        out.append(R[sorted(c)])
    return sorted(out, key=len, reverse=True)


def name(R):
    r, n = np.linalg.matrix_rank(R, tol=1e-6), len(R)
    if n == r * (r + 1):
        return f"SU({r + 1})"
    return {(6, 72): "E6", (7, 126): "E7", (8, 240): "E8"}.get((r, n), f"SO({2 * r})" if n == 2 * r * (r - 1) else f"?{r},{n}")


def group(R):
    return " x ".join(name(c) for c in comps(R)) + f" x U(1)^{22 - np.linalg.matrix_rank(R, tol=1e-6) if len(R) else 22}"


commute = lambda R, *S: R[np.all([np.abs(R @ s) < TOL for s in S], axis=0)] if S else R   # noqa: E731


def a2s(R):
    """One A2 (two roots at 120 degrees) for each simple factor of rank > 1."""
    return [np.array([c[0], next(r for r in c if abs(r @ c[0] + 1) < TOL)]) for c in comps(R) if len(c) > 2] if len(R) else []


def a1s(R):
    return [c[0] for c in comps(R)] if len(R) else []


def embeddings(R):
    """Colour and weak forces at levels 1 or 2, one representative of each kind of factor: lists of A2 and of A1."""
    for a in a2s(R):
        R1 = commute(R, *a)
        second = [()] + [(b,) for x in a2s(R1) for b in (x, x[::-1])]
        for b in second:
            A = (a, *b)
            R2 = commute(R1, *(b[0] if b else ()))
            for w in a1s(R2):
                for z in [()] + [(y,) for y in a1s(commute(R2, w))]:
                    yield A, (w, *z)


def readings(S, levels=None, norm=4, choices=None):
    """{(k3, k2, kY): Counter of (net Q, u, d, L, e, net (3,2) with Y = -5/6)} over every W of this norm."""
    Rg, W0, out = S.roots(), S.operators(norm), defaultdict(Counter)
    ex, three = {}, []
    for A, B in choices or embeddings(Rg):
        k3, k2 = len(A), len(B)
        if levels and (k3, k2) not in levels:
            continue
        W = W0[np.all([np.abs(W0 @ x[0] - 1) + np.abs(W0 @ x[1]) < TOL for x in A] + [np.abs(W0 @ y - 1) < TOL for y in B], axis=0)]
        if not len(W) or not len(S.P):
            continue
        d1, d2 = sum(np.round(S.P @ x.T) for x in A).T.astype(int)
        t = sum(np.round(S.P @ y) for y in B).astype(int)
        w = np.round(W @ S.P.T).astype(int)
        assert np.abs(w - W @ S.P.T).max() < 1e-5
        # weights of (3, 2)(1/6) etc.: the top weight of each representation, higher ones at level 2 removed by the alternating sum over the Weyl group
        def mult(l1, l2, m, q):
            tot = 0
            for (x, y, sg) in ((l1, l2, 1), (l1 + 2, l2 - 1, -1), (l1 - 1, l2 + 2, -1), (l1 + 3, l2, 1), (l1, l2 + 3, 1), (l1 + 2, l2 + 2, -1)):
                for tt, st in ((m, 1), (m + 2, -1)):
                    sel = (d1 == x) & (d2 == y) & (t == tt)  # noqa: B023
                    # W of the weight = W of the top plus the pairing of the difference (dx, dy, dt) with W - Y
                    dx, dy, dt = x - l1, y - l2, tt - m
                    shift = (2 * dx + dy) / 3 + dt / 2
                    tot = tot + sg * st * ((w[:, sel] == round(q + shift)) @ S.n[sel])  # noqa: B023
            return tot
        cols = np.array([mult(0, 1, 1, 1), mult(1, 0, 0, 0), mult(1, 0, 0, 1), mult(0, 0, 1, 0), mult(0, 0, 0, 1), mult(0, 1, 1, 0)]).T
        kY = np.round(2 * (norm - 2 * k3 / 3 - k2 / 2), 4)
        for x, W1 in zip(cols, W, strict=False):
            x = tuple(int(y) for y in (x if x[0] >= 0 else -x))
            out[k3, k2, float(kY)][x] += 1
            ex.setdefault((k3, k2, float(kY), x), (A, B, W1))
            if x == (3, 3, 3, 3, 3, 0):
                three.append((k3, k2, float(kY), A, B, W1))
    S.examples, S.three = ex, three
    return out


def residue(S, A, B, W):
    """Net chiral weights under the Standard Model, {(d1, d2, t, W): n}."""
    d1, d2 = sum(np.round(S.P @ x.T) for x in A).T.astype(int)
    t = sum(np.round(S.P @ y) for y in B).astype(int)
    c = Counter()
    for *k, n in zip(d1, d2, t, np.round(S.P @ W).astype(int), S.n, strict=False):
        c[tuple(int(x) for x in k)] += int(n)
    return {k: n for k, n in c.items() if n}


FAMILY = {}
for (d, h, w0) in (((0, 1), 1, 1), ((1, 0), 0, 0), ((1, 0), 0, 1), ((0, 0), 1, 0), ((0, 0), 0, 1)):                 # Q, u, d, L, e by top weight
    col = [(0, 1, 0), (1, -1, -1), (-1, 0, -1)] if d == (0, 1) else [(1, 0, 0), (-1, 1, -1), (0, -1, -1)] if d == (1, 0) else [(0, 0, 0)]
    for x, y, _m in col:
        for z in ((1, 0), (-1, -1)) if h else ((0, 0),):
            m1 = (2 * (x - d[0]) + (y - d[1])) / 3
            assert abs(m1 - round(m1)) < TOL
            for sg in (1, -1):
                k = (sg * x, sg * y, sg * z[0], sg * (w0 + round(m1) + z[1]))
                FAMILY[k] = FAMILY.get(k, 0) + sg
FAMILY = {k: n for k, n in FAMILY.items() if n}


def exact(S, key):
    """The net chiral matter is x[0] families of the Standard Model and nothing else."""
    c, x = residue(S, *S.examples[key]), key[3][0]
    return any(c == {k: s * x * n for k, n in FAMILY.items()} for s in (1, -1))


def families(S, r):
    """{levels: {N: is the net matter exactly N families}}."""
    return {l: {x[0]: exact(S, (*l, x)) for x in sorted(c) if len(set(x[:5])) == 1 and x[0] and not x[5]} for l, c in r.items()}


def show(S, title, **k):
    r = readings(S, **k)
    print(title, "|", group(S.roots()), "| net weights", int(np.abs(S.n).sum() / 2), f"| anomaly {S.anomaly():.0e}, anomalous U(1): {S.T2 > TOL}")
    for l, c in sorted(r.items()):
        print("    levels (3, 2, Y)", l, "net (Q, u, d, L, e, Q')", dict(c.most_common(4)), "of", len(c))
        print("        complete families, and is there nothing else net:", families(S, r)[l], "| net Q values", sorted({x[0] for x in c}))
    return r


SIMPLE = np.array([(np.eye(8)[0] + np.eye(8)[7] - np.eye(8)[1:7].sum(0)) / 2, np.eye(8)[0] + np.eye(8)[1]] + [np.eye(8)[i + 1] - np.eye(8)[i] for i in range(6)])
lab = lambda *m: np.linalg.solve(SIMPLE, np.array(m, float)) / 6   # noqa: E731   products of 6V with the simple roots, Bourbaki order
YY = lab(0, 0, 0, 1, 0, 0, 0, 0)
ZERO = np.zeros(8)


def compare():
    """The stored engine (every state one by one) against the index, weight by weight."""
    import sixth_susy_engine  # noqa: F401  it registers the case "susy6"
    from turn_theorem_spectrum import L8, String
    w = L8.W[int(np.argmax((L8.W * L8.W).sum(1)))] / 6
    S = String("susy6", np.array([w, w, ZERO]))
    ch = [(a, p) for a in range(6) for p, k, r, b, _ in S.sector(a) if not b and r[0] > 0 and not (a == 0 and (r + np.array([-.5, .5, .5, .5]))[1:].sum() > 2.9)]
    # the opposite helicity of a chiral field is its antiparticle: momentum -p, sector -a
    n = Counter()
    for a, p in ch:
        n[a, tuple(np.round(36 * p).astype(int))] += 1
        n[-a % 6, tuple(np.round(-36 * p).astype(int))] -= 1
    N = Net([w, w, ZERO]).net(right()[0])
    m = Counter()
    # the two programs use different coordinates of E6: compare the 16 coordinates of the E8 blocks and the norm of the rest
    for p, k, a in zip(N.P, N.n, N.s, strict=False):
        m[int(a), tuple(np.round(36 * p[:16]).astype(int)), round(float(p[16:] @ p[16:]), 3)] += int(k)
    q = Counter()
    for (a, p), k in n.items():
        q[a, p[:16], round(sum(y * y for y in p[16:]) / 1296, 3)] += k
    q, m = ({x: y for x, y in z.items() if y} for z in (q, m))
    print("stored engine:", len(ch), "chiral fields,", sum(abs(y) for y in q.values()) // 2, "net; index:", sum(abs(y) for y in m.values()) // 2, "; equal weight by weight (up to one global sign):", q == m or q == {x: -y for x, y in m.items()})
    return N


def classes():
    """The elements of E8 with sixth power one: {(order; 36 x lowest norm of g, g^2, g^3): [labels]}."""
    marks, out = (2, 3, 4, 6, 5, 4, 3, 2), defaultdict(list)
    for m in itertools.product(*[range(6 // k + 1) for k in marks]):
        if sum(x * k for x, k in zip(m, marks, strict=False)) <= 6:
            y = lab(*m)
            en = [int(round(36 * min((z @ z) for z in _near(8, tuple((np.round(36 * k * y) + 0.).tolist()), 2.)))) for k in (1, 2, 3)]
            out[next(k for k in (1, 2, 3, 6) if whole(k * SIMPLE @ y).all()), *en].append(m)
    return out


def pairs(R):
    """The five pairs of R2453 (Astra)."""
    C = classes()
    for i, (x, y) in enumerate((((3, 24, 24, 0), (2, 36, 0, 36)), ((6, 30, 24, 18),) * 2, ((6, 24, 24, 36), (2, 36, 0, 36)), ((3, 32, 32, 0), (6, 28, 16, 36)), ((6, 28, 16, 36), (6, 32, 8, 36))), 1):
        for m, n in itertools.product(C[x], C[y]):
            show(Net([lab(*m), lab(*n), ZERO]).net(R), f"pair {i} {x} {m} + {y} {n}")


if __name__ == "__main__":
    RR = right()
    print("right constants: consistent solutions", len(RR))
    show(compare(), "Y + Y")
    pairs(RR[0])

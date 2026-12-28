# ruff: noqa: E501, E741
r"""D = 8, turns of the right plane by 1/4 and 1/6: the complete finite list of families (left lattice, left turn)  (task origin-25).

Lam = II_(18,2) (even parent), g of order n = 4 or 6 on it up to charges, g = i or e(1/6) on the right plane.  Lam_n = the part of Lam where g satisfies the cyclotomic equation Phi_n.
The numbers of tachyons of the turned sectors do not change along the flat directions, so Lam_n can be taken at a special point (report, section 1):
    n = 4:  right plane A1(-1)^2, left C = complement of D6 in a Niemeier lattice, g exchanging the two classes of norm 1/2;     or Lam_4 = U(2)^2, R = complement of D4^2
    n = 6:  right plane A2(-1),   left C = complement of E6, g = -1 on C*/C;                                                    or right plane A2(-2), C = complement of D4 A2
Left turns: every class of Aut(C)/Weyl(C).   Run: python FILE     (prints the families)
"""
import itertools
import pathlib
import pickle
import tempfile

import numpy as np
import origin21_quarter as q
from origin20_energy import lll
from origin20_room import enum, pari

q.GLUE["D24"] = ["1"]
NAMES = ["D24", *q.NAMES]
CARTAN = {"D6": [(0, 1), (1, 2), (2, 3), (3, 4), (3, 5)], "E6": [(0, 1), (1, 2), (2, 3), (3, 4), (2, 5)], "E7": [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (2, 6)], "D4": [(0, 1), (1, 2), (1, 3)], "A2": [(0, 1)]}


def both(w):
    return np.r_[w, -w]


def cartan(t):
    n = int(t[1:])
    C = 2 * np.eye(n, dtype=int)
    for i, j in CARTAN[t]:
        C[i, j] = C[j, i] = -1
    return C


def embed(R, t):
    """Simple roots of a subsystem t among the roots R."""
    ip, C = np.round(R @ R.T).astype(int), cartan(t)

    def go(s):
        if len(s) == len(C):
            return s
        for x in np.flatnonzero((ip[:, s] == C[len(s), :len(s)]).all(1)) if s else range(len(R)):
            r = go([*s, int(x)])
            if r:
                return r
        return None
    s = go([])
    return None if s is None else R[s]


def holds(t, m):
    """Does the irreducible system t contain m?"""
    a, n, b, k = t[0], int(t[1:]), m[0], int(m[1:])
    if b == "A":
        return n >= k
    if b == "D":
        return (a == "D" and n >= k) or (a == "E" and n > k)
    return a == "E" and n >= k


def comps(R):
    """Connected components of a root set (lists of indices)."""
    A, left, out = np.abs(R @ R.T) > .5, set(range(len(R))), []
    while left:
        s = {left.pop()}
        new = set(s)
        while new:
            new = set(np.flatnonzero(A[list(new)].any(0)).tolist()) & left
            left -= new
            s |= new
        out.append(sorted(s))
    return out


def rtype(n, r):
    """Name of a simply laced irreducible system with n roots and rank r."""
    if n == r * (r + 1):
        return f"A{r}"
    if n == 2 * r * (r - 1):
        return f"D{r}"
    return {(72, 6): "E6", (126, 7): "E7", (240, 8): "E8"}[n, r]


def simple(R):
    rho = np.random.default_rng(5).normal(size=R.shape[1])
    P = R[R @ rho > 0]
    S = [a for a in P if not (np.abs(np.round(P @ a) - 1) < .1).any() or not any(((P - (a - b)) ** 2).sum(1).min() < 1e-9 for b in P[np.round(P @ a) == 1])]
    return np.array(S), P


class Left:
    """Positive definite even lattice C with its roots, simple roots and complement."""

    def __init__(self, C, M, name):
        self.name, self.M = name, M
        T = lll(C @ C.T)
        self.C = C = T @ C
        self.G = np.round(C @ C.T)
        self.det = round(np.linalg.det(self.G))
        self.dual = np.linalg.solve(self.G, C)
        w = both(enum(self.G, 2.1)) @ C
        self.R = w
        self.comp = [w[c] for c in comps(w)] if len(w) else []
        self.S, self.typ = [], []
        for c in self.comp:
            s, _ = simple(c)
            self.S.append(s)
            self.typ.append(rtype(len(c), len(s)))
        o = np.argsort(self.typ, kind="stable")
        self.S, self.typ, self.comp = [self.S[i] for i in o], [self.typ[i] for i in o], [self.comp[i] for i in o]
        self.Sall = np.concatenate(self.S) if self.S else np.zeros((0, C.shape[1]))
        self.rank = len(C)
        self.u = self.rank - len(self.Sall)
        if self.u:                                                      # vectors of C orthogonal to the roots
            K = pari.matkerint(pari.matrix(len(self.Sall), self.rank, [int(x) for x in np.round(self.Sall @ C.T).astype(int).ravel()]))
            U = np.array([[int(x) for x in r] for r in K]) @ C
            self.U = lll(U @ U.T) @ U
        else:
            self.U = np.zeros((0, C.shape[1]))

    def label(self):
        t = "".join(f"{x}^{self.typ.count(x)} " if self.typ.count(x) > 1 else x + " " for x in dict.fromkeys(self.typ))
        return t + (f"U1^{self.u}" if self.u else "")

    def autos(self):
        """Aut(C)/Weyl(C) as integer matrices in the basis C (rows: c -> c T); every element permutes the simple roots."""
        frame = np.r_[self.Sall, self.U]
        inv = np.linalg.pinv(frame)
        off = np.r_[0, np.cumsum([len(s) for s in self.S])]
        dia = [diagram(s) for s in self.S]
        opts = []
        idx = list(range(len(self.S)))
        us = [np.zeros((0, 0))]
        if self.u:
            g = np.round(self.U @ self.U.T)
            v = both(enum(g, g.diagonal().max() + .1))
            us = [np.array(c) for c in itertools.product(v, repeat=self.u) if np.abs(np.array(c) @ g @ np.array(c).T - g).max() < 1e-6]
        out = {}
        for p in itertools.permutations(idx):
            if any(self.typ[i] != self.typ[p[i]] for i in idx):
                continue
            iso = [isos(self.S[i], self.S[p[i]], dia[p[i]]) for i in idx]
            opts.append((p, iso))
        for p, iso in opts:
            for ch in itertools.product(*iso):
                im = np.zeros_like(self.Sall)
                for i in idx:
                    im[off[i]:off[i + 1]] = self.S[p[i]][list(ch[i])]
                for u in us:
                    T = inv @ np.r_[im, u @ self.U if self.u else self.U]
                    c = self.dual @ (self.C @ T).T
                    if np.abs(c - np.round(c)).max() < 1e-6:
                        m = np.round(c.T).astype(int)
                        out[m.tobytes()] = m
        return list(out.values())


def diagram(S):
    """Automorphisms of the diagram of S as index lists."""
    ip = np.round(S @ S.T).astype(int)
    n, out = len(S), []

    def go(s):
        if len(s) == n:
            out.append(tuple(s))
            return
        k = len(s)
        for x in range(n):
            if x not in s and all(ip[x, s[j]] == ip[k, j] for j in range(k)):
                go([*s, x])
    go([])
    return out


def isos(A, B, dia):
    a, b, n = np.round(A @ A.T).astype(int), np.round(B @ B.T).astype(int), len(A)

    def go(s):
        if len(s) == n:
            return s
        k = len(s)
        for x in range(n):
            if x not in s and all(b[x, s[j]] == a[k, j] for j in range(k)):
                r = go([*s, x])
                if r:
                    return r
        return None
    s = go([])
    return [tuple(d[i] for i in s) for d in dia]


def key(m):
    return np.asarray(m, int).tobytes()


def order(m, top=48):
    x, k = m.copy(), 1
    while not (x == np.eye(len(m), dtype=int)).all():
        x, k = x @ m, k + 1
        if k > top:
            return None
    return k


def classes(L, autos):
    """Conjugacy classes of Aut(C)/Weyl(C), the group given as the list of its elements."""
    left, out = {key(m): m for m in autos}, []
    inv = [np.round(np.linalg.inv(m)).astype(int) for m in autos]
    while left:
        m = next(iter(left.values()))
        n = 0
        for a, b in zip(autos, inv, strict=True):
            n += left.pop(key(a @ m @ b), None) is not None
        out.append((m, n))
    return out


def lefts(Ms):
    """Every complement of the root system M1 + M2 + .. (primitive) in a Niemeier lattice, one for each type (kept in the temporary directory)."""
    f = pathlib.Path(tempfile.gettempdir()) / "origin-25" / f"{'_'.join(Ms)}.pkl"
    if f.exists():
        return pickle.loads(f.read_bytes())
    if Ms == ["E7+"]:
        out = five()
        f.parent.mkdir(exist_ok=True)
        f.write_bytes(pickle.dumps(out))
        return out
    seen = {}
    for nm in NAMES:
        B, off, cs = q.niemeier(nm)
        w = both(enum(B @ B.T, 2.1)) @ B

        def go(R, ms, acc):
            if not ms:
                yield np.concatenate(acc)
                return
            for c in [R[c] for c in comps(R)] if len(R) else []:
                if not holds(rtype(len(c), np.linalg.matrix_rank(c, 1e-6)), ms[0]):
                    continue
                e = embed(simple(c)[0], ms[0])
                yield from go(R[np.abs(R @ e.T).max(1) < 1e-6], ms[1:], [*acc, e])
        for m in go(w, Ms, []):
            K = pari.matkerint(pari.matrix(len(m), 24, [int(x) for x in np.round(m @ B.T).astype(int).ravel()]))
            C = np.array([[int(x) for x in r] for r in K]) @ B
            L = Left(C, m, nm)
            if L.det != round(np.linalg.det(m @ m.T)):
                continue                                                # M not primitive
            n4 = np.bincount(np.round(np.einsum("ij,jk,ik->i", w4 := enum(L.G, 6.1), L.G, w4)).astype(int)).tobytes()
            k = (L.label(), n4)
            if k not in seen:
                seen[k] = L
    f.parent.mkdir(exist_ok=True)
    f.write_bytes(pickle.dumps(list(seen.values())))
    return list(seen.values())


def five():
    """Even lattices of rank 16 and determinant 5 (Lam_5 = the form of A4 with signature (2, 2)): complements of Y = E7 + <10> + glue, rank 8, determinant 5, in a Niemeier lattice."""
    seen = {}
    for nm in NAMES:
        if "E8" not in nm and "E7" not in nm:
            continue
        B, _, _ = q.niemeier(nm)
        w2 = both(enum(B @ B.T, 2.1)) @ B
        w4 = both(enum(B @ B.T, 4.1)) @ B
        w4 = w4[np.abs((w4 * w4).sum(1) - 4) < .1]
        for c in comps(w2):
            if rtype(len(c), np.linalg.matrix_rank(w2[c], 1e-6)) not in ("E7", "E8"):
                continue
            e = embed(simple(w2[c])[0], "E7")
            e = embed(w2[c], "E7") if e is None else e
            y = w4 @ np.linalg.pinv(e) @ e
            k = np.abs((y * y).sum(1) - 1.5) < 1e-6
            z, y = w4[k], y[k]
            z = z[np.abs(y - y[0]).max(1) < 1e-6]                      # one weight of the 56 (Weyl group of E7)
            done = set()
            for x in z:
                M = np.r_[e, [x]]
                o = w2[np.abs(w2 @ M.T).max(1) < 1e-6]
                t = tuple(sorted(rtype(len(j), np.linalg.matrix_rank(o[j], 1e-6)) for j in comps(o)))
                if t in done:
                    continue
                done.add(t)
                K = pari.matkerint(pari.matrix(8, 24, [int(x) for x in np.round(M @ B.T).astype(int).ravel()]))
                L = Left(np.array([[int(x) for x in r] for r in K]) @ B, M, nm)
                assert L.det == 5
                seen.setdefault((L.label(), len(enum(L.G, 4.1))), L)
    return list(seen.values())


def action(L, m):
    """Matrix of the turn on C*/C in the basis of the Smith form, with the orders."""
    # c -> c T on the basis of C: C T = m C.  On the dual basis: dual T = m^-T dual
    md = np.round(np.linalg.inv(m).T).astype(int)
    G = L.G.astype(int)
    P = pari.matsnf(pari.matrix(L.rank, L.rank, [int(x) for x in G.ravel()]), 1)
    V = np.array([[int(x) for x in r] for r in P[1]]).T                # U G V = D:  row x of dual coordinates is in C iff x = y G ; x V = y U^-1 D
    D = np.array([int(P[2][i, i]) for i in range(L.rank)])
    Vi = np.round(np.linalg.inv(V)).astype(int)
    A = Vi @ md @ V                                                   # z = x V -> z' = z Vi md V, z modulo D
    k = np.flatnonzero(np.abs(D) > 1)
    d = np.abs(D[k])
    g = (Vi @ L.dual)[k]                                              # generators
    return A[np.ix_(k, k)] % d, d, g


def elements(d):
    return np.array(list(itertools.product(*[range(x) for x in d])))


def norms(z, g):
    x = z @ g
    return np.round((x * x).sum(1) % 2, 6) % 2


def right_action(L, m, kind):
    A, d, g = action(L, m)
    z = elements(d)
    im = (z @ A) % d
    n = norms(z, g)
    if kind == "quarter":                                              # exchange of the two classes of norm 1/2
        h = np.flatnonzero(np.abs(n - .5) < 1e-6)
        assert len(h) == 2 and len(z) == 4, (L.label(), n)
        return (im[h[0]] == z[h[1]]).all()
    if kind in ("third", "fifth"):                                                # with (-1)^F in the group
        return (im == z).all()
    if kind == "sixth":
        return ((im + z) % d == 0).all()
    if kind == "quarter2":                                             # like i on Z[i]^2/2 with the form of U(2)^2
        if len(z) != 16 or not (d == 2).all() or np.abs(n - np.round(n)).max() > 1e-6:
            return False
        return model(z, im, np.round(n).astype(int))
    if kind == "sixth2":                                               # order 3 on the four classes at 2, -1 at 3
        two = (z * 2 % d == 0).all(1)
        thr = (z * 3 % d == 0).all(1)
        assert two.sum() == 4 and thr.sum() == 3
        return ((im[thr] + z[thr]) % d == 0).all() and not (im[two] == z[two]).all(1)[1:].any()
    raise ValueError(kind)


def model(z, im, n):
    """Is (F_2^4, map, form n mod 2) the one of i on K/2, K = U + U with a structure of Gaussian lattice (form of K(2)* : x^2/2 mod 2)?"""
    # K = II_(2,2) = Z[i] x + Z[i] y, x.x = y.y = 0, x.y = 1, x.iy = 0:  norm(a, b) = 2 Re(a conj(b));  classes of K(2)*: norm/2 = Re(a conj b)
    code = {tuple(v): k for k, v in enumerate(z.tolist())}
    im = [code[tuple(v)] for v in im.tolist()]
    add = [[code[tuple((np.array(a) + b) % 2)] for b in z.tolist()] for a in z.tolist()]
    e = list(itertools.product((0, 1), repeat=4))                      # a = e0 + i e1, b = e2 + i e3
    nn = {v: (v[0] * v[2] + v[1] * v[3]) % 2 for v in e}
    for a in range(16):
        for b in range(16):
            gen = [a, im[a], b, im[b]]
            img = {}
            for v in e:
                s = code[(0,) * 4]
                for k in range(4):
                    if v[k]:
                        s = add[s][gen[k]]
                img[v] = s
            if len(set(img.values())) == 16 and all((n[img[v]] - nn[v]) % 2 == 0 for v in e):
                return True
    return False


FAM = {"fifth": (["E7+"], 5), "third": (["E6"], 3), "quarter": (["D6"], 4), "quarter2": (["D4", "D4"], 4), "sixth": (["E6"], 6), "sixth2": (["D4", "A2"], 6)}


def families(kind):
    """(left lattice, turn in the basis C, size of its class) for every allowed class."""
    Ms, n = FAM[kind]
    for L in lefts(Ms):
        au = L.autos()
        cl = classes(L, au)
        ok = []
        for m, z in cl:
            if n % order(m) == 0 and right_action(L, m, kind):
                ok.append((m, z))
        yield L, len(au), len(cl), ok


if __name__ == "__main__":
    import sys
    for kind in sys.argv[1:] or FAM:
        for L, a, c, ok in families(kind):
            print(kind, L.name, "|", L.label(), "det", L.det, "| Aut/Weyl", a, "classes", c, "allowed", len(ok), [(order(m), int(np.trace(m))) for m, _ in ok], flush=True)

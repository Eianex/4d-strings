# ruff: noqa: E501
r"""Massless spectrum of the a2cubed models, second route (task lr-check). Own code, nothing imported from other a2cubed files.

1. Lambda0 = left lattice L* glued to three right A2 planes, times D4 u C for the right fermions r: odd unimodular, signature (22, 10).
   Physical momenta are v + Lambda0 with v = (0; 0; 1, 0, 0, 0).
2. theta^4 and phi are pure shifts (a right rotation by 1/3 is conjugate to a shift by (a1 + a2)/3 inside SU(3)). The Z3 x Z3 orbifold is
   again one lattice Lambda: 9 cosets, one free choice mod 3 (the torsion). No sum over sectors is left.
3. T = theta^3 is one involution N = (nu; swap a1 <-> a2 in planes 1, 2) with a shift. T is of order 2 on Lambda, and Lambda/Lambda0 has odd
   order, so its action is fixed by the one on Lambda0. Twisted momenta: proj(v + Lambda) + U, levels from L0 - Lbar0 integral.
Coordinates: 22 simple-root + 6 simple-root + 4 orthonormal, integers over D. Models: data files named in `definition`.
"""

import json
from collections import defaultdict

import numpy as np

D = 864
A2 = np.array([[2, -1], [-1, 2]])
RK = {"6": 6, "2": 2}
ONE = {"2": np.array([288, 144]) * 2, "6": np.array([4, 3, 5, 6, 4, 2]) * 288}
NORM3 = {"2": 2, "6": 4}


def cartan(k):
    if k == "2":
        return A2.copy()
    c = 2 * np.eye(6, dtype=int)
    for i, j in [(0, 2), (1, 3), (2, 3), (3, 4), (4, 5)]:
        c[i, j] = c[j, i] = -1
    return c


def hnf(rows):
    m = [[int(x) for x in r] for r in rows if any(r)]
    out, c = [], 0
    while m:
        z = [r for r in m if r[c]]
        while len(z) > 1:
            p = min(z, key=lambda r: abs(r[c]))
            for r in z:
                if r is not p:
                    k = r[c] // p[c]
                    for j in range(c, len(r)):
                        r[j] -= k * p[j]
            z = [r for r in z if r[c]]
        if z:
            out.append(z[0])
            m = [r for r in m if r is not z[0]]
        m = [r for r in m if any(r)]
        c += 1
    for i in range(len(out)):  # reduce above the pivots
        c = next(j for j, x in enumerate(out[i]) if x)
        for r in out[:i]:
            k = r[c] // out[i][c]
            for j in range(c, len(r)):
                r[j] -= k * out[i][j]
    return np.array(out, dtype=np.int64)


def short(gram, off, bound):
    """x in Z^n + off/D with norm <= bound (floats), returned as integers over D."""
    n = len(gram)
    ch = np.linalg.cholesky(gram).T
    res = []

    def go(i, x, room):
        if i < 0:
            res.append(list(x))
            return
        t = sum(ch[i, j] * x[j] for j in range(i + 1, n)) / ch[i, i]
        w = max(room, 0) ** 0.5 / ch[i, i]
        k = int(np.ceil(-w - t - off[i] / D - 1e-9))
        while k + off[i] / D <= w - t + 1e-9:
            x[i] = k + off[i] / D
            go(i - 1, x, room - (ch[i, i] * (x[i] + t)) ** 2)
            k += 1
        x[i] = 0

    go(n - 1, [0.0] * n, bound + 1e-9)
    return np.round(np.array(res).reshape(-1, n) * D).astype(np.int64)


class Engine:
    def __init__(self, case, h, s, order=0, torsion=0):
        self.kinds = case["blocks"]
        ends = np.cumsum([0] + [RK[k] for k in self.kinds])
        self.at = [slice(int(a), int(b)) for a, b in zip(ends[:-1], ends[1:], strict=True)]
        self.gl, self.nu = np.zeros((22, 22), int), np.zeros((22, 22), int)
        for i, k in enumerate(self.kinds):
            self.gl[self.at[i], self.at[i]] = cartan(k)
            e = np.eye(RK[k], dtype=int)
            assert case["sign"][i] == 1 or k == "2"
            self.nu[self.at[i], self.at[case["perm"][i]]] = e if case["sign"][i] == 1 else e[::-1]
        self.case = case
        self.det22 = 3 ** sum(1 for _ in self.kinds)  # determinant of the root blocks
        self.met = np.zeros((32, 32), np.int64)
        self.met[:22, :22] = self.gl
        for i in range(3):
            self.met[22 + 2 * i : 24 + 2 * i, 22 + 2 * i : 24 + 2 * i] = -A2
        self.met[28:, 28:] = -np.eye(4, dtype=int)
        self.N = np.eye(32, dtype=int)
        self.N[:22, :22] = self.nu
        for i in (0, 1):
            self.N[22 + 2 * i : 24 + 2 * i, 22 + 2 * i : 24 + 2 * i] = [[0, 1], [1, 0]]
        self.start(order)
        t, q = D // 3, D // 4
        self.UA = np.concatenate([4 * np.array(h) * (D // 432), [-t] * 4, [t] * 2, np.array([0, 4, 4, -8]) * (D // 6)])
        self.UB = np.concatenate([np.array(s) * (D // 432), [t] * 2, [-t] * 2, [0] * 2, [0, t, -t, 0]])
        self.UT = np.concatenate([3 * np.array(h) * (D // 432), [-q] * 4, [0] * 2, np.array([0, 3, 3, -6]) * (D // 6)])
        self.v = np.array([0] * 28 + [D, 0, 0, 0])
        self.extend(torsion)
        self.fix()

    def ip(self, a, b):
        x = np.asarray(a) @ self.met @ np.asarray(b).T
        return x  # over D^2

    def start(self, order):
        """Lambda0: classes of L*/L paired with the classes of the three planes."""
        nb = len(self.kinds)
        code = np.array(self.case["code"], int).reshape(-1, nb)
        f = np.array([NORM3[k] for k in self.kinds])
        self.chk = code * f % 3
        words = np.array(np.meshgrid(*[range(3)] * nb, indexing="ij"), dtype=np.int8).reshape(nb, -1).T if nb <= 11 else None
        words = words[~((words @ self.chk.T.astype(np.int8)) % 3).any(1)].astype(int)
        w22 = lambda c: np.concatenate([x * ONE[k] for x, k in zip(c, self.kinds, strict=True)])  # noqa: E731
        dot = lambda a, b: int(round(3 * (w22(a) @ self.gl @ w22(b)) / D**2))  # noqa: E731
        cols = np.array(code)
        # representatives of the 27 classes: pairing with a generating set of L*
        gens = []
        span = {(0,) * nb}
        for w in words:
            if tuple(w) not in span:
                gens.append(w)
                span |= {tuple((np.array(x) + k * w) % 3) for x in span for k in (1, 2)}
        key = lambda c: tuple(dot(g, c) % 3 for g in gens)  # noqa: E731
        reps = {}
        for w in words:
            reps.setdefault(key(w), w)
        assert len(reps) == 27
        nuc = lambda c: self.classes(w22(c) @ self.nu)  # noqa: E731
        iso = [c for k, c in reps.items() if any(k) and dot(c, c) % 6 == 2]
        neg = [c for c in iso if key(nuc(c)) == key(-c)]
        pos = [c for c in iso if key(nuc(c)) == key(c)]
        assert len(neg) == 4 and len(pos) == 2
        r1 = neg[0]
        r2 = next(c for c in neg if dot(c, r1) % 3 == 0)
        self.r = [w22(c) for c in ((r1, r2, pos[0]) if order == 0 else (r2, r1, pos[0]))]
        g = [np.concatenate([D * e, np.zeros(10, int)]) for e in np.eye(22, dtype=int)]
        g += [np.concatenate([w22(c), np.zeros(10, int)]) for c in cols]
        for i, x in enumerate(self.r):
            z = np.concatenate([x, np.zeros(10, int)])
            z[22 + 2 * i : 24 + 2 * i] = ONE["2"]
            g.append(z)
        for i in range(6):
            z = np.zeros(32, int)
            z[22 + i] = D
            g.append(z)
        for r in ([2, 0, 0, 0], [1, 1, 0, 0], [1, 0, 1, 0], [1, 0, 0, 1], [1, 1, 1, -1]):
            z = np.zeros(32, int)
            z[28:] = np.array(r) * D // (2 if r == [1, 1, 1, -1] else 1)
            g.append(z)
        self.L0 = hnf(g)
        self.unimodular(self.L0)

    def classes(self, p):
        """Glue class of every block of a weight vector."""
        out = []
        for i, k in enumerate(self.kinds):
            x = p[self.at[i]]
            out.append(next(c for c in range(3) if not ((x - c * ONE[k]) % D).any()))
        return np.array(out)

    def unimodular(self, b):
        g = self.ip(b, b)
        assert len(b) == 32 and not (g % D**2).any()
        det = [abs(int(x)) for x in np.diag(b)]
        assert all(det)
        num = 1
        for x in det:
            num *= x
        assert num * num * 3**3 * self.det22 == D**64, "not unimodular"

    def Q(self, x):
        """v.x + x^2/2 mod 1, over 2 D^2: zero for integral spin with the right statistics."""
        return int(2 * self.ip(self.v, x) + self.ip(x, x)) % (2 * D * D)

    def extend(self, torsion):
        d2 = D * D
        a = np.stack([self.ip(self.L0, self.UA), self.ip(self.L0, self.UB)], 1)
        assert not (3 * a % d2).any(), "shifts are not of order 3"
        a = a * 3 // d2 % 3
        # M0: kernel of a mod 3
        piv, rows, rest = [], self.L0.astype(object), []
        k = [i for i in range(32) if a[i, 0]]
        i0 = k[0]
        b0 = rows[i0] * (1 if a[i0, 0] == 1 else -1)
        v0 = a[i0] * (1 if a[i0, 0] == 1 else -1) % 3
        ro = [(rows[i] - a[i, 0] * b0, (a[i] - a[i, 0] * v0) % 3) for i in range(32) if i != i0]
        j0 = next(j for j, x in enumerate(ro) if x[1][1])
        c0, w0 = ro[j0]
        if w0[1] == 2:
            c0, w0 = -c0, -w0 % 3
        b0, v0 = b0 - v0[1] * c0, np.array([1, 0])  # dual vectors: b0 -> (1,0)/3, c0 -> (0,1)/3
        rest = [x - y[1] * c0 for j, (x, y) in enumerate(ro) if j != j0]
        m0 = [*rest, 3 * b0, 3 * c0]
        del piv
        chk = [(int(self.ip(x, self.UA)) % d2, int(self.ip(x, self.UB)) % d2) for x in m0]
        assert set(chk) == {(0, 0)}
        sols = []
        lam = [i * b0 + j * c0 for i in range(3) for j in range(3)]
        for x in lam:
            xa = (self.UA + x).astype(np.int64)
            if self.Q(xa):
                continue
            for y in lam:
                xb = (self.UB + y).astype(np.int64)
                if self.Q(xb) == 0 and int(self.ip(xa, xb)) % d2 == 0:
                    sols.append((xa, xb))
        assert len(sols) == 3, len(sols)
        self.xa, self.xb = sols[torsion]
        self.L = hnf([*m0, self.xa, self.xb])
        self.unimodular(self.L)
        assert all(self.Q(x) == 0 for x in self.L)
        t = self.ip(self.L @ self.N, self.L)
        assert not (t % d2).any(), "N does not act"

    def fix(self):
        b = self.L
        # fixed sublattice = dual of the projection
        pr = hnf(b @ (np.eye(32, dtype=int) + self.N))  # 2 x projection
        g = self.ip(pr, pr) / D**2 / 4
        f = np.linalg.inv(g) @ (pr / 2)
        self.F = np.round(f).astype(np.int64)
        assert np.abs(f - self.F).max() < 1e-4 and self.member(self.F, self.L).all()
        self.n = 22 - round(np.trace((np.eye(22) + self.nu) / 2))
        d = 2.0 ** (self.n + 2) / np.linalg.det(self.ip(self.F, self.F) / D**2)
        self.d = round(abs(d) ** 0.5)
        assert abs(self.d**2 - abs(d)) < 1e-6
        self.U = 3 * self.UT
        w = self.ip(self.F, 2 * self.U)
        assert not (w % D**2).any(), "T is not of order 2"
        self.detF = round(1 / abs(d) * 2 ** (self.n + 2))

    def member(self, x, basis):
        return ~(self.ip(x, basis) % (D * D)).any(1)

    # ------------------------------------------------------------ enumeration
    def merge(self, lists, bound):
        """lists of (vectors (k, 22), norms, classes, checks): all sums below the bound that satisfy the ternary checks."""
        lists = sorted(lists, key=lambda t: len(t[0]))
        low = [t[1].min() if len(t[1]) else 99 for t in lists]
        ix, nn, cc = np.zeros((1, 0), np.int32), np.zeros(1), np.zeros((1, lists[0][2].shape[1]), np.int8)
        for i, (_, y, c) in enumerate(lists):
            o = np.argsort(y, kind="stable")
            k = np.searchsorted(y[o], bound + 1e-7 - sum(low[i + 1 :]) - nn, side="right")
            a = np.repeat(np.arange(len(nn)), k)
            b = o[np.arange(len(a)) - np.repeat(np.cumsum(k) - k, k)]
            assert len(a) < 400000
            ix = np.hstack([ix[a], b[:, None].astype(np.int32)])
            nn, cc = nn[a] + y[b], (cc[a] + c[b]) % 3
            if i == len(lists) - 1:
                ix = ix[~cc.any(1)]
        out = np.zeros((len(ix), 22), np.int64)
        for i, (x, _, _) in enumerate(lists):
            out += x[ix[:, i]]
        return out

    def left(self, a, bound, proj):
        """L* + a (or its projection) with norm <= bound; the checks only prune, `member` decides."""
        lists, perm = [], self.case["perm"]
        for i, k in enumerate(self.kinds):
            if proj and perm[i] < i:
                continue
            c = cartan(k)
            if proj and perm[i] == i and self.case["sign"][i] == -1:
                assert a[self.at[i]][0] == a[self.at[i]][1]
                t = int(a[self.at[i]][0])
                x = np.array([[y, y] for y in range(t % (D // 2) - 6 * D, 6 * D, D // 2) if 2 * y * y <= (bound + 1e-9) * D * D]).reshape(-1, 2)
                cl = np.zeros(len(x), int)
                chk = np.zeros((len(x), len(self.chk)), int)
            else:
                m = 2 if proj and perm[i] != i else 1
                xs = [short(c, (m * a[self.at[i]] + j * ONE[k]) % D, bound * m) for j in range(3)]
                x, cl = np.vstack(xs), np.repeat(range(3), [len(y) for y in xs])
                chk = np.outer(cl, self.chk[:, i]) % 3
            z = np.zeros((len(x), 22), np.int64)
            z[:, self.at[i]] = x
            if proj and perm[i] != i:
                z = z @ (np.eye(22, dtype=int) + self.nu)
                assert not (z % 2).any()
                z //= 2
            nrm = np.einsum("ni,ij,nj->n", z, self.gl, z) / D**2
            if proj:
                chk = chk * 0
            lists.append((z, nrm, chk))
        return self.merge(lists, bound)

    def right(self, u, bound, tw):
        """(pR, r) with pR^2 + r^2 = bound."""
        pl = []
        for i in range(3):
            a = u[22 + 2 * i : 24 + 2 * i]
            if tw and i < 2:
                x = [[y, y] for y in range(int(a[0]) % (D // 2) - 4 * D, 4 * D, D // 2)]
            else:
                x = np.vstack([short(A2, (a + j * ONE["2"]) % D, bound) for j in range(3)]).tolist()
            pl.append([(y, 2 * (y[0] ** 2 + y[1] ** 2 - y[0] * y[1])) for y in x])
        fer = []
        for half in (0, D // 2):
            for k in np.ndindex(7, 7, 7, 7):
                r = np.array(k) * D - 3 * D + half + u[28:] % D  # the class is decided by `member`
                if r @ r <= bound * D * D + 1:
                    fer.append((r.tolist(), int(r @ r)))
        want, out = round(bound * D * D), []
        for x, a in pl[0]:
            for y, b in pl[1]:
                for z, c in pl[2]:
                    for r, e in fer:
                        if a + b + c + e == want:
                            out.append([*x, *y, *z, *r])
        return np.array(out, dtype=np.int64).reshape(-1, 10)

    def spectrum(self):
        """Lists: chiral [(sector, qL 22, pR 6, r 4, odd part or None)], vectors [charge], numbers of neutral ones."""
        self.chiral, self.vec, self.grav = [], [], defaultdict(int)
        proj2 = np.eye(32, dtype=int) + self.N
        d2 = D * D
        for a in range(3):
            for b in range(3):
                base = a * self.xa + b * self.xb
                for tw in (0, 1):
                    u = base + self.v
                    if tw:
                        u = (u @ proj2) // 2 + self.U
                    top = 2.0 - (self.n / 8 if tw else 0)
                    rs = self.right(u, 1.0 - (0.25 if tw else 0), tw)
                    if not len(rs) or top < 0:
                        continue
                    ls = self.left(u[:22], top, bool(tw))
                    basis = self.F if tw else self.L
                    off = self.ip(u, basis) % d2
                    key = defaultdict(list)
                    fl = (ls @ self.met[:22, :22] @ basis[:, :22].T) % d2
                    for i, k in enumerate(fl.tolist()):
                        key[tuple(k)].append(i)
                    for x in rs:
                        fr = (off - x @ self.met[22:, 22:] @ basis[:, 22:].T) % d2
                        for i in key.get(tuple(fr.tolist()), ()):
                            self.state(np.concatenate([ls[i], x]), tw, (a, b), top)
        return self

    def state(self, p, tw, ab, top):
        lev = top / 2 - (p[:22] @ self.gl @ p[:22]) / D**2 / 2
        if lev < -1e-6:
            return
        n = self.n
        if tw:
            # L0 - Lbar0 is 0 for a massless pair by construction; oscillators: 1/2 reversed, 1 = two reversed or one fixed
            k = round(2 * lev)
            if abs(2 * lev - k) > 1e-6:
                return
            m = self.d * {0: 1, 1: n, 2: n * (n + 1) // 2 + 22 - n}[k]
            self.add(p, None, tw, ab, m)
            return
        k = round(lev)
        if abs(lev - k) > 1e-6:
            return
        q = p @ self.N
        fixed = (q == p).all()
        if fixed:
            t = int(3 * self.ip(self.UT, p)) % D**2
            assert t in (0, D**2 // 2), t
            sg = 1 if t == 0 else -1
            m = (1 if sg == 1 else 0) if k == 0 else (22 - n if sg == 1 else n)
            if k == 1 and sg == 1:
                self.grav[tuple(p[28:].tolist())] += 1
            if m:
                self.add(p, p * 0, tw, ab, m)
        elif tuple(p) > tuple(q):
            self.add((p + q) // 2, (p - q) / 2, tw, ab, 1 if k == 0 else 22)

    def add(self, p, odd, tw, ab, m):
        r = p[28:]
        if abs(r[0]) == D:
            self.vec += [(tuple(p[:22].tolist()), int(r[0]) // D)] * m
        elif r[0] == -D // 2:
            self.chiral += [{"g": (tw, *ab), "q": tuple(p[:22].tolist()), "pr": tuple(p[22:28].tolist()), "r": tuple(r.tolist()), "odd": None if odd is None else tuple(odd[:28].tolist())}] * m


def definition(name, wide="local/foreign/wide.json", defs="agents/opus-5.5-high/data/a2cubed_definitions.json"):
    if ":" not in name:
        d = json.load(open(wide, encoding="utf8"))
        m = next(x for x in d["models"] if x["key"] == name)
    else:
        d = json.load(open(defs, encoding="utf8"))
        m = d["models"][int(name.split(":")[0])]
    return d["cases"][str(m["case"])], m


if __name__ == "__main__":
    import sys
    import time
    from collections import Counter

    case, m = definition(sys.argv[1])
    fr = np.array(m["432 frame a, b, w, F"]) * (D // 432)
    for o in (0, 1):
        for t in range(3):
            t0 = time.time()
            e = Engine(case, m["432 h"], m["432 s"], o, t).spectrum()
            lab = Counter()
            gaug = Counter(q for q, s in e.vec if s == 1)
            ch = Counter(c["q"] for c in e.chiral)
            ch.subtract(gaug)
            assert min(ch.values()) >= 0
            for q, k in ch.items():
                if k:
                    l3 = [int(round(2 * (np.array(q) @ e.gl @ f) / D**2)) for f in fr[:3]]
                    y = 6 * (np.array(q) @ e.gl @ fr[3]) / D**2 - 4 * l3[0] - 2 * l3[1] - 3 * l3[2]
                    lab[(*l3, round(float(y), 3))] += k
            print("order", o, "torsion", t, "n", e.n, "d", e.d, "vectors", len(gaug), sum(gaug.values()), "rank", gaug[(0,) * 22], "grav", dict(Counter(e.grav)), "chiral", sum(ch.values()),
                  {str(k): v for k, v in sorted(lab.items()) if min(k[:3]) >= 0 and k != (0, 0, 0, 0.0)}, round(time.time() - t0, 1), "s", flush=True)  # fmt: skip

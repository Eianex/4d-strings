"""Cheap screen of the 71 three-family siblings of S5c from (I, h) alone.

All the selection rules of e6_model_s5 are functions of (I, h): with T the vector of the 3-part of
I*/I (T.g = 0 mod 3), a field of sector theta^a and charge q (pairings with I) has the class
c = a - T.(q - a h) mod 3 of the right A2 lattice; R3 and R6 mod 3 follow from the sector, c, r and
the theta eigenvalue (`Field`). `control` compares them with the labels of the fixed points of the
two siblings that were built with an explicit lattice. The classes of D4 and of A2 themselves are
homomorphisms of (q, a) there, so charge conservation implies them.

`Screen.perm`     left-handed fields at a generic torus (Hamiltonian count of e6_siblings.Only).
`Screen.virtual`  hypermultiplets of theta^2 + theta^4 that are massless on a sublocus of the
                  plane-3 moduli: q in I* + 2h with 0 < q^2 < 2; the rest 2 - q^2 is a momentum of
                  plane 3.
`Screen.top`      lowest order (number of vevs) of Q u H_u and rank of the 3 x 3 matrix at that
                  order, for every doublet H, with the neutral fields of the generic torus on.
Orders are lower bounds: necessary conditions, no coefficient, no D- or F-flatness.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE DIR [--control|--save]
     DIR has orb5.pkl (and sibling_1_0.pkl, sibling_3_0.pkl for --control).
"""

import json
import pickle
import sys
from collections import Counter, defaultdict
from itertools import combinations_with_replacement, product
from pathlib import Path
from types import SimpleNamespace

import e6_parent_first as pf
import e6_siblings as sib
import numpy as np
import verify_610_hamiltonian as vh

DATA = Path(__file__).resolve().parents[1] / "data" / "e6_siblings_screen.json"
SM = {(1, 0, 1, 1): "Q", (0, 1, 0, -4): "u", (0, 1, 0, 2): "d", (0, 0, 1, -3): "L",
      (0, 0, 0, 6): "e", (0, 0, 1, 3): "H", (1, 0, 0, -2): "D", (0, 1, 1, -1): "Qb",
      (1, 0, 0, 4): "ub", (0, 0, 0, -6): "eb", (0, 1, 1, 5): "X", (1, 0, 1, -5): "Xb",
      (1, 1, 0, 0): "O", (0, 0, 2, 0): "T", (0, 0, 0, 0): "N"}
R12 = {1: (-1, -2), 2: (-2, -4), 3: (-3, 0), 4: (-4, -2)}                      # 6 (r1, r2)


def kernel3(g):
    """T with T.g = 0 mod 3 (the 3-part of I*/I is Z3)."""
    piv, x = sib.reduction(np.asarray(g), 3)
    n = len(g)
    free = [i for i in range(n) if i not in piv]
    assert len(free) == 1
    row = np.asarray(g)[free[0]] % 3
    t = (np.eye(n, dtype=int)[free[0]] - row[piv] @ x) % 3
    assert not (t @ g % 3).any() and t.any()
    return t


class Field:
    """a, q (6 x charge), r (6 x (r1, r2)), v = (r1, r2 numerators, R3, R6 mod 3)."""

    def __init__(self, s, a, q, r=None, n=1):
        self.a, self.q, self.n, self.r = a, tuple(q), n, r or R12[a]
        z = np.array(q) / 6 - a * s.pair
        k = np.round(z).astype(int)
        assert np.abs(z - k).max() < 1e-6
        self.c = c = int(a - s.t @ k) % 3
        if a == 0:
            self.R3, self.R6 = int(self.r == (0, -6)), int(self.r == (-6, 0))
        else:
            self.R3 = {1: (0, 1, 0), 2: (1, 1, 0), 3: (0,) * 3, 4: (0, 1, 0)}[a][c]
            self.R6 = {1: 1, 2: 0, 4: 1}.get(a)
            if a == 3:
                ph = 3 * ((2 * (np.array(q) / 6 @ s.h - 1.5 * s.h @ s.g @ s.h)) % 1)
                assert abs(ph - round(ph)) < 1e-4
                self.R6 = round(ph) % 3                 # the value 2 never occurs
        self.name, self.top = s.kind(q)
        self.key = a, self.q, self.r
        self.v = np.array([*self.q, *self.r, a, self.R3, self.R6])


def allowed(tot, kinds, degree):
    """Selection rules for a product with sum of `v` = tot (charges already zero)."""
    s1, s2 = -6 - tot[14], -6 - tot[15]
    return (s1 >= 0 and s2 >= 0 and s1 % 6 == 0 and s2 % 6 == 0 and tot[16] % 6 == 0
            and tot[17] % 3 == 1 and tot[18] % 3 == 1
            and (1 in kinds or bool(kinds & {2, 4} and 3 in kinds) or degree == 3)
            and (degree > 3 or s1 == s2 == 0))


class Screen:
    def __init__(self, g, x, y, emb, like):
        self.g, self.emb = np.asarray(g), [-np.array(e) for e in emb]
        self.h = np.array(x) / 3 + np.array(y) / 2
        self.pair, self.t, self.gi = self.h @ self.g, kernel3(g), np.linalg.inv(self.g)
        self.only = sib.Only(self.g, like)
        self.perm = self.fields()
        self.virtual = self.hypers()
        self.on = [f for f in self.perm if f.name == "N"]
        self.table = defaultdict(list)
        for k in range(4):
            for t in combinations_with_replacement(range(len(self.on)), k):
                v = sum((self.on[i].v for i in t), np.zeros(19, int))
                self.table[tuple(v[:14])].append((k, t, v))

    def kind(self, q):
        """(name of the multiplet by weight, is it the highest weight)."""
        f, a, b, k = self.emb
        q = np.array(q) / 6
        w = [q @ a, q @ b, q @ k, 6 * (q @ f) - 2 * (q @ a) - 4 * (q @ b) - 3 * (q @ k)]
        w = tuple(int(round(z)) for z in w)
        return SM.get(w, w), min(w[:3]) >= 0

    def fields(self):
        """Hamiltonian count at a generic torus, r kept (e6_siblings.Only.left drops it).

        `states`: the same in the format of e6_siblings_top.Light, gauginos included."""
        o, g, out = self.only, self.g, defaultdict(complex)
        o.h, every = self.h, defaultdict(complex)
        k = {a: o.deg[1] * o._constant(a) for a in (2, 3)}
        for a in range(4):
            p = o.points(a)
            if not len(p):
                continue
            l2, q = np.einsum("ni,ij,nj->n", p, g, p), np.round(6 * p @ g).astype(int)
            gauss = o.gauss(a, p - a * self.h) if a > 1 else None
            for r in o.massless[a]:
                s = int(round(2 * r[0]))            # sector theta then has q in I* + h
                if abs(s) != 1 or (a in (0, 3) and s < 0):
                    continue
                gaugino = a == 0 and len({*(r[1:] > 0)}) == 1
                for i in range(len(p)):
                    for n, sg in o.left_osc(a, -l2[i] / 2 - o.el[a]):
                        th = vh.e(p[i] @ g @ self.h - r @ o.v) * sg
                        t = k[a] * gauss[i] * th if a > 1 else 0
                        tr = (sum(th**b for b in range(6)) / 6, o.deg[1],
                              (o.deg[2] + t) / 2, (o.deg[3] + 2 * np.real(t)) / 3)[a]
                        full = tuple(int(round(6 * s * x)) for x in r[1:])
                        every[a, tuple(int(s * x) for x in q[i]), full] += n * tr
                        if gaugino:
                            continue
                        rb = (tuple(int(round(6 * (-x - .5))) for x in s * r[1:3]) if a == 0
                              else None)
                        sec = 4 if a == 2 and s < 0 else a
                        out[sec, tuple(int(s * x) for x in q[i]), rb] += n * tr
        self.states = {x: round(c.real) for x, c in every.items() if round(c.real)}
        res = []
        for (a, q, r), c in out.items():
            n = round(c.real)
            assert abs(c - n) < 1e-5 and n >= 0
            if n:
                res.append(Field(self, a, q, r, n))
        return res

    def light(self, h=None):
        """The torus as a point for the vacuum search: generic, or with the virtual doublet h
        massless (`companions`); the zero mode part agrees with the explicit lattices."""
        import e6_siblings_top as top
        f, a, b, w = self.emb
        base = SimpleNamespace(g=self.g, h=self.h, pair=self.pair, t=self.t, gi=self.gi, f=f, a=a,
                               b=b, w=w, kind=lambda q: (None, None))
        states = Counter(self.states)
        states.update(self.companions(h))
        return top.Light(base, states)

    def companions(self, h):
        """States {(a, q, r): n} that become massless when colour, weak and h are kept.

        Colour and weak roots are (alpha, n) with alpha^2 = n^2 = 1, n in the 10 dimensions where
        theta = -1. A doublet (q, m), m^2 = 2 - q^2, is a doublet only if m.n_w = +-1/2 and
        m.n_c = 0. Every state with its plane-3 part in the span of m and the n is listed, integer
        combinations only. Charged vectors of the sector a = 0 are included."""
        f, a, b, w = self.emb
        roots = [(self.g @ x / 2, i) for i, x in enumerate((a, b, w))]
        n0 = np.array([[1, -.5, 0], [-.5, 1, 0], [0, 0, 1.]])      # Gram of the n: A2 + A1
        out = Counter()
        combos = [(k, sum((k[i] * r for r, i in roots), np.zeros(14)))
                  for k in product(range(-2, 3), repeat=3)]

        def add0(x, norm, kind):
            """sector 0: charge x (pairings), norm of its plane-3 part."""
            if abs(x @ self.gi @ x + norm - 2) > 1e-6 or norm < 1e-6:
                return
            z = 6 * (x @ self.h) % 3
            assert abs(z - round(z)) < 1e-4
            q = tuple(int(round(6 * t)) for t in x)
            for r in {0: ((3, 3, 3), (-3, -3, 3)), 1: ((3, -3, -3),), 2: ((-3, 3, -3),)}[
                    round(z) % 3]:
                out[0, q, r] += kind
        two = self.virtual_all
        if h is None:
            return self.adjoint(roots, n0)
        q0 = np.array(h.q) / 6 * (1 if h.a == 2 else -1)            # charge in I* + 2h
        up = 1 if round(q0 @ w) == 1 else -1                        # weight of the weak SU(2)
        m2, mn = 2 - q0 @ self.gi @ q0, np.array([0, 0, up / 2])
        # (q0, m) and the weak root (alpha, n_w): q0 - up alpha has m - up n_w, same length
        for k, x in combos:
            k = np.array(k)
            n2 = m2 + 2 * k @ mn * -1 + k @ n0 @ k                  # (m - sum k n)^2
            near = two[np.abs(self.virtual_norm + n2 - 2) < 1e-6]
            d = 3 * (near - q0 + x) @ self.gi                       # modulo I and its 3-part
            for v in near[np.abs(d - np.round(d)).max(1) < 1e-6] if len(near) else ():
                q = tuple(int(round(6 * t)) for t in v)
                out[2, q, (-1, 1, -3)] = 1
                out[2, tuple(-t for t in q), (1, -1, -3)] = 1
        out.update(self.adjoint(roots, n0))
        for k, x in combos:                                         # (y, 2m - sum k n) in I2
            k = np.array(k)
            n2 = 4 * m2 - 4 * k @ mn + k @ n0 @ k
            for y in self.near(-x, 2 - n2):
                add0(y, n2, 1)
                if np.abs(y).max() > 1e-6:
                    add0(-y, n2, 1)
        return out

    def adjoint(self, roots, n0):
        """Colour and weak roots (gauginos and the chiral adjoint of plane 3)."""
        out = Counter()
        a, b, w = (x for x, _ in roots)
        for x in (a, b, a + b, w):
            for s in (1, -1):
                q = tuple(int(round(6 * s * t)) for t in x)
                assert abs(2 * (x @ self.h) - round(2 * (x @ self.h))) < 1e-6
                out[0, q, (3, 3, 3)] += 1
                out[0, q, (-3, -3, 3)] += 1
        return out

    def near(self, x, norm):
        """y in x + I (pairings) with y^2 = norm."""
        if norm < -1e-6:
            return []
        c = x @ self.gi
        u = np.array(pf.fa._lll(self.g.astype(float))).astype(float)
        c = c @ np.linalg.inv(u)
        p = vh.short(u @ self.g @ u.T, c - np.round(c), max(norm, 0)) @ u @ self.g
        return [y for y in p if abs(y @ self.gi @ y - norm) < 1e-6]

    def hypers(self):
        u, out = np.array(pf.fa._lll(self.gi)).astype(float), []
        c = 2 * self.pair @ np.linalg.inv(u)
        p = vh.short(u @ self.gi @ u.T, c - np.round(c), 2.) @ u @ self.gi
        n2 = np.einsum("ni,ij,nj->n", p, self.g, p)
        self.virtual_all, self.virtual_norm = p @ self.g, n2          # charges of I* + 2h
        for x, n in zip(p[n2 < 2 - 1e-6], n2[n2 < 2 - 1e-6], strict=True):
            q = np.round(6 * x @ self.g).astype(int)
            for f in (Field(self, 2, [int(t) for t in q]), Field(self, 4, [-int(t) for t in q])):
                f.norm = float(n)
                out.append(f)
        return out

    def orders(self, *off, top=2):
        """{order: list of monomials} of the vevs that complete the product, up to `top`."""
        v, out = sum(f.v for f in off), defaultdict(list)
        for k, t, w in self.table.get(tuple(-v[:14]), ()):
            if k <= top and allowed(v + w, {f.a for f in off} | {self.on[i].a for i in t},
                                    len(off) + k):
                out[k].append(t)
        return out

    def lower(self, h):
        """The other member of a doublet given by its highest weight."""
        w = Field.__new__(Field)
        w.__dict__ = dict(h.__dict__)
        w.q = tuple(int(a - 3 * b) for a, b in zip(h.q, self.g @ self.emb[3], strict=True))
        w.v = np.array([*w.q, *h.v[14:]])
        return w

    def matrix(self, xs, ys, h, top=2):
        """(lowest order, rank at that order, {order: number of entries}) of a Yukawa matrix."""
        m = [[self.orders(x, y, h, top=top) for y in ys] for x in xs]
        low = min((min(t) for r in m for t in r if t), default=None)
        if low is None:
            return None, 0, [], 0
        z = np.random.default_rng(0).normal(size=(len(xs), len(ys)))
        z *= [[low in t for t in r] for r in m]
        one = {v for r in m for t in r for v in t.get(low, ())}
        single = min(np.linalg.matrix_rank(np.array([[v in t.get(low, ()) for t in r] for r in m])
                                           * z) for v in one)
        return low, int(np.linalg.matrix_rank(z)), [[min(t, default=None) for t in r]
                                                    for r in m], int(single)

    def pick(self, name, fields=None):
        return [f for f in (self.perm if fields is None else fields)
                if f.name == name and f.top for _ in range(f.n)]

    def pairs(self):
        c = Counter()
        for f in self.perm:
            if f.top:
                c[f.name] += f.n
        fam = {"Q": 3, "u": 3, "d": 3, "L": 3, "e": 3}
        assert all(c[a] - c[b] == 3 for a, b in (("Q", "Qb"), ("u", "ub"), ("d", "D"), ("L", "H"),
                                                 ("e", "eb"))), c
        return {n: c[n] - fam.get(n, 0) for n in ("d", "L", "Q", "u", "e", "X", "O", "T")}

    def weights(self):
        """Q (t3 up), u, d of matching colour weights and lower partners for the Yukawas."""
        q = self.pick("Q")
        return q, [self.anti(f, "u") for f in self.pick("u")], [
            self.anti(f, "d") for f in self.pick("d")]

    def anti(self, f, _):
        """The colour weight (-1, 0) of an antitriplet given by its highest weight (0, 1)."""
        w = Field.__new__(Field)
        w.__dict__ = dict(f.__dict__)
        w.q = tuple(int(a - 3 * b) for a, b in zip(
            f.q, self.g @ (self.emb[1] + self.emb[2]) , strict=True))
        w.v = np.array([*w.q, *f.v[14:]])
        return w

    def yukawas(self):
        q, u, d = self.weights()
        hs = [("fixed", h) for h in self.pick("H")] + [
            ("tuned", h) for h in self.pick("H", self.virtual)]
        ls = [("fixed", h) for h in self.pick("L")] + [
            ("tuned", h) for h in self.pick("L", self.virtual)]
        up = [(where, h.a, round(getattr(h, "norm", 0), 3), h.q, *self.matrix(q, u, self.lower(h)))
              for where, h in hs]
        down = [(where, h.a, round(getattr(h, "norm", 0), 3), h.q,
                 *self.matrix(q, d, self.lower(h))) for where, h in ls]
        return up, down


def by_doublet(s):
    """Added criterion (after model-3-0): lowest orders doublet by doublet.

    {"up": [(H, Q, order)] for the monomials of order <= 2 that give mass to one family only,
     "down": {H_d: ([lowest order with each Q, <= 3], lowest order of L e H_d)},
     "alive", "possible"}.
    A: such an up monomial; B: Q d H_d of order 2 or 3 with the same Q;
    C: L e H_d of order 2 or 3."""
    q, u, d = s.weights()
    low = {}

    def lower(h):
        return low.setdefault(id(h), s.lower(h))
    up, down = set(), {}
    for h in s.pick("H") + s.pick("H", s.virtual):
        at = defaultdict(set)
        for (i, x), (j, y) in product(enumerate(q), enumerate(u)):
            for k, ts in s.orders(x, y, lower(h)).items():
                for t in ts:
                    at[k, t].add((i, j))
        for (k, _), ij in at.items():
            if len({i for i, _ in ij}) == 1 or len({j for _, j in ij}) == 1:
                up |= {((h.a, h.q), i, k) for i, _ in ij}
    lep, e = s.pick("L"), s.pick("e")
    for h in s.pick("L") + s.pick("L", s.virtual):
        rows = [sorted({k for y in d for k in s.orders(x, y, lower(h), top=3)}) for x in q]
        tau = sorted({k for x in lep for y in e for k in s.orders(x, y, lower(h), top=3)})
        down[h.a, h.q] = rows, tau
    alive, possible = [], []
    for h, i, k in sorted(up):
        if k == 0:
            continue
        for hd, (rows, tau) in down.items():
            if rows[i] and tau and rows[i][0] >= 2 and tau[0] >= 2:
                alive.append((k, rows[i][0], tau[0], h, hd, i))
            elif {2, 3} & set(rows[i]) and {2, 3} & set(tau):
                possible.append((k, rows[i], tau, h, hd, i))
    return {"up": sorted(up), "down": down, "alive": sorted(alive), "possible": possible}


def rank_key(row):
    """Ranking fixed in the report before the run."""
    n, m, e = row["top order"], row["up rank"], row["extra pairs"]
    if n is None:
        return 9, 9, e, 0
    return m, 0 if n <= 1 else n, e, 0 if (row["down order"] or 9) >= n else 1


def load(folder, keys=()):
    like = sib.twist_of(Path(folder) / "orb5.pkl")
    for k, c in enumerate(json.loads(sib.DATA.read_text())):
        for i, m in enumerate(c["three families"]):
            if keys and (k, i) not in keys:
                continue
            for j, z in enumerate(m["contents"]):
                yield (k, i, j), Screen(np.array(c["gram of I"]), m["x"], m["y"],
                                        z["embedding"], like), m


def control(folder):
    """Labels from (I, h) against those of the explicit lattices."""
    for key in ("1_0", "3_0"):
        s = pickle.loads((Path(folder) / f"sibling_{key}.pkl").read_bytes())
        p, m = s.point(), s.w.m
        g = np.round(s.st.g).astype(int)
        pair = m.h @ m.g @ m.ib.T
        me = SimpleNamespace(g=g, pair=pair, h=np.linalg.solve(g, pair), t=kernel3(g),
                             kind=lambda q: (None, None))
        best = []
        for sign in (1, -1):
            me.t = sign * me.t % 3
            bad = Counter()
            for x in p.fields:
                f = Field(me, x.a, x.q, tuple(int(6 * t) for t in x.r[:2]) if x.a == 0 else None)
                bad["fields"] += 1
                bad["R3"] += f.R3 != x.d[3]
                bad["R6 mod 3"] += (f.R6 - x.d[4]) % 3 != 0
                bad["A2 class"] += f.c != x.d[0]
            best.append(dict(bad))
        print(key, "differences for the two signs of T", best)


def main():
    folder = sys.argv[1]
    if "--control" in sys.argv:
        control(folder)
        return
    if "--doublets" in sys.argv:
        out = []
        keys = [tuple(map(int, x.split(","))) for x in sys.argv if "," in x]
        for key, s, _ in load(folder, keys):
            r = by_doublet(s)
            best = Counter(x[:3] for x in r["alive"])
            tops = Counter(k for _, _, k in r["up"])
            row = {"model": key, "up monomials of one family, orders": dict(tops),
                   "alive (top, bottom, tau orders)": {str(k): n for k, n in sorted(best.items())},
                   "possible": len(r["possible"]), "best": r["alive"][:1]}
            print(row, flush=True)
            out.append(row)
        if "--save" in sys.argv:
            DATA.with_name("e6_siblings_doublets.json").write_text(json.dumps(out) + "\n")
        return
    rows = []
    for key, s, m in load(folder, [tuple(map(int, x.split(","))) for x in sys.argv if "," in x]):
        up, down = s.yukawas()
        x = s.pairs()
        for tag, sel in (("fixed", ("fixed",)), ("any", ("fixed", "tuned"))):
            good = [u for u in up if u[0] in sel and u[4] is not None]
            b = min(good, key=lambda u: (u[5], 0 if u[4] <= 1 else u[4], u[4]), default=None)
            first = min(good, key=lambda u: (u[4], u[5]), default=None)
            dn = min((u[4] for u in down if u[0] in sel and u[4] is not None), default=None)
            rows.append({"model": key, "doublets": tag, "extra": x, "extra pairs": sum(
                x[n] for n in ("d", "L", "Q", "u", "e", "X")), "top order": b and b[4],
                "up rank": b and b[5], "lowest order, its rank": first and first[4:6],
                "H_u": b and b[:4], "up orders": b and b[6],
                         "least rank of one monomial": b and b[7], "down order": dn,
                "outer": m["outer"], "roots": m["roots"]})
        print(key, x, [(r["top order"], r["up rank"], r["lowest order, its rank"],
                        r["down order"]) for r in rows[-2:]], flush=True)
    rows.sort(key=rank_key)
    if "--save" in sys.argv:
        DATA.write_text(json.dumps(rows, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main()

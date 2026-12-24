"""Independent test of R6503 and of the mass orders of the siblings (task skeptic).

Input: the stored lists of chiral fields (charges, sectors, R, P_R, odd part) and the shifts h, s.
Nothing is imported from z3xz6_check_* or z3xz6_sib_*. Per model:
  roots      gauge roots again from the 288 roots of N(E6^4) orthogonal to K, with h and s
  flat       exact rational solution of sum |v|^2 q = - c Tr q (c = 1) on vertices found by an LP of
             mine, and the stored sets in fractions; no off-diagonal D-term; unbroken algebra
  masses     own search of monomials (charge, sector, H-momentum, right momentum, odd part), then
             the NUMERICAL rank of the mass matrices with random coefficients that respect the
             hidden SU(2)s, at the D-flat values of the vevs
  triplet    least k of the weak-triplet mass with all singlets, by rule
Run: python FILE FIELDS.json MODEL [flat|masses|triplet ...]
"""
import itertools
import json
import sys
from collections import defaultdict
from fractions import Fraction as Fr

import numpy as np
import sympy as sp
from scipy.optimize import linprog

C = 2 * np.eye(6, dtype=int)
for i, j in ((0, 2), (2, 3), (3, 4), (4, 5), (1, 3)):
    C[i, j] = C[j, i] = -1
FLIP = [5, 1, 4, 3, 2, 0]
FRAC = {(1, 0, 0, -1), (0, 0, 1, 0), (0, 0, 0, 3), (1, 0, 1, 2)}


def dot(p, q):
    """Product of two charges in units of 432 (times 432^2)."""
    p, q = np.asarray(p), np.asarray(q)
    return (2 * (p[..., :6] @ C * q[..., :6]).sum(-1) + (p[..., 6:12] @ C * q[..., 6:12]).sum(-1)
            + (p[..., 12:] @ C * q[..., 12:]).sum(-1))


def e6_roots():
    out, todo = {tuple(r) for r in np.eye(6, dtype=int)}, list(np.eye(6, dtype=int))
    while todo:
        x = todo.pop()
        for i in range(6):
            y = x.copy()
            y[i] -= x @ C[i]
            if tuple(y) not in out:
                out.add(tuple(y))
                todo.append(y)
    return np.array(sorted(out))


def gauge_roots(case, h, s):
    """nu-even charges (units 1/432) of the untwisted massless vectors."""
    r, out = e6_roots(), set()
    assert len(r) == 72
    for b in range(4):
        for x in r:
            v = np.zeros((4, 6), int)
            v[b] = x
            k = 2 if case == "A" else 3
            if (v[k] @ C)[[1, 3]].any():
                continue
            w = v[[1, 0, 2, 3]]
            w[3] = w[3][FLIP]
            ph, ps = (int((v @ C * np.array(t).reshape(4, 6)).sum()) for t in (h, s))
            same = (v == w).all()
            if ps % 216 or ph % (216 if same else 108):
                continue
            e = 216 * (v + w)
            out.add(tuple(np.r_[e[0], e[2], e[3]].tolist()))
    return sorted(out)


class Model:
    def __init__(self, path, name):
        d = json.load(open(path, encoding="utf8"))[name]
        self.d, self.name, f = d, name, d["fields"]
        self.q = np.array([x["charge"] for x in f])
        self.w = [tuple(x["SM weight (l1, l2, 2T3, 6Y)"]) for x in f]
        self.n = np.array([x["sector"] for x in f])
        self.r = np.array([x["3R"] for x in f])
        self.p = np.array([x["3P_R"] for x in f])
        self.o = np.array([x["odd"] for x in f])
        self.mult = [x["multiplet"] for x in f]
        self.s_roots = [np.array(x) for x in d["S"]]
        self.roots = np.array(gauge_roots(d["definition"]["case"], d["definition"]["216 h"],
                                          d["definition"]["216 s"]))
        y = np.array([float(Fr(t)) for t in d["U1 generators (charge units, first 6Y, second "
                                              "anomalous)"][0]])
        self.t = self.q.sum(0)
        print(name, "fields", len(f), "| roots", len(self.roots), "| 6Y on the roots",
              np.abs(dot(self.roots, y[None])).max())
        assert np.allclose(dot(self.q, y[None]), [w[3] for w in self.w])
        sm = [np.array(a) for g in d["group"] if g["Standard Model"]
              for a in g["simple roots (charge units)"]]
        hid = [np.array(a) for g in d["group"] if not g["Standard Model"]
               for a in g["simple roots (charge units)"]]
        rs = {tuple(x) for x in self.roots.tolist()}
        assert all(tuple(a.tolist()) in rs for a in (*sm, *hid))
        assert all(abs(dot(a, b)) == 0 for a, b in itertools.combinations(hid, 2)), "not SU(2)^n"
        assert len(self.roots) == 8 + 2 * len(hid)
        self.sm, self.hid = sm, hid
        # anomalies on 14 directions: sum q^3 = (v^2 / 4)(sum q) in units where p.p = dot / 432^2
        v = np.random.default_rng(2).normal(size=len(self.q)) @ self.q / 432   # in their span
        a = dot(self.q, v[None]) / 432
        print("  Green-Schwarz ratio (1 = exact):", (a**3).sum() / (a.sum() * dot(v, v) / 4))
        have = {tuple(x) for x in self.q.tolist()}
        self.singlets = [i for i, w in enumerate(self.w) if not any(w) and not any(
            tuple((self.q[i] + e * a).tolist()) in have for a in sm for e in (1, -1))]
        assert self.singlets == d["singlet ids"], "singlets differ from the stored list"

    # ---------------------------------------------------------------- D-flatness
    def exact(self, ids):
        """Rational |v|^2 on independent columns: sum x q = - t, or None."""
        a = sp.Matrix(self.q[ids].T.tolist()).row_join(sp.Matrix((-self.t).tolist()))
        m, piv = a.rref()
        if len(ids) in piv or len(piv) != len(ids):
            return None
        return [Fr(str(m[i, len(ids)])) for i in range(len(ids))]

    def verify(self, ids, x):
        assert all(sum(a * int(self.q[i][c]) for i, a in zip(ids, x, strict=True)) ==
                   -int(self.t[c]) for c in range(18)) and min(x) > 0
        for i, j in itertools.combinations(ids, 2):            # off-diagonal D-terms
            assert not (self.mult[i] == self.mult[j] and any(
                (self.q[i] - self.q[j] == r).all() for r in self.roots)), "off-diagonal D-term"
        # unbroken algebra: Cartan directions (14) and the complex roots that act on the vevs
        rk = np.linalg.matrix_rank(self.q[ids].astype(float), tol=1e-6)
        v = np.zeros(len(self.q), complex)
        v[ids] = np.sqrt([float(a) for a in x])
        gens = []
        basis = np.linalg.svd(self.q.astype(float), full_matrices=False)[2][:14]
        for b in basis:
            gens.append((self.q @ b) * v)
        idx = {(m, tuple(c)): k for k, (m, c) in enumerate(zip(self.mult, self.q.tolist(),
                                                               strict=True))}
        for a in self.roots:
            if tuple(a) < tuple(-a):
                continue
            up = np.zeros((len(v), len(v)))
            for k, (m, c) in enumerate(zip(self.mult, self.q, strict=True)):
                j = idx.get((m, tuple((c + a).tolist())))
                if j is not None:
                    up[j, k] = 1
            gens += [(up + up.T) @ v, 1j * (up - up.T) @ v]
        # gauge boson mass matrix = Re <T_a v, T_b v>; its kernel is the unbroken algebra
        g = np.array([np.r_[z.real, z.imag] for z in gens])
        ker = len(g) - np.linalg.matrix_rank(g, tol=1e-6 * np.abs(g).max())
        return 14 - rk, ker

    def flat(self, tries=40):
        s = self.singlets
        a = self.q[s].T.astype(float) / 432
        rng, seen = np.random.default_rng(0), {}
        for _ in range(tries):
            r = linprog(rng.uniform(.1, 1, len(s)), A_eq=a, b_eq=-self.t / 432, method="highs-ds")
            if r.status:
                print("  LP:", r.message)
                return None
            ids = tuple(i for i, x in zip(s, r.x, strict=True) if x > 1e-9)
            seen[ids] = seen.get(ids, 0) + 1
        good = []
        for ids in seen:
            x = self.exact(list(ids))
            if x and min(x) > 0 and len({self.mult[i] for i in ids}) == len(ids):
                good.append((ids, x, self.verify(list(ids), x)))
        print("  own vertices:", len(seen), "exact and with diagonal D only:", len(good),
              "| (rank left, dimension of unbroken algebra):", sorted({g[2] for g in good}))
        b = min(good, key=lambda g: (g[2][1], len(g[0])))
        print("  example", b[0], [str(x) for x in b[1]], b[2])
        opp = linprog(np.ones(len(s)), A_eq=a, b_eq=self.t / 432)
        print("  with the opposite sign of the Fayet-Iliopoulos term:", opp.message[:60])
        return good

    # ---------------------------------------------------------------- monomials
    def allowed(self, mono, sign=1, use="SRPN"):
        m = list(mono)
        if "S" in use and (self.n[m].sum(0) % (6, 3)).any():
            return False
        r = self.r[m].sum(0) - 3
        if "R" in use and ((r % 3).any() or r.min() < 0 or r.sum() != 3 * (len(m) - 3)):
            return False
        if "P" in use and "R" in use:
            tgt = -sign * self.p[m].sum(0)
            if (tgt % 3).any() or tuple(tgt // 3) not in self.sums(tuple(r // 3)):
                return False
        if "N" in use and not (self.n[m][:, 0] % 2).any():
            pos = {(0,) * 24}
            for o in self.o[m]:
                pos = {tuple(a + e * b for a, b in zip(x, o.tolist(), strict=True))
                       for x in pos for e in (1, -1)}
            if (0,) * 24 not in pos:
                return False
        return True

    def sums(self, m):
        """All sums of m_i roots taken from S_i."""
        if not hasattr(self, "_sums"):
            self._sums = {(0, 0, 0): {(0,) * 6}}
        if m not in self._sums:
            i = next(k for k in range(3) if m[k])
            low = self.sums(tuple(a - (k == i) for k, a in enumerate(m)))
            self._sums[m] = {tuple((np.array(x) + y).tolist()) for x in low
                             for y in self.s_roots[i]}
        return self._sums[m]

    def tables(self, ids):
        t1, t2 = defaultdict(list), defaultdict(list)
        for i in ids:
            t1[tuple(self.q[i].tolist())].append((i,))
        for i, j in itertools.combinations_with_replacement(ids, 2):
            t2[tuple((self.q[i] + self.q[j]).tolist())].append((i, j))
        return t1, t2

    def monomials(self, pair, tab, kmax=4):
        """Allowed monomials pair x vevs up to kmax (sets of vev ids)."""
        t1, t2 = tab
        goal, out = tuple((-self.q[list(pair)].sum(0)).tolist()), []

        def need(g, c):
            return tuple(a - b for a, b in zip(g, c, strict=True))
        cand = set(t1.get(goal, ()))
        if kmax > 1:
            cand |= set(t2.get(goal, ()))
        if kmax > 2:
            for c, x in t1.items():
                for y in t2.get(need(goal, c), ()):
                    cand |= {tuple(sorted(a + y)) for a in x}
        if kmax > 3:
            for c, x in t2.items():
                for y in t2.get(need(goal, c), ()):
                    cand |= {tuple(sorted(a + y)) for a in x}
        for c in cand:
            if self.allowed((*pair, *c)):
                out.append(c)
        return out

    def partner(self, i):
        """(SU(2) index, up?) and the other component, for hidden doublets; None for singlets."""
        for a, r in enumerate(self.hid):
            n = round(2 * dot(self.q[i], r) / dot(r, r))
            if n:
                assert abs(n) == 1 and sum(bool(dot(self.q[i], b)) for b in self.hid) == 1
                c = self.q[i] - n * r
                j = next(k for k in range(len(self.q)) if self.mult[k] == self.mult[i]
                         and (self.q[k] == c).all())
                return a, n > 0, j
        return None

    def mass_types(self, ids, kmax=4):
        """[(weight, rows, columns, copies map, terms)]: allowed terms of every type of pair."""
        tab, out = self.tables(ids), []
        self.part = part = {i: self.partner(i) for i in range(len(self.q))}
        comp = {i: i if p is None or p[1] else p[2] for i, p in part.items()}
        types = {w for w in self.w if w[1] == 0 and w[2] >= 0 and w > tuple(-a for a in w)}
        for w in sorted(types, reverse=True):
            lo = tuple(-a for a in w)
            row, col = ([i for i, u in enumerate(self.w) if u == z] for z in (w, lo))
            if not col or w[3] < 0 and w[:3] == (0, 0, 1):
                continue
            terms = set()                                        # hidden multiplets
            for a, b in itertools.product(row, col):
                for c in self.monomials((a, b), tab, kmax):
                    terms.add((comp[a], comp[b], tuple(sorted(comp[i] for i in c))))
            up = {i: next(j for j in row if self.mult[j] == self.mult[i] and same_hidden(
                self, i, j)) for i in col} if w == (0, 0, 1, 0) else None
            out.append((w, row, col, up, sorted(terms)))
        return out

    def matrix(self, t, v, rng, kmax=4, spread=None):
        """{k: mass matrix from terms with k vevs}, random coefficients."""
        _, row, col, up, terms = t
        by = {k: np.zeros((len(row), len(col)), complex) for k in range(kmax + 1)}
        self.spread = spread
        for key in terms:
            self.add(by[len(key[2])], row, col, key, v, self.part, rng, up)
        return by

    def masses(self, ids, x, kmax=4, seeds=3):
        for t in self.mass_types(ids, kmax):
            best, small = [], []
            for seed in range(seeds):
                rng = np.random.default_rng(seed)
                v = np.zeros(len(self.q), complex)
                mod = np.sqrt([float(a) for a in x])
                v[ids] = mod / mod.max() * np.exp(2j * np.pi * rng.uniform(size=len(ids)))
                rk, tot = {}, 0
                for k, m in self.matrix(t, v, rng, kmax).items():
                    tot = tot + m
                    sv = np.linalg.svd(tot, compute_uv=False)
                    rk[k] = int((sv > 1e-13 * max(sv[0], 1e-30)).sum()) if tot.any() else 0
                best.append(rk)
                n = rk[kmax]
                small.append(("%.0e" % (sv[n - 1] / sv[0]) if n else 0,
                              "%.0e" % (sv[n] / max(sv[0], 1e-30)) if n < len(sv) else None))
            w = t[0]
            print("  ", w, "fractional" if w in FRAC else "", "copies", len(t[1]), len(t[2]),
                  "numerical rank with k <=", best[0] if all(b == best[0] for b in best) else best,
                  "| least kept, first dropped singular value (ratio to the largest)", small,
                  flush=True)

    def add(self, m, row, col, key, v, part, rng, up):
        """Random invariant of the hidden SU(2)s on the multiplets of `key`, as a mass matrix."""
        a, b, c = key
        if up is not None and (up_mult(self, a), up_mult(self, b)) > (
                up_mult(self, b), up_mult(self, a)):
            return                                               # done with the other order
        slots = [a, b, *c]
        dbl = defaultdict(list)
        for k, i in enumerate(slots):
            if part[i]:
                dbl[part[i][0]].append(k)
        if any(len(z) % 2 for z in dbl.values()):
            return
        ways = [[]]
        for z in dbl.values():
            ways = [x + y for x in ways for y in pairings(z)]

        def comps(i):
            return [i] if part[i] is None else [i, part[i][2]]
        for way in ways:
            z = (rng.normal() + 1j * rng.normal()) / 2**.5
            if self.spread:                                      # modulus log-uniform in 1/s .. s
                z *= self.spread**rng.uniform(-1, 1) / abs(z)
            for ca, cb in itertools.product(comps(a), comps(b)):
                val = z
                partner = {}
                for p, q in way:
                    partner[p], partner[q] = (q, 1), (p, -1)
                done = set()
                for k, i in enumerate(slots):
                    if k in done:
                        continue
                    if k not in partner:
                        val *= v[i] if k > 1 else 1
                        continue
                    q, _ = partner[k]
                    done |= {k, q}
                    f = self.pair(k, q, slots, ca, cb, v, part)
                    val *= f
                if val:
                    self.put(m, row, col, ca, cb, val, up)

    def pair(self, k, q, slots, ca, cb, v, part):
        def amp(t):                                              # (up, down) amplitudes of a slot
            i = slots[t]
            up_, dn = i, part[i][2]
            if t < 2:
                c = (ca, cb)[t]
                return float(c == up_), float(c == dn)
            return v[up_], v[dn]
        (a, b), (c, d) = amp(k), amp(q)
        return a * d - b * c

    def put(self, m, row, col, a, b, val, up):
        i, j = row.index(a), col.index(b)
        m[i, j] += val
        if up is not None:                                       # M antisymmetric in the copies
            m[row.index(up[b]), col.index(next(x for x, y in up.items() if y == a))] -= val

    # ---------------------------------------------------------------- weak triplet
    def triplet(self, kmax=7, use="SRPN"):
        s = self.singlets
        row = [i for i, w in enumerate(self.w) if w == (0, 0, 2, 0)]
        col = [i for i, w in enumerate(self.w) if w == (0, 0, -2, 0)]
        key = np.random.default_rng(4).integers(-2**61, 2**61, 18)
        with np.errstate(over="ignore"):
            h = self.q @ key
            lev = {0: (np.zeros(1, np.int64), np.zeros((1, 0), np.int16))}
            ids = np.arange(len(s))
            for k in range(1, (kmax + 1) // 2 + 1):
                pr, ix = lev[k - 1]
                last = ix[:, -1] if k > 1 else np.zeros(1, int)
                new = [(pr[last <= i] + h[s[i]], np.c_[ix[last <= i], np.full((last <= i).sum(), i,
                                                                              np.int16)])
                       for i in ids]
                lev[k] = (np.concatenate([a for a, _ in new]), np.vstack([b for _, b in new]))
            out = {}
            for a, b in itertools.product(row, col):
                goal = -(h[a] + h[b])
                for k in range(kmax + 1):
                    (sa, ia), (sb, ib) = lev[k // 2], lev[k - k // 2]
                    o = np.argsort(sb, kind="stable")
                    lo = np.searchsorted(sb[o], goal - sa)
                    hi = np.searchsorted(sb[o], goal - sa, "right")
                    mono = set()
                    for t in np.flatnonzero(hi > lo):
                        for u in range(lo[t], hi[t]):
                            mono.add(tuple(sorted((*ia[t].tolist(), *ib[o[u]].tolist()))))
                    mono = [tuple(s[i] for i in x) for x in mono]
                    assert all((self.q[[a, b, *x]].sum(0) == 0).all() for x in mono)
                    n = {r: sum(self.allowed((a, b, *x), use=r) for x in mono) if mono else 0
                         for r in ("S", "SR", "SRP", "SRPN")}
                    out[a, b, k] = (len(mono), n)
                    print("  triplet", a, b, "k", k, "charge", len(mono), n, flush=True)
        return out


def up_mult(self, i):
    return self.mult[i]


def same_hidden(self, i, j):
    """j is the T3 = + partner of i with the same hidden weight."""
    return all(dot(self.q[i], r) == dot(self.q[j], r) for r in self.hid)


def pairings(z):
    if not z:
        return [[]]
    return [[(z[0], b), *r] for k, b in enumerate(z[1:], 1)
            for r in pairings([x for t, x in enumerate(z[1:], 1) if t != k])]


def main(path, name, *modes):
    m = Model(path, name)
    if "flat" in modes:
        m.flat()
    sets = m.d.get("D-flat sets", {})
    for nm, t in sets.items():
        ids, x = t["ids"], [Fr(a) for a in t["|v|^2"]]
        if "flat" in modes:
            try:
                print("  stored set", nm, len(ids), "exact; (rank, algebra) left", m.verify(ids, x))
            except AssertionError as e:
                print("  stored set", nm, len(ids), "FAILS:", e)
        if "masses" in modes:
            print(" set", nm)
            m.masses(ids, x)
    if "triplet" in modes:
        m.triplet()


if __name__ == "__main__":
    main(*sys.argv[1:])

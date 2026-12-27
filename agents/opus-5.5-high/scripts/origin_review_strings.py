# ruff: noqa: E501, E741
"""Own engine for the review of ORIGIN: net fermions of E8 x E8 strings on A2^m, D = 10 - 2m.

The order N generator g rotates the m internal planes by rho (order 3, or trivially), shifts the
charges by V and may contain (-1)^F, the integer right shift (0,0,0,1). No code of origin*_*.py is used.
Everything is exact: charges are integers in units of 1/(2N).
"""

from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product

import numpy as np


def e8_shell(half):
    """Vectors of E8 with p^2/2 <= half (half = 0, 1, 2) in units of 1/2."""
    out = [np.zeros(8, int)]
    lim = 8 * half
    for i, j in combinations(range(8), 2):
        for a, b in product((2, -2), repeat=2):
            v = np.zeros(8, int)
            v[i], v[j] = a, b
            out.append(v)
    out += [np.array(s) for s in product((1, -1), repeat=8) if s.count(-1) % 2 == 0]
    if half >= 2:
        for c in range(4):
            for idx in combinations(range(8), 4) if c == 0 else [()]:
                for s in product((2, -2), repeat=len(idx)):
                    if idx:
                        v = np.zeros(8, int)
                        v[list(idx)] = s
                        out.append(v)
        for i in range(8):
            for s in (4, -4):
                v = np.zeros(8, int)
                v[i] = s
                out.append(v)
        for i in range(8):
            for s in product((1, -1), repeat=8):
                v = np.array(s)
                v[i] *= 3
                if v.sum() % 4 == 0:
                    out.append(v)
    out = np.array(out)
    return out[(out**2).sum(1) <= lim]


E8 = e8_shell(1)


E8_BIG = e8_shell(2)
assert len(E8) == 241 and len(E8_BIG) == 2401


def e8_near(shift, bound, den):
    """All P = p + shift, p in E8, with P^2 <= bound <= 2; everything in units 1/den.

    The shift is first reduced by roots to its shortest form (length at most 1, the covering
    radius of E8), so p^2 <= (1 + sqrt 2)^2 < 6 and the shells up to norm 4 are enough.
    """
    s = np.array(shift, int)
    r = E8 * (den // 2)
    while True:
        t = s - r
        n = (t**2).sum(1)
        i = n.argmin()
        if n[i] >= s @ s:
            break
        s = t[i]
    assert s @ s <= den * den and bound <= 2
    P = E8_BIG * (den // 2) + s
    return P[(P**2).sum(1) <= float(bound) * den * den + 1e-9]


@lru_cache(None)
def right_movers(kv, E, tach):
    """Shifted SO(8) weights with zero right energy (fermions), or tachyonic (bosons)."""
    rights = []
    for cls in ("v", "s"):
        off = F(0) if cls == "v" else F(1, 2)
        rng = [range(int(-2 - x), int(3 - x)) for x in kv]
        for n in product(*rng):
            R = [a + off + b for a, b in zip(n, kv, strict=False)]
            if (sum(n) + int(4 * off)) % 2 != (cls == "v"):
                continue
            e = sum(x * x for x in R) / 2 + E - F(1, 2)
            ferm = R[0].denominator == 2
            if (not tach and ferm and e == 0) or (tach and not ferm and e < 0):
                rights.append((R, e))
    return rights


class Model:
    """V in units 1/N (16 integers), m planes, N = 3 (no (-1)^F) or 6 (with it if fermion=True)."""

    def __init__(self, V, m, N=3, fermion=False):
        self.N, self.m, self.D = N, m, 10 - 2 * m
        self.fermion = fermion
        self.V = np.array(V, int)
        self.lines = [self]
        rho = [F(1, 3)] * m
        if m == 2:
            rho[1] = -rho[1]
        if m == 3:
            rho[2] = F(-2, 3)
        self.rho = rho
        v = [F(0)] * (4 - m) + rho
        if m == 1:  # sum of v must be even after N steps
            v[3] = F(4, 3)
        if fermion:
            v[3] += 1
        self.v = v
        self.lm = F(int((self.V**2).sum()), N * N) - sum(x * x for x in v)
        nv = [N * x for x in v]
        assert all(x.denominator == 1 for x in nv)
        self.right_ok = sum(nv) % 2 == 0
        s1, s2 = self.V[:8].sum(), self.V[8:].sum()
        # N V in E8 x E8: integer entries with even sum
        self.ok = self.right_ok and s1 % 2 == 0 and s2 % 2 == 0 and (N * self.lm) % 2 == 0

    def sector(self, k, left, tach=False):
        """[(P in units 1/(2N), chirality, multiplicity, spatial oscillators)] at left energy `left`
        (L0 - 1) and right energy 0 (fermions); with tach=True the tachyonic bosons instead."""
        N, m = self.N, self.m
        om = [(k * r) % 1 for r in self.rho]
        rot = om[0] != 0
        E = sum((w * (1 - w) / 2 for w in om), F(0)) if rot else F(0)
        kv = [k * x for x in self.v]
        rights = right_movers(tuple(kv), E, tach)
        if not rights:
            return []
        den = 2 * N
        shift = 2 * k * self.V
        out = []
        # oscillator content (energy, phase, count, spatial)
        osc = [(F(0), F(0), 1, 0)]
        if rot:
            modes = []
            for w, r in zip(om, self.rho, strict=False):
                modes += [(w, r), (1 - w, -r)]
            frontier = [(F(0), F(0), 0)]
            while frontier:
                new = []
                for e, ph, j0 in frontier:
                    for j in range(j0, len(modes)):
                        e2 = e + modes[j][0]
                        if e2 <= 1:
                            new.append((e2, ph + modes[j][1], j))
                            osc.append((e2, ph + modes[j][1], 1, 0))
                frontier = new
        else:
            osc += [(F(1), r, 1, 0) for r in self.rho] + [(F(1), -r, 1, 0) for r in self.rho]
            osc += [(F(1), F(0), 16, 0), (F(1), F(0), 1, 1)]
        mult = (1 if len(self.lines) > 1 else 3**m) if rot else 1
        proj = [self] if rot else self.lines
        cache = {}
        for R, e in rights:
            target = (left if not tach else e) + 1 - E
            rph = -sum(a * b for a, b in zip(R, self.v, strict=False))
            chi = 1
            for a in R[: 4 - m]:
                chi *= 1 if a > 0 else -1
            for oe, oph, cnt, sp in osc:
                p2 = 2 * (target - oe)
                if p2 < 0:
                    continue
                if p2 not in cache:
                    A = e8_near(shift[:8], p2, den)
                    B = e8_near(shift[8:], p2, den)
                    na, nb = (A**2).sum(1), (B**2).sum(1)
                    want = p2 * den * den
                    pairs = []
                    if want.denominator == 1:
                        ii, jj = np.nonzero(na[:, None] + nb[None, :] == int(want))
                        pairs = np.concatenate([A[ii], B[jj]], 1)
                    cache[p2] = pairs
                P = cache[p2]
                if len(P) == 0:
                    continue
                good = np.ones(len(P), bool)
                for g in proj:
                    q = (rph + oph - F(k, 2) * g.lm) * den * N
                    assert q.denominator == 1
                    good &= (P @ g.V + int(q)) % (den * N) == 0
                for x in P[good]:
                    out.append((tuple(int(t) for t in x), chi, mult * cnt, sp))
        return out

    def net(self, left=F(0)):
        """{charge: net multiplicity}, and the net number of spatially excited neutral states."""
        d, sp = {}, 0
        for k, g in self.parts():
            for P, chi, n, s in g.sector(k, left):
                if s:
                    sp += chi * n
                else:
                    d[P] = d.get(P, 0) + chi * n
        return {p: n for p, n in d.items() if n}, sp

    def both(self):
        """{(charge, chirality): number}: the spectrum itself, not only its net part."""
        d = {}
        for k, g in self.parts():
            for P, chi, n, _ in g.sector(k, F(0)):
                d[P, chi] = d.get((P, chi), 0) + n
        return d

    def tachyons(self):
        return sum(n for k, g in self.parts() for _, _, n, _ in g.sector(k, F(0), tach=True))

    def wilson(self, Ws):
        """Copy with order 3 Wilson lines Ws (units 1/N), one per plane: one shift per fixed point."""
        assert len(Ws) == self.m
        fs = []
        for n in product(range(3), repeat=len(Ws)):
            g = Model(self.V + sum(a * np.array(w) for a, w in zip(n, Ws, strict=False)), self.m, self.N, self.fermion)
            fs.append(g)
        for g in fs:
            g.lines = fs
        fs[0].ok = all(g.ok for g in fs)
        return fs[0]

    def parts(self):
        """(sector, generator) pairs: rotated sectors once per fixed point when there are lines."""
        for k in range(self.N):
            if len(self.lines) == 1 or k % 3 == 0:
                yield k, self
            else:
                for g in self.lines:
                    yield k, g

    def roots(self):
        """Roots of the gauge group (untwisted vectors), units 1/(2N)."""
        out = []
        for h in (0, 1):
            for p in E8[1:]:
                x = np.zeros(16, int)
                x[8 * h : 8 * h + 8] = p
                if all((x @ g.V) % (2 * self.N) == 0 for g in self.lines):
                    out.append(x * self.N)
        return np.array(out)


def factors(roots, norm):
    """Simple factors: list of (rank, number of roots, roots)."""
    left = list(range(len(roots)))
    g = roots @ roots.T
    res = []
    while left:
        comp, todo = set(), [left[0]]
        while todo:
            i = todo.pop()
            if i in comp:
                continue
            comp.add(i)
            todo += [j for j in left if g[i, j] != 0 and j not in comp]
        idx = sorted(comp)
        res.append((int(np.linalg.matrix_rank(roots[idx])), len(idx), roots[idx]))
        left = [i for i in left if i not in comp]
    return sorted(res, key=lambda t: (-t[1], -t[0]))


NAMES = {(r, r * (r + 1)): f"SU({r + 1})" for r in range(1, 9)}
NAMES.update({(r, 2 * r * (r - 1)): f"SO({2 * r})" for r in range(4, 9)})
NAMES.update({(6, 72): "E6", (7, 126): "E7", (8, 240): "E8"})


def group(fs):
    s = [NAMES[r, n] for r, n, _ in fs]
    u = 16 - sum(r for r, _, _ in fs)
    return " x ".join(s) + (f" x U(1)^{u}" if u else "")


# ---------- the law, with space planes turned by x and charges by z ----------


def deg(coefs, x, z, N, D, top):
    """Taylor coefficients in t of Phi(t x, t z) at q^-1 and q^0 times prod (t x_i)."""
    a, net, sp = coefs
    n = (D - 2) // 2
    fact = [1.0]
    for i in range(1, top + 1):
        fact.append(fact[-1] * i)
    f = np.zeros(top + 1)
    if net:
        ch = np.array(list(net)) @ z / (2 * N)
        mu = np.array(list(net.values()), float)
        for i in range(top + 1):
            f[i] = (mu * ch**i).sum() / fact[i]
    for xi in x:
        for s in (1, -1):
            for i in range(top + 1):
                f[i] += sp * (s * xi) ** i / fact[i]
    low = np.zeros(top + 1)
    low[0] = a
    # 1/(2 sinh(x/2)) for each plane, times x
    for xi in x[:n]:
        g = np.zeros(top + 1)
        for i in range(0, top + 1, 2):
            g[i] = (xi / 2) ** i / np.prod(np.arange(1, i + 2, dtype=float))
        inv = np.zeros(top + 1)
        inv[0] = 1
        for i in range(1, top + 1):
            inv[i] = -(g[1 : i + 1] * inv[i - 1 :: -1][:i]).sum()
        f = np.convolve(f, inv)[: top + 1]
        low = np.convolve(low, inv)[: top + 1]
    return low, f


def law_residual(model, seed=0, turn=True, drop_b=False):
    """Coefficient q^0 of the weight 14 form; the law says 0. Returns (residual, scale)."""
    D = model.D
    n = (D - 2) // 2
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n) if turn else np.zeros(n)
    z = rng.normal(size=16)
    a, _ = model.net(F(-1))
    a = sum(a.values())
    net, sp = model.net()
    top = D // 2 + 1
    low, f = deg((a, net, sp), x, z, model.N, D, top)
    k = ((z @ z) - (x @ x)) / 24
    if drop_b:
        k = (z @ z) / 24
    # exp(-k t^2 E2), E2 = 1 - 24 q
    e = np.zeros(top + 1)
    eq = np.zeros(top + 1)
    fac = 1.0
    for j in range(top // 2 + 1):
        fac = fac * j if j else 1.0
        e[2 * j] = (-k) ** j / fac
        eq[2 * j] = (-k) ** j / fac * (-24 * j)
    res = (np.convolve(f, e) + np.convolve(low, eq))[top]
    scale = (abs(np.convolve(abs(f), abs(e))) + abs(np.convolve(abs(low), abs(eq))))[top]
    return res, scale


if __name__ == "__main__":
    import sys

    rng = np.random.default_rng(1)
    for m, N, ferm in ((1, 3, False), (2, 3, False), (3, 3, False), (2, 6, True)):
        seen = set()
        for _ in range(4000):
            V = rng.integers(-1, 3, 16) if N == 3 else rng.integers(-2, 5, 16)
            M = Model(V, m, N, ferm)
            if not M.ok:
                continue
            fs = factors(M.roots(), N) if len(M.roots()) else []
            g = group(fs)
            if g in seen:
                continue
            seen.add(g)
            r, s = law_residual(M)
            net, sp = M.net()
            print(M.D, N, g, "a,osc", sp, "tach", M.tachyons(), "net", sum(abs(x) for x in net.values()),
                  f"res {r:.1e} of {s:.1e}", flush=True)
            if len(seen) >= int(sys.argv[1]):
                break

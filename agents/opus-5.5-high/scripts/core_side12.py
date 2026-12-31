"""A short string joins a long one on the side of 12: assumption (O) against exact elements.

Report: reports/core-side12.md.  Exact fractions; a power series in eps, truncated at eps^K.
Joining: rho = (1 - eps) ln z + eps ln(z - 1); short string at z = 1, joint at z0 = 1 - eps.
Side of 12, short graviton: psi^e(1) G(z0), G = sum_planes psi . dX, times eps (common factor).
The long strings carry one space plane (plane 0, momentum p) and turned inner planes, each with a
complex boson and a complex fermion with half modes ("NS") or whole modes ("R"), all shifted by
the turn.  Their own coordinates are zeta = z (1-z)^(eps/(1-eps)) and z (1-1/z)^eps (time 0).
Claim tested, for every pair of states of equal energy:
  element = p^e <o|s> + eps [ Geo + mu S + rho R + lam p^e <o|s> ] + O(eps^2),   mu = rho = 1,
  Geo = sum (1/n)(a^e_-n L_n - L_-n a^e_n),  S = zero mode of :psi^e psi^j dX_j:,
  R = (psi^e G_int)_0.
Second part: a short gluon on the side of 24, J = :chi^+ chi^-:, level 1, no field at the joint.
Modes are integers in units of 1/12.
"""

import random
import sys
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache

U = 12
H = U // 2


class Ring:
    """Truncated power series in eps, as tuples."""

    def __init__(self, k):
        self.k = k
        self.one = (F(1),) + (F(0),) * (k - 1)
        self.eps = tuple(F(int(i == 1)) for i in range(k))

    def mul(self, x, y):
        out = [F(0)] * self.k
        for i, a in enumerate(x):
            if a:
                for j in range(self.k - i):
                    if y[j]:
                        out[i + j] += a * y[j]
        return tuple(out)

    def add(self, x, y, c=1):
        return tuple(a + c * b for a, b in zip(x, y, strict=True))

    def sc(self, c, x):
        return tuple(c * a for a in x)

    def joint(self, q):
        """(1 - eps)^q."""
        out = [F(1)]
        for i in range(1, self.k):
            out.append(out[-1] * (F(q) - i + 1) / i * -1)
        return tuple(out)

    def power(self, a, b, s, j):
        """(1 - x)^(a + b s) up to x^j, s a ring element: list of coefficients."""
        out = [self.one]
        for i in range(1, j + 1):
            f = self.add(self.sc(-F(a) + i - 1, self.one), self.sc(-F(b), s))
            out.append(self.sc(F(1, i), self.mul(out[-1], f)))
        return out

    @property
    def s(self):
        return (F(0),) + (F(1),) * (self.k - 1)  # eps / (1 - eps)


def conv(r, x, y):
    out = []
    for n in range(len(x)):
        t = r.sc(0, r.one)
        for i in range(n + 1):
            t = r.add(t, r.mul(x[i], y[n - i]))
        out.append(t)
    return out


def dress(r, side, fer, m, top):
    """A_m in the string's own coordinate = sum_k c[k] A_(m +- k); + in, - out.  m in units 1/U."""
    q = F(m, U)
    wt = F(1, 2) if fer else F(1)
    if side == "in":
        # (1-z)^(s q - (1-h)) (1-(1+s)z)^(1-h)
        first, base = r.power(wt - 1, q, r.s, top), r.add(r.one, r.s)
    else:
        # the same with x = 1/z and eps in place of s, up to 1 - eps in place of 1 + s
        first, base = r.power(wt - 1, q, r.eps, top), r.add(r.one, r.eps, -1)
    if not fer:
        return first
    second, c, pw = [], F(1), r.one
    for i in range(top + 1):
        second.append(r.sc(c, pw))
        c = c * (i - F(1, 2)) / (i + 1)
        pw = r.mul(pw, base)
    return conv(r, first, second)


# ---------- oscillators.  A mode is (kind, plane, sign, m); a state is (bosons, fermions), sorted
# creators (plane, sign, energy).  Boson [A+_m, A-_-m] = m; fermion {A+_r, A-_-r} = 1.
class Sector:
    """turns: twelfths for the inner planes; cls: 'NS' or 'R'; bosons False: fermions alone."""

    def __init__(self, turns, cls, bosons=True):
        self.turns = (0, *turns)
        self.cls = cls
        self.bosons = bosons
        self.n = len(self.turns)
        self.phi = [(t + (H if cls == "NS" else 0)) % U for t in self.turns]
        w = F(0)
        for t, f in zip(self.turns, self.phi, strict=True):
            t %= U
            if bosons:
                w += F(t * (U - t), 2 * U * U)
            w += F((f - H) ** 2, 2 * U * U)
        self.h = w

    def shift(self, kind, i, sg):
        base = self.turns[i] if kind == "b" else self.phi[i]
        return (sg * base) % U

    def modes(self, kind, i, sg, lo, hi):
        a = self.shift(kind, i, sg)
        first = lo + (a - lo) % U
        return range(first, hi + 1, U)

    def creates(self, kind, sg, m):
        return m < 0 or (kind == "f" and m == 0 and sg == 1)

    def act(self, mode, st, p):
        kind, i, sg, m = mode
        out = {}
        if kind == "b" and i == 0 and m == 0:
            return {k: c * p[sg] for k, c in st.items()} if p[sg] else {}
        for (bo, fe), c in st.items():
            if kind == "b":
                if m < 0:
                    key = (tuple(sorted((*bo, (i, sg, -m)))), fe)
                    out[key] = out.get(key, 0) + c
                else:
                    q = (i, -sg, m)
                    k = bo.count(q)
                    if k:
                        at = bo.index(q)
                        key = (bo[:at] + bo[at + 1 :], fe)
                        out[key] = out.get(key, 0) + c * k * F(m, U)
            elif self.creates("f", sg, m):
                q = (i, sg, -m)
                if q in fe:
                    continue
                at = sum(1 for g in fe if g < q)
                key = (bo, fe[:at] + (q,) + fe[at:])
                out[key] = out.get(key, 0) + c * (-1) ** at
            else:
                q = (i, -sg, m)
                if q in fe:
                    at = fe.index(q)
                    key = (bo, fe[:at] + fe[at + 1 :])
                    out[key] = out.get(key, 0) + c * (-1) ** at
        return out

    def many(self, modes, st, p):
        for m in reversed(modes):
            st = self.act(m, st, p)
            if not st:
                break
        return st

    def order(self, x, y):
        """Normal order of two fermion modes: (sign, list)."""
        if not self.creates("f", x[2], x[3]) and self.creates("f", y[2], y[3]):
            return -1, [y, x]
        return 1, [x, y]

    def states(self, top):
        """All states with level <= top (units 1/U), by level."""
        gens = []
        for i in range(self.n):
            for sg in (1, -1):
                for kind in ("b", "f") if self.bosons else ("f",):
                    for m in self.modes(kind, i, sg, -top, 0):
                        if self.creates(kind, sg, m):
                            gens.append((kind, (i, sg, -m)))
        gens.sort()
        res = defaultdict(list)

        def rec(at, lev, bo, fe):
            if at == len(gens):
                res[lev].append((tuple(sorted(bo)), tuple(sorted(fe))))
                return
            kind, q = gens[at]
            rec(at + 1, lev, bo, fe)
            k = 1
            while lev + k * q[2] <= top and (kind == "b" or k == 1):
                rec(at + 1, lev + k * q[2], bo + [q] * k if kind == "b" else bo,
                    fe + [q] if kind == "f" else fe)
                k += 1

        rec(0, 0, [], [])
        return res


def level(st):
    return sum(q[2] for q in st[0]) + sum(q[2] for q in st[1])


def norm(st):
    v = F(1)
    for q in set(st[0]):
        for k in range(1, st[0].count(q) + 1):
            v *= F(q[2], U) * k
    return v


def dressed(sec, r, side, st, p):
    """The state with its creators in the string's own coordinate; {monomial: series}."""
    cur = {((), ()): r.one}
    pp = p if side == "in" else {1: p[-1], -1: p[1]}
    ops = [("b", *q) for q in st[0]] + [("f", *q) for q in st[1]]
    done = 0
    for kind, i, sg, m in reversed(ops):
        done += m
        top = done // U + 1
        # the bra carries A^(-sg)_m; its transpose is A^(sg)_(-m)
        own = -m if side == "in" else m
        c = _dress(r.k, side, kind == "f", own, top)
        new = {}
        for k in range(top + 1):
            for mono, co in cur.items():
                for key, v in sec.act((kind, i, sg, -m + k * U), {mono: F(1)}, pp).items():
                    t = r.sc(v, r.mul(co, c[k]))
                    new[key] = r.add(new[key], t) if key in new else t
        cur = new
    return cur


@lru_cache(None)
def _dress(k, side, fer, m, top):
    return dress(Ring(k), side, fer, m, top)


class Joining:
    def __init__(self, sec, k, top, p, e):
        self.sec, self.r, self.top, self.p, self.e = sec, Ring(k), top, p, e
        self.cache = {}

    def terms(self, lev):
        """Pairs (j-plane, sign of psi^j)."""
        return [(i, sg) for i in range(self.sec.n) for sg in (1, -1)]

    def vertex(self, mono):
        """eps psi^e(1) G(z0) on a monomial: {monomial: series}, levels up to top."""
        if mono in self.cache:
            return self.cache[mono]
        sec, r, e, p = self.sec, self.r, self.e, self.p
        lev = level(mono)
        out = {}

        def put(st, ser):
            for k, v in st.items():
                t = r.sc(v, ser)
                out[k] = r.add(out[k], t) if k in out else t

        # contraction psi^e(1) psi^(-e)(z0) = z0^x / eps, x = 0 (NS), -1/2 or +1/2 (R)
        x = F(0) if sec.cls == "NS" else (F(1, 2) if e == 1 else F(-1, 2))
        for n in sec.modes("b", 0, e, lev - self.top, lev):
            put(sec.act(("b", 0, e, n), {mono: F(1)}, p), r.joint(x - F(n, U) - 1))
        for j, sg in self.terms(lev):
            for a in sec.modes("f", 0, e, -self.top, lev):
                for b in sec.modes("f", j, sg, -self.top, lev):
                    s, ops = sec.order(("f", 0, e, a), ("f", j, sg, b))
                    mid = sec.many(ops, {mono: F(s)}, p)
                    if not mid:
                        continue
                    lv = lev - a - b
                    for n in sec.modes("b", j, -sg, lv - self.top, lv):
                        put(sec.act(("b", j, -sg, n), mid, p),
                            r.mul(r.eps, r.joint(-F(b + n, U) - F(3, 2))))
        self.cache[mono] = out
        return out

    def element(self, left, right):
        """left, right: dressed states."""
        r = self.r
        tot = r.sc(0, r.one)
        for mono, c in right.items():
            for k, v in self.vertex(mono).items():
                if k in left:
                    tot = r.add(tot, r.sc(norm(k), r.mul(left[k], r.mul(c, v))))
        return tot


# ---------- what Lemma 6 says
def lop(sec, n, st, p, cut):
    """L_n, n != 0 in units 1/U."""
    out = defaultdict(F)
    for i in range(sec.n):
        if sec.bosons:
            for k in sec.modes("b", i, -1, -cut, cut):
                x, y = ("b", i, 1, n - k), ("b", i, -1, k)
                if k < n - k:
                    x, y = y, x
                for key, v in sec.many([x, y], st, p).items():
                    out[key] += v
        for k in sec.modes("f", i, -1, -cut, cut):
            s, ops = sec.order(("f", i, 1, n - k), ("f", i, -1, k))
            for key, v in sec.many(ops, st, p).items():
                out[key] += v * s * (F(k, U) - F(n, 2 * U))
    return {k: v for k, v in out.items() if v}


def predict(sec, mono, p, e):
    """Geo, S, R on a state; dictionaries, equal level."""
    lev = level(mono)
    cut = lev + 2 * U
    st = {mono: F(1)}
    geo, spin, rest = defaultdict(F), defaultdict(F), defaultdict(F)
    for n in range(U, lev + 1, U):
        for k, v in sec.act(("b", 0, e, -n), lop(sec, n, st, p, cut), p).items():
            geo[k] += v * F(U, n)
        for k, v in lop(sec, -n, sec.act(("b", 0, e, n), st, p), p, cut).items():
            geo[k] -= v * F(U, n)
    for j in range(sec.n):
        for sg in (1, -1):
            to = spin if j == 0 else rest
            for a in sec.modes("f", 0, e, -lev, lev):
                for b in sec.modes("f", j, sg, -lev, lev):
                    s, ops = sec.order(("f", 0, e, a), ("f", j, sg, b))
                    mid = sec.many(ops, {mono: F(s)}, p)
                    if (a, b) == (0, 0) and j == 0 and sg == -e:
                        # whole modes: S_0 is the antisymmetric product, eigenvalues -1/2, 1/2
                        half = {mono: -F(e, 2)}
                        mid = {k: mid.get(k, 0) + half.get(k, 0) for k in {**mid, **half}}
                    if mid:
                        for k, v in sec.act(("b", j, -sg, -a - b), mid, p).items():
                            to[k] += v
    return geo, spin, rest


def flight(sec, lev, alt=False):
    """p+ p- + h + N = 1/2."""
    left = F(1, 2) - sec.h - F(lev, U)
    pp = F(2)
    if alt:
        pp = F(-3, 5)
    return {1: pp, -1: left / pp}


def run(sec, top, limit, rng, k=2):
    """All (or a fixed sample of) elements of equal level; returns the counts."""
    rows = []
    jumps = 0
    second = 0.0
    for lev, sts in sorted(sec.states(top).items()):
        p = flight(sec, lev)
        for e in (1, -1):
            jo = Joining(sec, k, lev, p, e)
            pairs = [(o, s) for o in sts for s in sts]
            if len(pairs) > limit:
                pairs = rng.sample(pairs, limit)
            left, right, pred = {}, {}, {}
            for o, s in pairs:
                if o not in left:
                    left[o] = dressed(sec, jo.r, "out", o, p)
                if s not in right:
                    right[s] = dressed(sec, jo.r, "in", s, p)
                    pred[s] = predict(sec, s, p, e)
                v = jo.element(left[o], right[s])
                w = p[e] * norm(o) if o == s else F(0)
                assert v[0] == w, (sec.turns, sec.cls, lev, o, s, v, w)
                g, sp, re = (x.get(o, F(0)) * norm(o) for x in pred[s])
                rows.append((w, v[1], g, sp, re))
                if k > 2:
                    second = max(second, abs(float(v[2])))
                z = [sum(q[1] for q in x[1] if q[0] == 0 and q[2] == 0) for x in (o, s)]
                jumps += z[0] != z[1] and v[1] != 0
    return rows, jumps, second


def judge(rows, mu=F(1), nu=F(1), geo=F(1)):
    """(set of lam, failures where W_0 = 0)."""
    lam = {(v - geo * g - mu * s - nu * r) / w for w, v, g, s, r in rows if w}
    bad = sum(1 for w, v, g, s, r in rows if not w and v != geo * g + mu * s + nu * r)
    return lam, bad


# ---------- short gluon on the side of 24: J = :chi^+_1 chi^-_2:(1), no field at the joint
def gluon(turn, cls, top):
    sec = Sector((turn, turn), cls, bosons=False)
    r = Ring(2)
    rows = []
    for lev, sts in sorted(sec.states(top).items()):
        for s in sts:
            right = dressed(sec, r, "in", s, {1: F(0), -1: F(0)})
            half = {}
            for mono, c in right.items():
                lv = level(mono)
                for a in sec.modes("f", 1, 1, -lev, lv):
                    for b in sec.modes("f", 2, -1, -lev, lv):
                        sg, ops = sec.order(("f", 1, 1, a), ("f", 2, -1, b))
                        for k, v in sec.many(ops, {mono: F(sg)}, None).items():
                            t = r.sc(v, c)
                            half[k] = r.add(half[k], t) if k in half else t

            def cur(n, st, lev=lev):
                out = defaultdict(F)
                for a in sec.modes("f", 1, 1, -3 * U - lev, 3 * U + lev):
                    sg, ops = sec.order(("f", 1, 1, a), ("f", 2, -1, n - a))
                    for k, v in sec.many(ops, st, None).items():
                        out[k] += sg * v
                return out

            st = {s: F(1)}
            w0, g = cur(0, st), defaultdict(F)
            for n in range(U, lev + 1, U):
                for k, v in cur(-n, lop(sec, n, st, None, lev + 2 * U)).items():
                    g[k] += v * F(U, n)
                for k, v in lop(sec, -n, cur(n, st), None, lev + 2 * U).items():
                    g[k] -= v * F(U, n)
            for o in sts:
                left = dressed(sec, r, "out", o, {1: F(0), -1: F(0)})
                tot = r.sc(0, r.one)
                for k, v in half.items():
                    if k in left:
                        tot = r.add(tot, r.sc(norm(k), r.mul(left[k], v)))
                w = w0.get(o, F(0))
                assert tot[0] == w
                rows.append((w, tot[1], g.get(o, F(0)), F(0), F(0)))
    return rows


# ---------- the power of eps and of the ring length: joint field of weight hj, cost a per side
def shift(a, hj):
    """The vertex of 0906.3577, eqs. (A.7) and (vertex-N), with c = 24 a on each side: on shell
    [ (e1 e2 e3)^-1 exp(-2 t0 sum 1/e) ]^a (d2rho)^-hj; the short leg gives (eps/l)^(2a), and the
    product of the two fields (eps/l)^(w - 2 hj - 2 a).  Both sides alike, w = total weight.
    Returns s and the extra power of l, for unit states and a joint anywhere on the ring."""
    a, hj = F(a), F(hj)
    # exponents (constant, coefficient of w) of eps and of l
    gam = (-3 * a, F(0))
    d2 = (hj, -2 * hj)
    leg = (2 * a, -2 * a)
    prod = (-2 * hj - 2 * a, 2 * hj + 2 * a)
    unit = (F(1, 2), F(1))
    ring = (F(0), F(-1))
    tot = [sum(x[i] for x in (gam, d2, leg, prod, unit, ring)) for i in (0, 1)]
    return -tot[0] - F(1, 2), tot[1]


SECTORS = [
    ((0,), "NS", 24, 1200), ((0,), "R", 24, 900),
    ((6,), "NS", 24, 900), ((6,), "R", 24, 900),
    ((4,), "NS", 24, 900), ((4,), "R", 24, 900),
    ((2,), "NS", 24, 500), ((2,), "R", 24, 500),
    ((8,), "NS", 24, 500), ((8,), "R", 24, 500),
    ((6, 6, 0), "R", 12, 700), ((4, 4, 4), "NS", 12, 700), ((4, 4, 4), "R", 12, 700),
    ((2, 2, 8), "NS", 12, 500), ((2, 2, 8), "R", 12, 500),
]


def main():
    rng = random.Random(12)
    everything = []
    quick = "--quick" in sys.argv
    print("turns/12, class, h: elements; with first order; space-fermion jumps; lam; failures")
    for turns, cls, top, limit in SECTORS:
        if quick and top > 12:
            top = 12
        sec = Sector(turns, cls)
        rows, jumps, _ = run(sec, top, limit, rng)
        lam, bad = judge(rows)
        non = sum(1 for x in rows if any(x[2:]))
        print(f"{turns} {cls} h={sec.h}: {len(rows)}; {non}; {jumps}; "
              f"{sorted(map(str, lam))}; {bad}", flush=True)
        everything += rows
    lam, bad = judge(everything)
    print(f"ALL: {len(everything)} elements, lam {sorted(map(str, lam))}, failures {bad}")
    ok = lam == {F(1)} and bad == 0
    fit = {(v - g - r) / x for w, v, g, x, r in everything if not w and x}
    print(f"strength of S from each element with W_0 = 0: {sorted(map(str, fit))}, so level 1")
    ok &= fit == {F(1)}
    for name, kw in {"S with half its strength": {"mu": F(1, 2)}, "no S": {"mu": F(0)},
                     "no R": {"nu": F(0)}, "no geometry": {"geo": F(0)},
                     "S of half the level (strength 0.7071)": {"mu": F(7071, 10000)}}.items():
        lam, bad = judge(everything, **kw)
        print(f"control, {name}: values of lam {len(lam)}, failures where W_0 = 0: {bad}")
        ok &= bad > 0
    rows = []
    for turn, cls in ((0, "NS"), (0, "R"), (4, "NS"), (4, "R"), (2, "NS"), (6, "R")):
        rows += gluon(turn, cls, 24)
    lam, bad = judge(rows)
    print(f"gluon, side of 24: {len(rows)} elements, with first order "
          f"{sum(1 for x in rows if x[2])}, lam {sorted(map(str, lam))}, failures {bad}")
    ok &= lam == {F(0)} and bad == 0
    for a, hj in ((1, 0), (F(1, 2), F(3, 2)), (F(1, 2), 1), (F(1, 2), 2), (F(1, 2), 0)):
        s, ell = shift(a, hj)
        print(f"cost {a}, field at the joint of weight {hj}: s = {s}, extra power of length {ell}")
    ok &= shift(1, 0) == shift(F(1, 2), F(3, 2)) == (2, 0) and shift(F(1, 2), 1)[0] != 2
    print("PASS" if ok else "FAIL")


if __name__ == "__main__":
    main()

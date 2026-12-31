# ruff: noqa: E501
"""core-repair1: small exact checks for the joints of step 1 (short graviton on heavy strings).

1. The columns of the old ansatz counted by partitions: 18 and 61 + 8.
2. Modes of a mixed field: the two commutators that recover the zero mode, with controls that must fail.
3. Strings on a truncated tower: heavy common spectators, and what light strings alone do not see.
4. The change of coordinates at first order: on the leading operator, on a derivative of a current,
   on a current without charge, on a (1, 1) field without zero mode and on the pair dX S.
5. Separation of fields of different weight in one relation between modes.
6. The forward pole: determinant at fixed s, sectors, commuting pulls, and controls.
7. Pulls at order zero: symmetric tensors leave one number, mixed symmetry leaves nothing; fermions vanish forward.
Everything with fractions; fixed seeds.
"""

import random
from fractions import Fraction as F
from itertools import combinations_with_replacement, product

import sympy as sp


# ------------------------------------------------------------ 1. columns
def monomials(weight):
    """Products of derivatives of X^+- on both sides (one plane) with total weight `weight`."""
    one = [(w, s, e) for w in range(1, weight + 1) for s in "LR" for e in (1, -1)]
    return [m for n in range(weight + 1) for m in combinations_with_replacement(one, n) if sum(f[0] for f in m) == weight]


def part1():
    print("1. COLUMNS OF THE OLD ANSATZ (one plane, helicity +2)")
    num = {w: len(monomials(w)) for w in range(4)}
    closed = {w: sum(1 for m in monomials(w) if sum(f[2] for f in m) == 2) for w in (2, 3)}
    two = closed[2] + 3 * (num[1] + num[0])
    three = closed[3] + 3 * (num[2] + num[1] + num[0])
    chiral = 2 * num[1]
    print(f"   weight 2: {closed[2]} + 3 x ({num[1]} + {num[0]}) = {two}")
    print(f"   weight 3: {closed[3]} + 3 x ({num[2]} + {num[1]} + {num[0]}) = {three}; with {chiral} derivatives of one-sided currents {three + chiral}")
    print(f"   derivatives of mixed fields not written there: {2 * num[1]} (d and D of Phi, times one dX); by parts they are d2X Phi or zero")
    assert (two, three, three + chiral) == (18, 61, 69)


# ------------------------------------------------------------ 2. modes of a mixed field
class Boson:
    """One side: [a_m, a_n] = norm m delta; a field V_k of weight k^2 / (2 norm)."""

    def __init__(self, norm, k):
        self.norm, self.k = F(norm), F(k)
        self.h = self.k**2 / (2 * self.norm)

    def low(self, m, v):
        out = {}
        for (p, occ), c in v.items():
            if m == 0:
                put(out, (p, occ), c * p)
            elif m > 0:
                if m in occ:
                    o = list(occ)
                    o.remove(m)
                    put(out, (p, tuple(o)), c * self.norm * m * occ.count(m))
            else:
                put(out, (p, tuple(sorted((*occ, -m)))), c)
        return out

    def vir(self, n, v, top=9):
        out = {}
        for r in range(-top, top + 1):
            lo, hi = sorted((r, n - r))
            merge(out, self.low(lo, self.low(hi, v)), 1 / (2 * self.norm))
        return out

    def field(self, n, v, top=9):
        """Mode n of V_k (lowers the weight by n)."""
        res = {}
        for (p, occ), c in v.items():
            down = -n - (p * self.k / self.norm + self.h)  # power of z still to be made by the oscillators
            assert down.denominator == 1
            layers = [(0, {(p + self.k, occ): c})]
            for m in range(1, top + 1):  # exp(-k/N a_m z^-m / m), then exp(+k/N a_-m z^m / m)
                new = []
                for z, st in layers:
                    j, fac, cur = 0, F(1), st
                    while cur:
                        new.append((z - m * j, {q: x * fac for q, x in cur.items()}))
                        j += 1
                        fac *= -self.k / self.norm / m / j
                        cur = self.low(m, cur)
                layers = new
            for z, st in layers:
                need = int(down) - z
                if need < 0:
                    continue
                for part in partitions(need):
                    fac, cur = F(1), st
                    for m in set(part):
                        for j in range(1, part.count(m) + 1):
                            fac *= self.k / self.norm / m / j
                    for m in part:
                        cur = self.low(-m, cur)
                    merge(res, cur, fac)
        return {q: x for q, x in res.items() if x}


def put(d, k, x):
    if x:
        d[k] = d.get(k, 0) + x


def merge(d, e, f=1):
    for k, x in e.items():
        put(d, k, f * x)


def partitions(n, top=None):
    if n == 0:
        yield ()
        return
    for m in range(min(n, top or n), 0, -1):
        for rest in partitions(n - m, m):
            yield (m, *rest)


def states(p, level):
    return [{(p, tuple(sorted(o))): F(1)} for n in range(level + 1) for o in partitions(n)]


def tensor(a, b):
    return {(x, y): c * d for x, c in a.items() for y, d in b.items()}


def clean(d):
    return {k: x for k, x in d.items() if x}


def diff(a, b, f=1):
    out = dict(a)
    merge(out, b, -f)
    return clean(out)


def part2():
    print("2. MODES OF A MIXED FIELD K, weights (1/4, 3/4); internal states up to level 2 on each side")
    left, right = Boson(2, 1), Boson(6, 3)
    h, b = left.h, right.h
    assert (h, b) == (F(1, 4), F(3, 4))
    ls, rs = states(-left.k / 2, 2), states(-right.k / 2, 2)  # K_00 joins two families of equal weight
    rule = 0
    for side in (left, right):
        for v in states(-side.k / 2, 2):
            for k, n in product((-2, -1, 1, 2), range(-2, 3)):
                got = diff(side.vir(k, side.field(n, v)), side.field(n, side.vir(k, v)))
                assert not diff(got, side.field(n + k, v), (side.h - 1) * k - n)
                rule += 1
    print(f"   [L_k, K_n] = ((h - 1) k - n) K_(n+k): {rule} cases, exact")
    good = bad_sign = bad_h = seen = 0

    def bracket(v, w):
        """[L_-1, [Lbar_-1, K_11]] on v x w."""
        lv, rw = left.vir(-1, v), right.vir(-1, w)
        kl, kr = left.field(1, v), right.field(1, w)
        a = diff(left.vir(-1, kl), left.field(1, lv))
        c = diff(right.vir(-1, kr), right.field(1, rw))
        return clean(tensor(a, c)), clean(tensor(kl, c))

    for v, w in product(ls, rs):
        both, single = bracket(v, w)
        zero = clean(tensor(left.field(0, v), right.field(0, w)))
        assert not diff(both, zero, h * b)
        assert not diff(single, clean(tensor(left.field(1, v), right.field(0, w))), -b)
        good += 1
        seen += bool(zero)
        bad_sign += bool(diff(both, zero, -h * b))
        bad_h += bool(diff(both, zero, F(1)))
    print(f"   [L_-1, [Lbar_-1, K_11]] = + h hbar K_00 and [Lbar_-1, K_11] = - hbar K_10: {good} of {good}; K_00 not zero in {seen}")
    print(f"   CONTROLS that must fail: sign changed, wrong in {bad_sign}; h hbar replaced by 1, wrong in {bad_h}")
    assert bad_sign == seen > 0 and bad_h == seen
    # a one-sided current: the bracket is zero although the charge is not
    v = {(F(1, 2), ()): F(1)}
    assert diff(left.vir(-1, left.low(1, v)), left.low(1, left.vir(-1, v))) == clean({k: -x for k, x in left.low(0, v).items()})
    assert left.low(0, v)
    print("   CONTROL: a one-sided current has no mixed modes, so its charge is NOT killed (hbar = 0): own spin survives")


# ------------------------------------------------------------ 3 and 4. strings
# oscillators: 'p', 'm' = X^+, X^- left; 'P', 'M' right; 'y' inner left boson, 'Y' inner right boson
PAIR = {"p": "m", "m": "p", "P": "M", "M": "P", "y": "y", "Y": "Y"}


class Tower:
    """Zero modes: X^+ -> z, X^- -> - mu / z (both sides); 'y' -> q, 'Y' -> qr. State: {(power of z, occupation): x}."""

    def __init__(self, mu, q=0, qr=0):
        self.mu, self.q, self.qr = F(mu), F(q), F(qr)

    def osc(self, a, n, v):
        out = {}
        for (z, occ), c in v.items():
            if n < 0:
                put(out, (z, tuple(sorted((*occ, (a, -n))))), c)
            elif n > 0:
                b = (PAIR[a], n)
                if b in occ:
                    o = list(occ)
                    o.remove(b)
                    put(out, (z, tuple(o)), c * n * occ.count(b))
            elif a in "pP":
                put(out, (z + 1, occ), c)
            elif a in "mM":
                put(out, (z - 1, occ), -self.mu * c)
            else:
                put(out, (z, occ), c * (self.q if a == "y" else self.qr))
        return out

    def two(self, a, n, b, m, v):
        """Normal ordered product."""
        return self.osc(a, n, self.osc(b, m, v)) if n <= m else self.osc(b, m, self.osc(a, n, v))

    def vir(self, side, n, v, top=7):
        a, b, y = ("p", "m", "y") if side == "L" else ("P", "M", "Y")
        out = {}
        for r in range(-top, top + 1):
            merge(out, self.two(a, r, b, n - r, v))
            merge(out, self.two(y, r, y, n - r, v), F(1, 2))
        return out

    def geometry(self, w, v, top=5):
        """First-order change of coordinates: sum (1/n) (W_-n L_n - L_-n W_n), both sides. w(side, n, state)."""
        out = {}
        for side in "LR":
            for n in range(1, top + 1):
                merge(out, w(side, -n, self.vir(side, n, v)), F(1, n))
                merge(out, self.vir(side, -n, w(side, n, v)), -F(1, n))
        return clean(out)


def level(occ, names):
    return sum(n for a, n in occ if a in names)


def strings(top, q=0, qr=0):
    """Occupations with equal level on both sides, grouped by mu + 1 (cost 1 on each side)."""
    def half(names):
        one = [(a, n) for a in names for n in range(1, top + 1)]
        res = {}
        for k in range(top + 1):
            for o in combinations_with_replacement(one, k):
                if level(o, names) <= top:
                    res.setdefault(level(o, names), []).append(o)
        return res
    lf, rt = half("pmy"), half("PMY")
    return {n: [tuple(sorted(a + b)) for a in lf[n] for b in rt[n]] for n in range(top + 1)}


def part3():
    print("3. HEAVY COMMON SPECTATORS: dX+ DX+ K with K mixed; element of alpha+_r alphabar+_s K_(-r,-s) at power zero of z")
    found = 0
    for r, s, d in product((-3, -2, -1, 1, 2, 3), (-3, -2, -1, 1, 2, 3), range(-3, 4)):
        # d = inner mismatch (h - a_L) - (hbar - a_R) of the string that enters
        lev = {}
        big = 20
        spect = [("p", big), ("P", big + d + max(r, 0) - max(s, 0))]
        start = tuple(sorted(spect + ([("m", r)] if r > 0 else []) + ([("M", s)] if s > 0 else [])))
        end = tuple(sorted(spect + ([("p", -r)] if r < 0 else []) + ([("P", -s)] if s < 0 else [])))
        lev = [level(o, "pm") + d - level(o, "PM") for o in (start, end)]
        assert lev[0] == 0 and lev[1] + (r - s) == 0  # K_(-r,-s) changes the inner mismatch by r - s
        t = Tower(5)
        hits = []
        for i, j in product(range(-4, 5), repeat=2):
            got = t.osc("p", i, t.osc("P", j, {(0, start): F(1)}))
            hits += [(i, j, z) for z, o in got if o == end]
        assert hits == [(r, s, 0)], (r, s, hits)
        found += 1
    print(f"   {found} transitions (r, s, mismatch): both strings exist and only K_(-r,-s) enters, with no power of z")
    t = Tower(5)
    bad = [(i, j) for i, j in product(range(-4, 5), repeat=2) if i and j
           for _, o in t.osc("p", i, t.osc("P", j, {(0, ()): F(1)})) if o == ()]
    print(f"   CONTROL: strings without oscillators give {len(bad)} such equations: with light strings only, a mixed K is not excluded")
    assert not bad


def elements(op, pairs, tower):
    """Powers of z that appear between strings of equal mass."""
    powers = {}
    for n, occs in pairs.items():
        t = tower(n)
        good = set(occs)
        for o in occs:
            for (z, f), c in clean(op(t, {(0, o): F(1)})).items():
                if f in good:
                    powers.setdefault(z, []).append((n, o, f, c))
    return powers


def part4():
    print("4. CHANGE OF COORDINATES AT FIRST ORDER, strings up to level 3 on each side (one plane, one inner boson per side)")
    st = strings(3)
    count = sum(len(v) for v in st.values())

    def lead(t):
        return lambda side, n, v: t.osc("p" if side == "L" else "P", n, t.osc("P" if side == "L" else "p", 0, v))

    got = elements(lambda t, v: t.geometry(lead(t), v), st, lambda n: Tower(n - 1))
    print(f"   {count} strings. On dX+ DX+: powers of z {sorted(got)}: nothing without (eps.p)")
    assert set(got) <= {1, 2} and got

    def wrong(t, v):
        out = {}
        w = lead(t)
        for n in range(1, 5):
            merge(out, w("L", -n, t.vir("L", n, v)), F(1, n))
            merge(out, t.vir("L", -n, w("L", n, v)), F(1, n))
        return out

    bad = elements(wrong, st, lambda n: Tower(n - 1))
    print(f"   CONTROL, sign of the string that leaves changed: powers {sorted(bad)}")
    assert min(bad) <= 0

    # W = dC, C = inner left current with charge q; (dC)_n = - n C_n on the cylinder
    q = F(1, 2)

    def dcur(t):
        return lambda side, n, v: {k: -n * c for k, c in t.osc("y", n, v).items()} if side == "L" else {}

    def local(t, v, l0, c0, top=6):
        """Plane modes: (:T C:)_0 - l0 C_0 L_0 - c0 C_0."""
        out = {}
        for n in range(-top, top + 1):
            merge(out, t.osc("y", -n, t.vir("L", n, v)) if n >= -1 else t.vir("L", n, t.osc("y", -n, v)))
        merge(out, t.osc("y", 0, t.vir("L", 0, v)), -l0)
        merge(out, t.osc("y", 0, v), -c0)
        return clean(out)

    for a in (F(1), F(1, 2)):  # L_0 = a on both sides
        def tower(n, a=a):
            return Tower(n - a + q * q / 2, q, q)

        def gap(l0, c0, tower=tower):
            bad = elements(lambda t, v: diff(t.geometry(dcur(t), v), local(t, v, l0, c0)), st, tower)
            return sum(len(x) for x in bad.values())

        one = elements(lambda t, v: t.geometry(dcur(t), v), st, tower)
        assert min(one) == -1
        full, shell = gap(1, 1), gap(0, a + 1)
        print(f"   L_0 = {a}. G(dC) = (TC)_0 - C_0 L_0 - C_0: {full} failures; (TC)_0 - {a + 1} C_0: {shell} failures")
        assert full == shell == 0
        print(f"     CONTROLS: without C_0 L_0 (the equation of the first version) {gap(0, 1)} failures; without the last C_0 {gap(1, 0)}")
        assert gap(0, 1) and gap(1, 0)

    # a current without charge, and a (1,1) field without zero mode
    for text, w in (
        ("current C without charge, itself", lambda t: lambda side, n, v: t.osc("y", n, v) if side == "L" else {}),
        ("(1,1) field C Cbar without zero mode", lambda t: lambda side, n, v: t.osc("y" if side == "L" else "Y", n, t.osc("Y" if side == "L" else "y", 0, v))),
    ):
        none = elements(lambda t, v, w=w: w(t)("L", 0, v), st, lambda n: Tower(n - 1))
        got = elements(lambda t, v, w=w: t.geometry(w(t), v), st, lambda n: Tower(n - 1))
        print(f"   On a {text}: at leading order {sorted(none)}, at first order {sorted(got)}")
        assert not none
        if "(1,1)" in text:
            assert not got  # C_-n Cbar_0 = 0: stays invisible
        else:
            assert min(got) == -1

    # the pair DX+ S with S a left current without charge: invisible at leading order, then - mu alpha+ S
    def pair(t):
        return lambda side, n, v: t.osc("P", 0, t.osc("y", n, v)) if side == "L" else {}

    got = elements(lambda t, v: t.geometry(pair(t), v), st, lambda n: Tower(n - 1))
    slope = set()
    for mu in (1, 2, 5):
        t = Tower(mu)
        out = t.geometry(pair(t), {(0, (("m", 1), ("p", 9), ("P", 9))): F(1)})
        slope.add(out[(0, (("P", 9), ("p", 9), ("y", 1)))] / mu)
    print(f"   On DX+ S with S without charge: powers {sorted(got)}; the piece without z is {slope.pop()} x mu, so heavier spectators see it")
    assert 0 in got and not slope


# ------------------------------------------------------------ 5. separation by weight
def part5():
    print("5. SEPARATION: sum of X_n = 0 for all n > 0, each [L_k, X_n] = ((w - 1) k - n) X_(n+k)")
    x = sp.symbols("w1:5")
    k, n = sp.symbols("k n")
    # one step: apply L_k and subtract -n times the relation at n + k
    assert sp.expand(((x[0] - 1) * k - n) - (-n) * 1 - (x[0] - 1) * k) == 0
    # Phi of weight (1, 1) enters as Phi_n / n: it moves like weight 0
    assert sp.simplify(-n / (n + k) * (n + k) / (n + k) - ((0 - 1) * k - n) / (n + k) - k / (n + k)) == 0
    assert sp.simplify((-n) / 1 - ((0 - 1) * k - n) - k) == 0
    ws = [F(1), F(1, 4), F(3, 4), F(0)]
    det = sp.Matrix(4, 4, lambda i, j: sp.Rational(ws[j] - 1) ** i).det()
    print(f"   weights 1, 1/4, 3/4 and 0 (the last is Phi_n / n): determinant {det}, so each one vanishes alone")
    ws = [F(1), F(1), F(3, 4), F(0)]
    bad = sp.Matrix(4, 4, lambda i, j: sp.Rational(ws[j] - 1) ** i).det()
    print(f"   CONTROL, two fields of the same weight: determinant {bad}; only their sum vanishes, and only the sum acts")
    assert det != 0 and bad == 0
    h, m = sp.symbols("h m")
    # Phi_n = n K_n, K of weight h: [L_m, Phi_n] = - n Phi_(n+m) against n ((h - 1) m - n) K_(n+m)
    left = sp.factor(n * ((h - 1) * m - n) + n * (n + m))
    print(f"   if Phi_(n,0) = n K_n with K of weight h, then ({left}) K_(n+m) = 0: only h = 0, which has no left modes")
    assert left == h * m * n


# ------------------------------------------------------------ 6. the forward pole
def kron(a, b):
    return sp.kronecker_product(a, b)


def herm(n, rnd):
    m = sp.Matrix(n, n, lambda i, j: rnd.randint(-3, 3) + (sp.I * rnd.randint(-3, 3) if i != j else 0))
    return m + m.H


def part6():
    rnd = random.Random(15500)
    print("6. FORWARD POLE: residue at t = 0, x = p1.p2, as a matrix on pairs")
    x = sp.symbols("x")
    one = sp.eye(2)
    q, d = herm(2, rnd), herm(2, rnd)
    res = x**2 * kron(one, one) + x * kron(q, q) + kron(d, d)
    det = sp.Poly(sp.expand(res.det()), x)
    print(f"   two strings, one graviton, random light and dilaton pulls: determinant of degree {det.degree()}, leading coefficient {det.LC()}")
    assert det.degree() == 8 and det.LC() == 1
    nog = sp.Matrix(kron(sp.diag(1, 0), sp.diag(1, 0)))
    print(f"   CONTROL, no graviton and one string without charge: determinant {nog.det()}")
    assert nog.det() == 0

    def check(gs):
        n = gs[0].shape[0]
        tot = sum((kron(g, g) for g in gs), sp.zeros(n * n))
        ok = all((kron(g, sp.eye(n)) - kron(sp.eye(n), g)) * tot == sp.zeros(n * n) for g in gs)
        return ok, tot.rank()

    s = sp.sqrt(sp.Rational(1, 2))
    rows = (
        ("one graviton, equal pull", [sp.eye(2)], True),
        ("one graviton, pulls 1 and 2", [sp.diag(1, 2)], False),
        ("two gravitons, one world each (written rotated)", [s * sp.eye(2), s * sp.diag(1, -1)], True),
        ("two gravitons that do not commute", [sp.Matrix([[0, 1], [1, 0]]), sp.diag(1, -1)], False),
    )
    for text, gs, want in rows:
        ok, rank = check(gs)
        print(f"   {text}: conserved in collisions {ok}; rank of the pole on 4 pairs {rank}")
        assert ok == want
    print("   the third row is singular on the 4 pairs, but on pairs of one world it is 1: invertible there")

    # tensors of rank two in one collision: P, k, k' and the metric are independent for D >= 4
    for dim in (4, 6, 8, 10):
        e = [sp.zeros(dim, 1) for _ in range(3)]
        for i in range(3):
            e[i][i] = 1
        p, k, kk = e[0], e[1], (3 * e[1] + 4 * e[2]) / 5
        vec = [a * b.T + b * a.T for a, b in ((p, p), (p, kk), (kk, kk), (p, k), (k, k))]
        mat = sp.Matrix([list(m) for m in [*vec, sp.diag(-1, *[1] * (dim - 1))]])
        assert mat.rank() == 6
    print("   spin 3 or more: the tensors PP, Pk', k'k', Pk, kk and the metric are independent in D = 4, 6, 8, 10: its pull is zero")


# ------------------------------------------------------------ 7. pulls at order zero
P = 10009  # prime, 1 mod 4: null vectors exist in every plane


def rank(rows):
    piv = {}
    for row in rows:
        row = [x % P for x in row]
        for c in range(len(row)):
            if not row[c]:
                continue
            if c not in piv:
                inv = pow(row[c], -1, P)
                piv[c] = [x * inv % P for x in row]
                break
            f = row[c]
            row = [(x - f * y) % P for x, y in zip(row, piv[c], strict=True)]
    return len(piv)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True)) % P


def null(rnd, dim, ortho):
    """Random null vector orthogonal to the given ones (p is the first axis, metric made Euclidean over the field)."""
    while True:
        # solve the linear conditions, then one quadratic along a random line
        def proj(rows=ortho):
            m = [list(o) for o in rows]
            v = [rnd.randrange(P) for _ in range(dim)]
            used = []
            for row in m:
                for c, w in used:
                    row[:] = [(x - row[c] * y) % P for x, y in zip(list(row), w, strict=True)]
                c = next((c for c in range(dim) if row[c]), None)
                if c is None:
                    continue
                inv = pow(row[c], -1, P)
                used.append((c, [x * inv % P for x in row]))
            for c, w in reversed(used):
                v[c] = 0
                v[c] = -dot(v, w) % P
            return v
        a, b = proj(), proj()
        assert all(dot(a, o) == 0 for o in ortho)
        aa, bb, ab = dot(a, a), dot(b, b), dot(a, b)
        disc = (ab * ab - aa * bb) % P
        root = next((x for x in range(P) if x * x % P == disc), None) if bb else None
        if root is None:
            continue
        t = (-ab + root) * pow(bb, -1, P) % P
        v = [(x + t * y) % P for x, y in zip(a, b, strict=True)]
        if any(v):
            return v


def outer(cols):
    """Product of columns; each column is the wedge of its vectors (one or two)."""
    res = [1]
    for col in cols:
        if len(col) == 1:
            t = col[0]
        else:
            t = [(x * w - y * z) % P for x, z in zip(*col, strict=True) for y, w in zip(*col, strict=True)]
        res = [x * y % P for x in res for y in t]
    return res


def part7():
    rnd = random.Random(15508)
    dim = 6
    axis = [1] + [0] * (dim - 1)  # p at rest
    print(f"7. PULLS AT ORDER ZERO, D = {dim}, exact ranks over a finite field")
    shapes = {
        "one column of two": lambda e, f: [(e, f)],
        "shape (2, 1)": lambda e, f: [(e, f), (e,)],
        "shape (2, 2)": lambda e, f: [(e, f), (e, f)],
    }
    want = {"one column of two": 15, "shape (2, 1)": 64, "shape (2, 2)": 84}
    for text, cols in shapes.items():
        every, pure = [], []
        for _ in range(want[text] + 12):
            e = null(rnd, dim, [])
            every.append(outer(cols(e, null(rnd, dim, [e]))))
            q = null(rnd, dim, [axis])
            pure.append(outer(cols(null(rnd, dim, [q]), q)))
        a, b = rank(every), rank(pure)
        print(f"   {text}: {a} covariant tensors of SO(6), {b} reached with q in the second row: {a - b} left")
        assert a == b == want[text]
    every, pure = [], []
    for _ in range(40):
        e = null(rnd, dim, [])
        every.append(outer([(e,), (e,)]))
        q = null(rnd, dim, [axis])
        e = null(rnd, dim, [q])
        x, y = outer([(e,), (q,)]), outer([(q,), (e,)])
        pure.append([(u + v) % P for u, v in zip(x, y, strict=True)])
    a, b = rank(every), rank(pure)
    print(f"   CONTROL, symmetric of two (graviton): {a} covariant tensors, {b} reached: {a - b} left, the pull (e.p)^2")
    assert (a, b) == (20, 19)
    # a fermion in the cut: regular vertices times slash(q); real q with q^2 = - t scale
    lam = sp.symbols("lam", positive=True)
    sx, sz = sp.Matrix([[0, 1], [1, 0]]), sp.diag(1, -1)
    slash = lam * (3 * sx + 4 * sz)
    v1, v2 = sp.Matrix([[1 + lam, 2]]), sp.Matrix([3, 5 - lam])
    num = (v1 * slash * v2)[0]
    t = 25 * lam**2
    assert sp.limit(num, lam, 0) == 0 and sp.limit(num / t, lam, 0) == sp.oo
    bose = (v1 * v2)[0]
    print(f"   fermion in the cut: t A -> {sp.limit(num, lam, 0)} although A grows like 1/sqrt(t); CONTROL, boson: t A -> {sp.limit(bose, lam, 0)}")
    assert sp.limit(bose, lam, 0) != 0


if __name__ == "__main__":
    for part in (part1, part2, part3, part4, part5, part6, part7):
        part()

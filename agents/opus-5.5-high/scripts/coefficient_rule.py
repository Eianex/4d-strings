# ruff: noqa: E501
r"""Coefficients of W of the a2cubed class as genus-zero integrals with exact exponents (task coefficient-rule).

Two twist fields: on the cover z = w^2 the exponents of (w_i - w_j) and (w_i + w_j) differ by an integer m, on the left and on the right, so
(w_i - w_j)^a (w_i + w_j)^(a + m) = (z_i - z_j)^a (w_i + w_j)^m and the amplitude is a finite sum over the z plane, without any cover left:
   I = sum_t W_t int prod d^2z_i z_i^(a_i) (1 - z_i)^(b_i) prod_(i<j) (z_i - z_j)^(c_ij) x c.c.(with the right exponents).
`plane(amp, ids)` gives that sum as {exponents: weight}; exponents are tuples (((i, j), left, right), ...) of fractions, i < j, with point 0 at 1,
points 1..n integrated and point n + 1 at 0; (i, j) stands for z_i - z_j. The weights include 1/(4|z|) x 2 sheets per point.
"""

from collections import defaultdict
from fractions import Fraction as Fr

import numpy as np

LAMBDA = 2.2352613092955557


def frac(x):
    f = Fr(float(x)).limit_denominator(12)
    assert abs(float(f) - float(x)) < 1e-6, x
    return f


def powers(i, j, m, last):
    """(w_i + w_j)^m as {(power of w_i, power of w_j): coefficient}, m >= 0; w = 1 for the point 0."""
    out, c = {}, 1
    for k in range(m + 1):
        out[m - k, k] = c
        c = c * (m - k) // (k + 1)
    return out


def plane(amp, ids, acc=None):
    """(sum over the z plane, number n of integrated points, pieces before) for an ordering of the fields; twist fields first."""
    import higher_couplings_mc as mc

    if acc is None:
        acc, tw = mc.pieces(amp, ids)
    else:
        tw = True
    acc = {k: w for k, w in acc.items() if abs(w) > 1e-12}
    n = len(ids) - 3
    out = defaultdict(complex)
    for key, w in acc.items():
        if not tw:
            e = {(i, j): (frac(a), frac(b)) for (i, j, _), a, b in key if (i, j) != (0, n + 1)}      # that pair is 1 - 0
            out[tuple((p, *e[p]) for p in sorted(e))] += w
            continue
        zero = {nm[0]: [frac(a), frac(b)] for nm, a, b in key if nm[1] == "0"}
        minus = {nm[:2]: (frac(a), frac(b)) for nm, a, b in key if len(nm) == 3 and nm[2] == "-"}
        plus = {nm[:2]: (frac(a), frac(b)) for nm, a, b in key if len(nm) == 3 and nm[2] == "+"}
        base, sides = {}, [{(0,) * (n + 1): 1}, {(0,) * (n + 1): 1}]
        for p, (a, b) in minus.items():
            e = []
            for s, (x, y) in enumerate(((a, plus[p][0]), (b, plus[p][1]))):
                m = y - x
                assert m.denominator == 1, ("exponents of the two images do not differ by an integer", p, x, y)
                m = int(m)                                     # (w-w')^x (w+w')^y = (z-z')^min (w +- w')^|m|
                e.append(min(x, y))
                new = defaultdict(int)
                for mono, c in sides[s].items():
                    for (u, v), d in powers(*p, abs(m), n).items():
                        q = list(mono)
                        q[p[0]] += u
                        q[p[1]] += v
                        new[tuple(q)] += c * d * ((-1) ** v if m < 0 else 1)
                sides[s] = new
            base[p] = tuple(e)
        for ml, cl in sides[0].items():
            for mr, cr in sides[1].items():
                if not cl * cr:
                    continue
                e, ok = {}, True
                for i in range(1, n + 1):
                    a, b = zero[i][0] + ml[i], zero[i][1] + mr[i]
                    d = a - b
                    assert d.denominator == 1
                    if int(d) % 2:                             # the two sheets cancel
                        ok = False
                        break
                    e[i, n + 1] = ((a - 1) / 2, (b - 1) / 2)
                if ok:
                    e |= base
                    out[tuple((p, *e[p]) for p in sorted(e))] += w * cl * cr / 2**n
    return {k: w for k, w in out.items() if abs(w) > 1e-12}, n, len(acc)


def two(key):
    """Exponents (left, right) of higher_couplings_five.plane2 (x = z_1, y = z_2) and the sign from (z_1 - z_2) = -(y - x)."""
    e = {p: (a, b) for p, a, b in key}
    o = [(1, 3), (0, 1), (2, 3), (0, 2), (1, 2)]
    d = e[1, 2][0] - e[1, 2][1]
    return [e[p][0] for p in o], [e[p][1] for p in o], (-1) ** int(d)


def five(pieces, eps="1e-12", dps=40):
    """(value / (2 pi)^2 of a five-field coefficient, spread over the direction of the regulator)."""
    import higher_couplings_five as hf
    import mpmath as mp

    v = []
    with mp.workdps(dps):
        for dirs in (("1", "0.6180339", "-0.3819", "0.7548776", "0.5698"), ("0.31", "-0.83", "0.77", "0.2718", "-0.44")):
            tot = mp.mpc(0)
            for s in (1, -1):
                for k, w in pieces.items():
                    x, y, sg = two(k)
                    e = [s * mp.mpf(d) * mp.mpf(eps) for d in dirs]
                    tot += sg * mp.mpc(w) * hf.plane2([mp.mpf(a.numerator) / a.denominator + d for a, d in zip(x, e, strict=True)],
                                                      [mp.mpf(a.numerator) / a.denominator + d for a, d in zip(y, e, strict=True)]) / 2
            v.append(tot / (2 * mp.pi) ** 2)
        return complex(v[0]), float(abs(v[0] - v[1]))


def orders(amp, ids):
    """Orderings: twist fields first, every untwisted field once at w = 1."""
    tw = [i for i in ids if amp.al.tw[i]]
    ev = [i for i in ids if not amp.al.tw[i]]
    if not tw:
        return [tuple(ids)]
    return [(*tw, *ev[k:], *ev[:k]) for k in range(len(ev))]


def lam():
    import mpmath as mp

    return mp.gamma(mp.mpf(1) / 3) ** 3 / (2 * mp.sqrt(3) * mp.gamma(mp.mpf(2) / 3) ** 3)


__all__ = ["plane", "five", "orders", "frac", "lam", "np"]


# ---------------------------------------------------------------- integration point by point, exact
# Exact numbers: sums of rational x 2^(p/6) x 3^(q/2) x Lambda^l x pi^m kept as {(p, q, l, m): Fraction} with p in 0..5, q in 0..1.
def norm(c, p, q, lam_, m):
    c = Fr(c)
    c *= Fr(2) ** int(p // 6) * Fr(3) ** int(q // 2)
    return c, (int(p % 6), int(q % 2), int(lam_), int(m))


# Gamma(1/6) = 2^(-1/3) (3/pi)^(1/2) Gamma(1/3)^2; Gamma(2/3) = 2 pi / (3^(1/2) Gamma(1/3)); Gamma(5/6) = 2 pi / Gamma(1/6); Lambda = 3 Gamma(1/3)^6 / (16 pi^3)
# logs of Gamma(k/6), k = 1..6, in the basis (log 2, log 3, log pi, log Gamma(1/3))
H = Fr(1, 2)
G6 = {1: (-Fr(1, 3), H, -H, 2), 2: (0, 0, 0, 1), 3: (0, 0, H, 0), 4: (1, -H, 1, -1), 5: (Fr(4, 3), -H, Fr(3, 2), -2), 6: (0, 0, 0, 0)}


def gamma_log(x, sign):
    """Gamma(x)^sign as (rational, log vector); None if it is 1/Gamma(pole) = 0; raises on a pole."""
    x = Fr(x)
    if x.denominator == 1 and x <= 0:
        if sign > 0:
            raise ZeroDivisionError
        return None
    c = Fr(1)
    while x > 1:
        x -= 1
        c *= x
    while x <= 0:
        c /= x
        x += 1
    k = x * 6
    assert k.denominator == 1, x
    return (c if sign > 0 else 1 / c), tuple(sign * Fr(z) for z in G6[int(k)])


def triangle(a, b, abar, bbar):
    """int d^2z z^a (1-z)^b conj(...)  exactly: {(p, q, l, m): Fraction}, empty for zero."""
    c, v = Fr(1), [Fr(0)] * 4
    v[2] += 1
    for x, s in ((1 + a, 1), (1 + b, 1), (-1 - abar - bbar, 1), (-abar, -1), (-bbar, -1), (a + b + 2, -1)):
        g = gamma_log(x, s)
        if g is None:
            c = Fr(0)
            continue
        c *= g[0]
        v = [x + y for x, y in zip(v, g[1], strict=True)]
    if not c:
        return {}
    lg = v[3] / 6                                                # Gamma(1/3)^6 = 16 pi^3 Lambda / 3
    assert lg.denominator == 1, ("Gamma(1/3) power", v)
    two_, three, pi_ = v[0] + 4 * lg, v[1] - lg, v[2] + 3 * lg
    p, q = two_ * 6, three * 2
    assert p.denominator == 1 and q.denominator == 1 and pi_.denominator == 1, v
    c, k = norm(c, int(p), int(q), int(lg), int(pi_))
    return {k: c}


def mul(x, y):
    out = defaultdict(Fr)
    for (p, q, a, m), c in x.items():
        for (r, s, b, n), d in y.items():
            e, k = norm(c * d, p + r, q + s, a + b, m + n)
            out[k] += e
    return {k: v for k, v in out.items() if v}


def number(x):
    import math

    return math.fsum(float(c) * 2 ** (p / 6) * 3 ** (q / 2) * float(lam()) ** a * math.pi**m for (p, q, a, m), c in x.items())


def get(e, i, j):
    """Exponents of (z_i - z_j) and the sign (z_i - z_j)^(L - R) picks up when the stored pair is (j, i)."""
    if i < j:
        return e.get((i, j), (Fr(0), Fr(0))), 1
    a, b = e.get((j, i), (Fr(0), Fr(0)))
    return (a, b), (-1) ** int(a - b)


def eliminate(e, i, pts):
    """Integrate z_i out of prod (z_a - z_b)^e exactly: [(exact number or None for 0, new exponents)], or None if this point is not solvable."""
    rest = [j for j in pts if j != i]
    ex, sg = {}, 1
    for j in rest:
        (a, b), s = get(e, i, j)
        ex[j] = (a, b)
        sg *= s
    hard = [j for j in rest if any(x.denominator > 1 or x < 0 for x in ex[j])]
    if len(hard) > 2:
        return None
    soft = [j for j in rest if j not in hard and any(ex[j])]
    free = [j for j in rest if j not in hard and j not in soft]
    while len(hard) < 2:                                       # any other point can close the triangle (exponent 0 or a positive power)
        hard.append(soft.pop() if soft else free.pop())
    from math import comb

    a, b = hard
    kept = {p: v for p, v in e.items() if i not in p}
    left, right = {(0,) * (len(soft) + 1): 1}, {(0,) * (len(soft) + 1): 1}
    for s, c in enumerate(soft):                               # (z_i - z_c)^m = sum (z_i - z_a)^k (z_a - z_c)^(m - k)
        for side, x in enumerate((left, right)):
            m, new = int(ex[c][side]), {}
            for key, w in x.items():
                for k in range(m + 1):
                    q = list(key)
                    q[-1] += k
                    q[s] = m - k
                    new[tuple(q)] = new.get(tuple(q), 0) + w * comb(m, k)
            if side:
                right = new
            else:
                left = new
    out = []
    for kl, wl in left.items():
        for kr, wr in right.items():
            p, pb = ex[a][0] + kl[-1], ex[a][1] + kr[-1]
            q, qb = ex[b]
            try:
                v = triangle(p, q, pb, qb)
            except ZeroDivisionError:
                return None
            f, sign = dict(kept), sg * (-1) ** int(q - qb)

            def put(u, w, x, y, f=f):
                (g, h), s = get(f, u, w)
                f[min(u, w), max(u, w)] = (g + x, h + y)
                return 1 if u < w else (-1) ** int(x - y) * 1

            sign *= put(b, a, p + q + 1, pb + qb + 1)
            for s, c in enumerate(soft):
                sign *= put(a, c, Fr(kl[s]), Fr(kr[s]))
            f = {k: x for k, x in f.items() if any(x)}
            out.append(({k: x * sign * wl * wr for k, x in v.items()}, f))
    return out


def exact(e, pts, inner, memo=None):
    """Exact value of the integral over the points `inner` (others fixed; the last two are 1 and 0), or None if no order of integration works."""
    if not inner:
        return {(0, 0, 0, 0): Fr(1)}
    memo = {} if memo is None else memo
    key = (tuple(sorted(e.items())), inner)
    if key in memo:
        return memo[key]
    memo[key] = None
    for i in inner:
        r = eliminate(e, i, pts)
        if r is None:
            continue
        tot, ok = defaultdict(Fr), True
        for v, f in r:
            x = exact(f, tuple(j for j in pts if j != i), tuple(j for j in inner if j != i), memo)   # also for v = 0: a later pole would spoil the zero
            if x is None:
                ok = False
                break
            for k, c in mul(v, x).items():
                tot[k] += c
        if ok:
            memo[key] = {k: c for k, c in tot.items() if c}
            break
    return memo[key]


def value(pieces, n):
    """Sum of the pieces: {(p, q, l, m): float weight sum}, or None. The weights are kept as floats (signs times 1/sqrt 2, 1/sqrt 3, 2^-norm) and identified later."""
    tot, memo = 0.0, {}
    for k, w in pieces.items():
        x = exact({p: (a, b) for p, a, b in k if a or b}, tuple(range(n + 2)), tuple(range(1, n + 1)), memo)
        if x is None:
            return None
        tot += w * number(x)
    import math

    return complex(tot) / (2 * math.pi) ** n


def identify(r, tol=1e-9):
    """r = +-2^(n/6) 3^j x (small rational)?  (sign, n, j) or None."""
    import math

    if abs(r) < tol:
        return 0
    best = None
    for j in (0, 1, -1, 2, -2, 3, -3):
        x = 6 * (math.log2(abs(r)) - j * math.log2(3))
        if abs(x - round(x)) < 6 * tol / abs(r) + 1e-8:
            best = (1 if r > 0 else -1, round(x), j)
            break
    return best


# ---------------------------------------------------------------- the same on the cover, for two twist fields
O = "o"  # noqa: E741                                                        # the point w = 0; the others are (label, sign) for sign * w_label, w_0 = 1


def cover_terms(acc):
    """The pieces of higher_couplings_mc.pieces as exponents on the cover: {(label, O) or (i, j, s): (left, right)}, s = +1 for w_i - w_j, -1 for w_i + w_j."""
    out = []
    for key, w in acc.items():
        e = {}
        for nm, a, b in key:
            v = (frac(a), frac(b))
            if any(v):
                e[(nm[0], O) if nm[1] == "0" else (nm[0], nm[1], 1 if nm[2] == "-" else -1)] = v
        out.append((e, w))
    return out


def put(e, x, y, v):
    """Multiply by (x - y)^v (left and right exponents), x and y signed points or O: sign and power of 2 (times 6) produced."""
    if not any(v):
        return 1, 0
    d = int(v[0] - v[1])
    if x == O:
        x, y, s0 = y, x, -1
    else:
        s0 = 1
    if y == O:
        k, sg, two_ = (x[0], O), s0 * x[1], 0
    elif x[0] == y[0]:
        assert x[1] != y[1]
        k, sg, two_ = (x[0], O), s0 * x[1], int(6 * (v[0] + v[1]))
    elif x[0] < y[0]:
        k, sg, two_ = (x[0], y[0], x[1] * y[1]), s0 * x[1], 0
    else:
        k, sg, two_ = (y[0], x[0], x[1] * y[1]), -s0 * y[1], 0
    if k != (0, O):
        a = e.get(k, (Fr(0), Fr(0)))
        n = a[0] + v[0], a[1] + v[1]
        if any(n):
            e[k] = n
        else:
            e.pop(k, None)
    return (sg if d % 2 else 1), two_


def expand(ms, side):
    """prod over soft points of ((w - a) + (a - c))^m as {(m_c - k_c ..., sum k): coefficient}."""
    from math import comb

    cur = {(0,) * (len(ms) + 1): 1}
    for s, x in enumerate(ms):
        m, new = int(x[side]), {}
        for key, w in cur.items():
            for k in range(m + 1):
                q = list(key)
                q[-1] += k
                q[s] = m - k
                new[tuple(q)] = new.get(tuple(q), 0) + w * comb(m, k)
        cur = new
    return cur


def is_hard(v):
    return any(x.denominator > 1 or x < 0 for x in v)


def eliminate_cover(e, i):
    """Integrate w_i over the plane: [(exact number, exponents)], or None. First as a triangle on the cover, then on the z plane when the images match."""
    kept, near, sg0 = {}, {}, 1
    for k, v in e.items():
        if i not in k[:2]:
            kept[k] = v
        elif k[1] == O:
            near[O] = v
        else:
            j, s = (k[1], k[2]) if k[0] == i else (k[0], k[2])
            if k[0] != i and int(v[0] - v[1]) % 2:             # w_j - s w_i = -s (w_i - s w_j)
                sg0 *= -s
            near[j, s] = v
    hard = [p for p, v in near.items() if is_hard(v)]
    if len(hard) <= 2:
        soft = [p for p in near if p not in hard]
        spare = [O, (0, 1), (0, -1)]
        while len(hard) < 2:
            hard.append(soft.pop() if soft else next(p for p in spare if p not in hard))
        a, b = hard
        zero = (Fr(0), Fr(0))
        va, vb = near.get(a, zero), near.get(b, zero)
        r = _triangle(kept, a, b, va, vb, soft, [near[c] for c in soft], sg0)
        if r is not None:
            return r
    # z plane
    js = sorted({p[0] for p in near if p != O})
    zero = (Fr(0), Fr(0))
    info = {}
    for j in js:
        x, y = near.get((j, 1), zero), near.get((j, -1), zero)
        if any((x[s] - y[s]).denominator > 1 for s in (0, 1)):
            return None
        info[j] = x, y
    # (w-u)^x (w+u)^y = (z-u^2)^min * (w +- u)^|m|, for the left and for the right
    sides, base = [{(): 1}, {(): 1}], {}
    w0 = near.get(O, zero)
    from math import comb

    for j in js:
        x, y = info[j]
        base[j] = (min(x[0], y[0]), min(x[1], y[1]))
        for s in (0, 1):
            m = int(y[s] - x[s])
            new = defaultdict(int)
            for mono, c in sides[s].items():
                for k in range(abs(m) + 1):                    # power k of u_j
                    new[(*mono, k)] += c * comb(abs(m), k) * ((-1) ** k if m < 0 else 1)
            sides[s] = new
    out = []
    ab = {j: abs(int(info[j][1][0] - info[j][0][0])) for j in js}, {j: abs(int(info[j][1][1] - info[j][0][1])) for j in js}
    for ml, cl in sides[0].items():
        for mr, cr in sides[1].items():
            a = w0[0] + sum(ab[0].values()) - sum(ml)
            b = w0[1] + sum(ab[1].values()) - sum(mr)
            if not cl * cr or int(a - b) % 2:
                continue
            v0 = ((a - 1) / 2, (b - 1) / 2)
            hj = [j for j in js if is_hard(base[j])]
            f, sg = dict(kept), sg0
            for j, k, kb in zip(js, ml, mr, strict=True):
                sg *= put(f, (j, 1), O, (Fr(k), Fr(kb)))[0]
            if len(hj) > 2 or (len(hj) == 2 and is_hard(v0)):
                return None
            pts = {O: v0, **{j: base[j] for j in js}}
            hz = [p for p in pts if is_hard(pts[p])]
            sz = [p for p in pts if p not in hz]
            while len(hz) < 2:
                hz.append(sz.pop() if sz else next(p for p in (O, 0) if p not in hz))
            p, q = hz
            r = _triangle(f, ("z", p), ("z", q), pts.get(p, zero), pts.get(q, zero), [("z", c) for c in sz], [pts[c] for c in sz], sg)
            if r is None:
                return None
            out += [({k: x * cl * cr / 2 for k, x in num.items()}, g) for num, g in r]
    return out


def put_any(e, x, y, v):
    """put for signed points, or for squares ("z", label): z_x - z_y = (w_x - w_y)(w_x + w_y)."""
    if x[0] != "z":
        return put(e, x, y, v)
    x, y = x[1], y[1]
    if x == O or y == O:
        j, s = (y, -1) if x == O else (x, 1)
        if j == O:
            raise AssertionError
        put(e, (j, 1), O, (2 * v[0], 2 * v[1]))                # an even power: no sign from w -> -w
        return (s if int(v[0] - v[1]) % 2 else 1), 0
    a, t = put(e, (x, 1), (y, 1), v)
    b, u = put(e, (x, 1), (y, -1), v)
    return a * b, t + u


def _triangle(kept, a, b, va, vb, soft, ms, sg0):
    left, right, out = expand(ms, 0), expand(ms, 1), []
    for kl, wl in left.items():
        for kr, wr in right.items():
            p, pb, (q, qb) = va[0] + kl[-1], va[1] + kr[-1], vb
            try:
                v = triangle(p, q, pb, qb)
            except ZeroDivisionError:
                return None
            f, sg = dict(kept), sg0 * (-1) ** int(q - qb)
            s, t = put_any(f, b, a, (p + q + 1, pb + qb + 1))
            sg *= s
            for c, x, y in zip(soft, kl, kr, strict=False):
                s, u = put_any(f, a, c, (Fr(x), Fr(y)))
                sg, t = sg * s, t + u
            out.append((mul(v, {norm(1, t, 0, 0, 0)[1]: norm(1, t, 0, 0, 0)[0] * sg * wl * wr}), f))
    return out


def exact_cover(e, inner, memo):
    """Exact integral over w_i, i in inner, or None."""
    if not inner:
        assert not e, e
        return {(0, 0, 0, 0): Fr(1)}
    key = (tuple(sorted(e.items(), key=str)), inner)
    if key in memo:
        return memo[key]
    memo[key] = None
    for i in inner:
        r = eliminate_cover(e, i)
        if r is None:
            continue
        tot, ok = defaultdict(Fr), True
        for v, f in r:
            x = exact_cover(f, tuple(j for j in inner if j != i), memo)
            if x is None:
                ok = False
                break
            for k, c in mul(v, x).items():
                tot[k] += c
        if ok:
            memo[key] = {k: c for k, c in tot.items() if c}
            break
    return memo[key]


def coefficient(amp, ids, acc=None):
    """mu of the ordering `ids` without any integral, or None when the point-by-point integration gets stuck: (value, number of pieces)."""
    import math

    import higher_couplings_mc as mc

    n = len(ids) - 3
    if acc is None:
        acc, tw = mc.pieces(amp, ids)
    else:
        tw = True
    acc = {k: w for k, w in acc.items() if abs(w) > 1e-12}
    memo, tot = {}, 0.0
    if not tw:
        p = plane(amp, ids)[0]
        v = value(p, n)
        return v, len(acc)
    for e, w in cover_terms(acc):
        x = exact_cover(e, tuple(range(1, n + 1)), memo)
        if x is None:
            return None, len(acc)
        tot += w * number(x)
    return complex(tot) / (2 * math.pi) ** n, len(acc)

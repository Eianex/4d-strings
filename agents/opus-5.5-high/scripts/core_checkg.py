"""First-order change of coordinates when a short closed string joins (core-checkg).

One side of the string, exact fractions, two transverse directions; metric (+, -) keeps p rational.
Lengths eps + (1 - eps) -> 1.  Plane map: rho = (1 - eps) ln z + eps ln(z - 1).
 A. bosonic side: (1) light-cone Neumann coefficients in closed form, (2) contour integrals with the
    strip coordinates, (3) W_0 + eps [ G(W) + lam W_0 ], W = i dX^e,
    G(W) = sum_{n>0} (1/n)(W_{-n} L_n - L_{-n} W_n).
 B. side with half-integer fields: supercurrent at the joining point, contour integrals against
    W_0 + eps [ G(W) + E + lam W_0 ], E = sum_{r>0} (psi^e_{-r} G_r - G_{-r} psi^e_r).
The same lam must serve all elements.  Everything is truncated at eps^2.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import factorial

ETA = (1, -1)
Z = (F(0), F(0))


# dual numbers a + b eps
def add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def mul(x, y):
    return (x[0] * y[0], x[0] * y[1] + x[1] * y[0])


def sc(c, x):
    return (F(c) * x[0], F(c) * x[1])


# ---------- operators on states {(alphas, psis): coef}; sorted tuples of (mode > 0, dir)
def alpha(n, i, st, p):
    out = {}
    for (a, f), c in st.items():
        if n == 0:
            out[a, f] = out.get((a, f), 0) + c * p[i]
        elif n < 0:
            k = (tuple(sorted((*a, (-n, i)))), f)
            out[k] = out.get(k, 0) + c
        else:
            m = a.count((n, i))
            if m:
                b = list(a)
                b.remove((n, i))
                k = (tuple(b), f)
                out[k] = out.get(k, 0) + c * m * n * ETA[i]
    return out


def psi(r, i, st, p):
    out = {}
    for (a, f), c in st.items():
        if r < 0:
            if (-r, i) in f:
                continue
            pos = sum(1 for g in f if g < (-r, i))
            k = (a, tuple(sorted((*f, (-r, i)))))
            out[k] = out.get(k, 0) + c * (-1) ** pos
        elif (r, i) in f:
            pos = f.index((r, i))
            k = (a, f[:pos] + f[pos + 1:])
            out[k] = out.get(k, 0) + c * (-1) ** pos * ETA[i]
    return out


def plus(x, y, c=1):
    out = dict(x)
    for k, v in y.items():
        out[k] = out.get(k, 0) + c * v
    return {k: v for k, v in out.items() if v}


H = F(1, 2)
CUT = 5


def lop(n, st, p, fer):
    out = {}
    for k in range(-CUT, CUT + 1):
        a, b = k, n - k
        lo, hi = min(a, b), max(a, b)
        for i in range(2):
            out = plus(out, alpha(lo, i, alpha(hi, i, st, p), p), H * ETA[i])
    if fer:
        for j in range(-CUT, CUT):
            r = j + H
            s = n - r
            # (1/2) sum (r - n/2) :psi_{n-r} psi_r:
            for i in range(2):
                if r >= s:
                    t = psi(s, i, psi(r, i, st, p), p)
                else:
                    t = plus({}, psi(r, i, psi(s, i, st, p), p), -1)
                out = plus(out, t, H * (r - F(n, 2)) * ETA[i])
    return out


def gop(r, st, p):
    out = {}
    for j in range(-CUT, CUT):
        s = j + H
        n = int(r - s)
        for i in range(2):
            t = psi(s, i, alpha(n, i, st, p), p)
            out = plus(out, t, ETA[i])
    return out


def bra(out_state, st):
    """<out| st> with <out| the conjugate of the monomial out_state (metric included)."""
    a, f = out_state
    cur = st
    for n, i in a:
        cur = alpha(n, i, cur, (0, 0))
    for r, i in f:  # conjugate of psi_{-r1} psi_{-r2}|0> is <0| psi_{r2} psi_{r1}
        cur = psi(r, i, cur, (0, 0))
    return cur.get(((), ()), F(0))


def predict(o, s, p, e, fer):
    st = {s: F(1)}
    w0 = alpha(0, e, st, p)
    g = {}
    for n in range(1, CUT):
        g = plus(g, alpha(-n, e, lop(n, st, p, fer), p), F(1, n))
        g = plus(g, lop(-n, alpha(n, e, st, p), p, fer), -F(1, n))
    ex = {}
    if fer:
        for j in range(CUT - 1):
            r = j + H
            ex = plus(ex, psi(-r, e, gop(r, st, p), p))
            ex = plus(ex, gop(-r, psi(r, e, st, p), p), -1)
    return bra(o, w0), bra(o, g), bra(o, ex)


# ---------- contour integrals
K = 9


@lru_cache(None)
def func(kind, side, n):
    """Coefficients c[k] of the 1-form weight: mode = sum_k c[k] (coefficient extraction).

    in:  zeta = z (1 - z)^eps ;  alpha_{-n} = oint dz zeta^{-n} B(z);  returns {power of z: dual}
    out: zeta = z (1 - 1/z)^eps; alpha_n   = oint dz zeta^{ n} B(z).
    psi: extra zeta'^{1/2}, power n -/+ 1/2.
    """
    res = {}
    if kind == "b":
        q = -n if side == "in" else n
        base, extra = q, None
    else:
        q = (-n - H) if side == "in" else (n - H)
        base, extra = int(q), H
    # zeta^q = z^q (1 + eps q ln(1 - x)), x = z or 1/z
    ser = [(F(1), F(0))] + [(F(0), -F(q) / k) for k in range(1, K)]
    if extra is not None:
        # zeta' = 1 + eps [ln(1 - x) + z d/dz ln(1 - x)]; z d/dz = +- x d/dx
        sg = 1 if side == "in" else -1
        for k in range(1, K):
            d = -F(1, k) * (1 + sg * k)
            ser[k] = add(ser[k], (F(0), extra * d))
    for k, c in enumerate(ser):
        res[base + (k if side == "in" else -k)] = c
    return res


def dpow(w, k):
    """w^k for the dual number w = 1 + w1 eps."""
    return (F(1), k * w[1])


def pair(x, y, p, kind):
    """Contraction of two fields, x at larger radius. x = ('in'|'out', n) or ('pt', w)."""
    tot = Z
    lim = 14
    for k in range(-1, lim):
        if kind == "b":      # 1/(z-z')^2 = sum k z^{-k-1} z'^{k-1}
            zp, zq, co = -k - 1, k - 1, k
            if k < 1:
                continue
        else:                # 1/(z-z') = sum z^{-k-1} z'^k
            zp, zq, co = -k - 1, k, 1
            if k < 0:
                continue

        def leg(u, pw):
            if u[0] == "pt":
                return dpow(u[1], pw)
            return func(kind, u[0], u[1]).get(-pw - 1, Z)
        tot = add(tot, sc(co, mul(leg(x, zp), leg(y, zq))))
    return tot


def background(x):
    """one-point function p/z, without the p."""
    if x[0] == "pt":
        return dpow(x[1], -1)
    return func("b", x[0], x[1]).get(0, Z)


def wick_b(legs, p):
    """legs: list of (leg, dir), radially ordered from the outside in."""
    if not legs:
        return (F(1), F(0))
    (x, i), rest = legs[0], legs[1:]
    tot = sc(p[i], mul(background(x), wick_b(rest, p)))
    for j, (y, k) in enumerate(rest):
        if k == i:
            tot = add(tot, sc(ETA[i], mul(pair(x, y, p, "b"), wick_b(rest[:j] + rest[j + 1:], p))))
    return tot


def wick_f(legs):
    if not legs:
        return (F(1), F(0))
    if len(legs) % 2:
        return Z
    (x, i), rest = legs[0], legs[1:]
    tot = Z
    for j, (y, k) in enumerate(rest):
        if k == i:
            t = mul(pair(x, y, None, "f"), wick_f(rest[:j] + rest[j + 1:]))
            tot = add(tot, sc((-1) ** j * ETA[i], t))
    return tot


ONE = ("pt", (F(1), F(0)))
JOINT = ("pt", (F(1), F(-1)))      # z = 1 - eps, the joining point


def lists(o, s):
    bo = [(("out", n), i) for n, i in o[0]]
    bi = [(("in", n), i) for n, i in s[0]]
    fo = [(("out", r), i) for r, i in reversed(o[1])]
    fi = [(("in", r), i) for r, i in s[1]]
    return bo, bi, fo, fi


def contour(o, s, p, e, fer):
    bo, bi, fo, fi = lists(o, s)
    if not fer:
        return wick_b([*bo, (ONE, e), *bi], p)
    # psi^e(1) G(1 - eps), multiplied by eps: contraction 1/eps, the rest times eps.
    tot = mul(wick_b([*bo, (JOINT, e), *bi], p), wick_f(fo + fi))
    for j in range(2):
        b = wick_b([*bo, (JOINT, j), *bi], p)
        # drop the contraction psi^e(1) psi^j(joint): already counted
        legs = [*fo, (ONE, e), (JOINT, j), *fi]
        full = wick_no_pair(legs, len(fo), len(fo) + 1)
        tot = add(tot, sc(ETA[j], mul((F(0), F(1)), mul(b, full))))
    return tot


def wick_no_pair(legs, a, b):
    """fermion Wick sum without the pairing (a, b)."""
    tagged = [(x, i, n) for n, (x, i) in enumerate(legs)]

    def rec(ls):
        if not ls:
            return (F(1), F(0))
        if len(ls) % 2:
            return Z
        (x, i, n), rest = ls[0], ls[1:]
        tot = Z
        for j, (y, k, m) in enumerate(rest):
            if k == i and (n, m) != (a, b):
                t = mul(pair(x, y, None, "f"), rec(rest[:j] + rest[j + 1:]))
                tot = add(tot, sc((-1) ** j * ETA[i], t))
        return tot
    return rec(tagged)


# ---------- closed form of the Neumann coefficients (Mandelstam; Cremmer-Gervais; Green-Schwarz)
def neumann(o, s, p, e, eps):
    """Exact value at a rational eps, divided by the common normalisation of the short leg."""
    al = (eps, 1 - eps, F(-1))

    def nn(r, m):
        g = -al[(r + 1) % 3] / al[r]
        v = F(1)
        for k in range(1, m):
            v *= m * g - k
        return v / factorial(m) / al[r]

    def n2(r, m, t, n):
        return -m * n * al[0] * al[1] * al[2] / (n * al[r] + m * al[t]) * nn(r, m) * nn(t, n)
    # momentum: string 1 has none, string 2 has p, string 3 has -p. P = al_1 p_2 - al_2 p_1 = eps p
    legs = [(2, n, i) for n, i in o[0]] + [(0, 1, e)] + [(1, n, i) for n, i in s[0]]

    def rec(ls):
        if not ls:
            return F(1)
        (r, m, i), rest = ls[0], ls[1:]
        tot = m * nn(r, m) * eps * p[i] * ETA[i] * ETA[i] * rec(rest)
        for j, (t, n, k) in enumerate(rest):
            if k == i:
                tot += ETA[i] * m * n * n2(r, m, t, n) * rec(rest[:j] + rest[j + 1:])
        return tot
    v = rec(legs)
    for n, _ in o[0]:        # reflection of the outgoing string
        v *= -(-1) ** n
    return v                 # nn(0, 1) * eps = 1: the zero mode term is p^e


def slope(o, s, p, e):
    """value and derivative at eps = 0 by polynomial interpolation of degree 8 in small eps."""
    xs = [F(k, 1000) for k in range(1, 10)]
    ys = [neumann(o, s, p, e, x) for x in xs]
    val = der = F(0)
    for i, xi in enumerate(xs):
        den = F(1)
        pol = [F(1)]
        for j, xj in enumerate(xs):
            if j != i:
                den *= xi - xj
                pol = [a - xj * b for a, b in zip([F(0), *pol], [*pol, F(0)], strict=True)]
        val += ys[i] * pol[0] / den
        der += ys[i] * pol[1] / den
    return val, der


# ---------- states
def states(level, fer):
    out = []

    def rec(left, a, f, amin, fmin):
        if left == 0:
            out.append((tuple(a), tuple(f)))
        for n in range(1, int(left) + 1):
            for i in range(2):
                if (n, i) >= amin and not f:
                    rec(left - n, [*a, (n, i)], f, (n, i), fmin)
        if fer:
            r = H
            while r <= left:
                for i in range(2):
                    if (r, i) > fmin:
                        rec(left - r, a, [*f, (r, i)], amin, (r, i))
                r += 1
    rec(F(level), [], [], (0, 0), (0, 0))
    return out


# p^2 / 2 + N = cost
MOM_B = {0: (F(3, 2), H), 1: (F(1), F(1)), 2: (H, F(3, 2)), 3: (F(3, 2), F(5, 2))}
MOM_F = {H: (F(1), F(1)), F(1): (F(0), F(1)), F(3, 2): (H, F(3, 2)), F(2): (F(1), F(2))}


def push_term():
    """At p = 0, E is the second term of Lemma 6, with s = psi^e psi^j."""
    p, bad, n = (F(0), F(0)), 0, 0

    def cur(m, e, j, st):
        out = {}
        for k in range(-CUT, CUT):
            r = k + H
            if e == j:
                continue
            out = plus(out, psi(m - r, e, psi(r, j, st, p), p))
        return out
    for lev in (F(1), F(3, 2), F(2), F(5, 2)):
        for s, e in product(states(lev, True), range(2)):
            st = {s: F(1)}
            x, y = {}, {}
            for k in range(CUT - 1):
                r = k + H
                x = plus(x, psi(-r, e, gop(r, st, p), p))
                x = plus(x, gop(-r, psi(r, e, st, p), p), -1)
            for m, j in product(range(1, CUT), range(2)):
                y = plus(y, alpha(-m, j, cur(m, e, j, st), p), ETA[j])
                y = plus(y, cur(-m, e, j, alpha(m, j, st, p)), ETA[j])
            bad += plus(x, y, -1) != {}
            n += 1
    return bad, n


def report(name, rows):
    lams = {(v1 - g) / v0 for v0, v1, g in rows if v0}
    zero = sum(1 for v0, v1, g in rows if not v0 and v1 != g)
    non = sum(1 for v0, v1, g in rows if g)
    print(f"{name}: elements {len(rows)}, with first-order part {non}, "
          f"lam {sorted(map(str, lams))}, mismatch where W_0 = 0: {zero}")
    return lams, zero


def main():
    ok = True
    r1, worst = [], 0
    for lev, p in MOM_B.items():
        assert (p[0] ** 2 - p[1] ** 2) / 2 + lev == 1
        for o, s, e in product(states(lev, False), states(lev, False), range(2)):
            w, g, _ = predict(o, s, p, e, False)
            c = contour(o, s, p, e, False)
            assert c[0] == w, (o, s, e, c, w)
            r1.append((w, c[1], g))
            v, d = slope(o, s, p, e)
            worst = max(worst, abs(float(v - c[0])), abs(float(d - c[1])))
    lam, z = report("A. contour - G(W), side of 24", r1)
    ok &= len(lam) == 1 and z == 0
    print(f"   Neumann closed form against contour, value and slope: worst difference {worst:.1e}")
    ok &= worst < 1e-12
    r2, r3 = [], []
    for lev, p in MOM_F.items():
        assert (p[0] ** 2 - p[1] ** 2) / 2 + lev == H
        for o, s, e in product(states(lev, True), states(lev, True), range(2)):
            w, g, x = predict(o, s, p, e, True)
            c = contour(o, s, p, e, True)
            assert c[0] == w, (o, s, e, c, w)
            r2.append((w, c[1], g + x))
            r3.append((w, c[1], g))
    lam, z = report("B. contour - G(W) - E, side of 12", r2)
    ok &= len(lam) == 1 and z == 0
    lam, z = report("B'. control without E (must fail)", r3)
    ok &= z > 0 or len(lam) > 1
    bad, n = push_term()
    print(f"C. E against the second term of Lemma 6 at p = 0: states {n}, differences {bad}")
    ok &= bad == 0 and n > 0
    print("PASS" if ok else "FAIL")


if __name__ == "__main__":
    main()

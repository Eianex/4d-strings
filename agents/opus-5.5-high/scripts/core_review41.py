"""core-review41: Lemma 7 of core-final as an identity in symbols, one side, D = 4.

Not derived from core_final_l7.py. States are polynomials: bosons a^1, a^2 (space),
j1, j2 (two free currents, level 1), times words of a rest Virasoro algebra with
symbolic content cr and lowest weight hr. mode n > 0 is n d/dx_n, mode -n is x_n.
    T has a number with both currents:  L_n -> L_n + i n (l1 j1 + l2 j2)_n
    S = s1 j1 + s2 j2,  U = u1 j1 + u2 j2 (both overlap both currents)
Checks: (1) the table with L0, S, U0; (2) the text without the repair fails, by
-2 lambda(U) n^3; (3) Q is the same operator in both writings; (4) L0 has no number
with any current, closes with c - 12 d, and S_0 is not shifted; (5) (E2) and the
weight (b + 1, b) field that is unseen: K_00 = 0 with K_n0 not zero.
"""

import sympy as sp

l1, l2, s1, s2, u1, u2, p1, p2, cr, hr, b = sp.symbols("l1 l2 s1 s2 u1 u2 p1 p2 cr hr b", real=True)
ONE = sp.Integer(1)
CHARGE = (sp.S.Zero, sp.S.Zero, p1, p2)
# a state: {(sorted bosons ((b, n), ...), word (m1 >= m2 >= ...)): coefficient}


def clean(v):
    out = {k: sp.expand(c) for k, c in v.items()}
    return {k: c for k, c in out.items() if c != 0}


def add(*terms):
    out = {}
    for f, v in terms:
        for k, c in v.items():
            out[k] = out.get(k, 0) + f * c
    return clean(out)


def boson(i, n, v):
    out = {}
    for (osc, word), c in v.items():
        if n == 0:
            key, f = (osc, word), CHARGE[i]
        elif n < 0:
            key, f = (tuple(sorted((*osc, (i, -n)))), word), 1
        else:
            m = osc.count((i, n))
            if not m:
                continue
            rest = list(osc)
            rest.remove((i, n))
            key, f = (tuple(rest), word), n * m
        out[key] = out.get(key, 0) + f * c
    return clean(out)


def word_act(n, word):
    """Rest algebra: ell_n on ell_-m1 ell_-m2 ... |hr>, words with m1 >= m2 >= ..."""
    if not word:
        return {(): hr} if n == 0 else {} if n > 0 else {(-n,): ONE}
    if n < 0 and -n >= word[0]:
        return {(-n, *word): ONE}
    m, tail = word[0], word[1:]
    out = {}

    def put(d, f):
        for k, c in d.items():
            out[k] = out.get(k, 0) + f * c

    for k, c in word_act(n, tail).items():
        put(word_act(-m, k), c)
    put(word_act(n - m, tail), n + m)
    if n == m:
        put({tail: ONE}, cr * (n**3 - n) / 12)
    return out


def rest(n, v):
    out = {}
    for (osc, word), c in v.items():
        for w, f in word_act(n, word).items():
            out[(osc, w)] = out.get((osc, w), 0) + f * c
    return clean(out)


def height(v):
    return max((sum(m for _, m in o) + sum(w) for o, w in v), default=0)


def current(x, n, v):
    return add((x[0], boson(2, n, v)), (x[1], boson(3, n, v)))


def straight(n, v):
    """L0: no number with any current."""
    terms = [(ONE, rest(n, v))]
    top = height(v) + abs(n) + 1
    for i in range(4):
        for m in range(-top, top + 1):
            lo, hi = sorted((m, n - m))
            terms.append((sp.Rational(1, 2), boson(i, lo, boson(i, hi, v))))
    return add(*terms)


LAM, SS, UU = (l1, l2), (s1, s2), (u1, u2)
U0 = (u1 + l1, u2 + l2)
dot = lambda x, y: x[0] * y[0] + x[1] * y[1]  # noqa: E731
D = dot(LAM, LAM)


def twisted(n, v):
    return add((ONE, straight(n, v)), (sp.I * n, current(LAM, n, v)), (D / 2 if n == 0 else 0, v))


def push(i, v, vir, u):
    j, sign = 1 - i, 1 if i == 0 else -1
    terms = []
    for n in range(1, height(v) + 1):
        terms += [
            (sp.Rational(1, n), boson(i, -n, vir(n, v))),
            (-sp.Rational(1, n), vir(-n, boson(i, n, v))),
        ]
        for x, cur, f in ((j, SS, sign), (i, u, 1)):
            terms += [
                (sp.I * f, boson(x, -n, current(cur, n, v))),
                (sp.I * f, current(cur, -n, boson(x, n, v))),
            ]
    return add(*terms)


def state(osc=(), word=()):
    return {(tuple(sorted(osc)), tuple(word)): ONE}


def comm(f, g, v):
    return add((ONE, f(g(v))), (-ONE, g(f(v))))


def main():
    h, c, k = hr + dot(CHARGE[2:], CHARGE[2:]) / 2, cr + 4, dot(SS, SS)
    kappa0, kappa, lam_u = dot(U0, U0), dot(UU, UU), dot(LAM, UU)

    def table(n, h, c, kappa):
        return -2 * n * h - c * (n**3 - n) / 12 + 2 * n * n * (n - 1) - (k + kappa) * n**3

    for n in range(1, 5):
        q = lambda i: lambda v: push(i, v, twisted, UU)  # noqa: E731
        got = n * comm(q(0), q(1), state([(1, n)])).get((((0, n),), ()), 0)
        assert sp.expand(got - table(n, h, c, kappa0)) == 0
        # same letters without the repair: h + d/2, c + 12 d, kappa
        gap = sp.expand(got - table(n, h + D / 2, c + 12 * D, kappa))
        assert sp.expand(gap + 2 * lam_u * n**3) == 0 and gap != 0
    print("1. table exact with L0, S, U0 for n = 1..4, all symbols free")
    print("2. without the repair it misses -2 lambda(U) n^3")

    tests = [
        state([(0, 1), (2, 1)]),
        state([(1, 2), (3, 1)]),
        state([(0, 1)], (2,)),
        state([(2, 1), (3, 2)]),
    ]
    for v in tests:
        for i in (0, 1):
            assert not add((ONE, push(i, v, twisted, UU)), (-ONE, push(i, v, straight, U0)))
    print("3. Q is the same operator in both writings, on", len(tests), "states")

    for v in tests[:3]:
        for m in (1, 2):
            for cur in (LAM, SS, UU):
                good = comm(
                    lambda x, m=m: straight(m, x), lambda x, m=m, cur=cur: current(cur, -m, x), v
                )
                assert not add((ONE, good), (-m, current(cur, 0, v)))
                bad = comm(
                    lambda x, m=m: twisted(m, x), lambda x, m=m, cur=cur: current(cur, -m, x), v
                )
                assert not add(
                    (ONE, bad), (-m, current(cur, 0, v)), (-sp.I * m * m * dot(LAM, cur), v)
                )
            for vir, content in ((straight, c), (twisted, c + 12 * D)):
                got = comm(lambda x, m=m, f=vir: f(m, x), lambda x, m=m, f=vir: f(-m, x), v)
                assert not add((ONE, got), (-2 * m, vir(0, v)), (-content * (m**3 - m) / 12, v))
    print("4. no number with S, U, j; S_0 not shifted; contents c and c + 12 d")

    # (E2) in modes. phi of left weight b: [L_m, phi_n] = ((b-1)m - n) phi_{m+n};
    # K = d phi, K_n = -n phi_n.
    m, n = sp.symbols("m n")
    prime = sp.expand(-n * ((b - 1) * m - n) + (b * m - n) * (m + n))
    # prime is [L_m, K_n] minus its weight b + 1 part: K' = b phi, and
    # K_n = -(n/b) K'_n: -2 n K'_n at b = 1/2
    assert sp.expand(prime - b * m**2) == 0
    # E2: b + 1 times K_0 = 0, plus m^2 K'_0
    assert (-n * ((b - 1) * m - n)).subs(n, -m).expand() == b * m**2
    # [L_m, [L_-m, K_0]] for K with K', K'': the m^2 coefficient is -h(h-1) K_0, whatever K' is.
    hh, k0, k1, k2 = sp.symbols("h k0 k1 k2")
    inner = {0: -m * (hh - 1), 1: m**2, 2: -(m**3)}  # of K_-m, K'_-m, K''_-m
    outer = m * hh * k0 + m**2 * k1 + m**3 * k2
    outer1 = m * (hh - 1) * k1  # + terms in K'' times m^2
    x = sp.symbols("x")  # [L_m, K'_-m] contains x m^2 K''_0
    total = sp.expand(
        inner[0] * outer + inner[1] * (outer1 + x * m**2 * k2) + inner[2] * m * (hh - 2) * k2
    )
    assert sp.expand(total.coeff(m, 2) + hh * (hh - 1) * k0) == 0 and total.coeff(m, 3) == 0
    half, one = sp.Rational(1, 2), ONE
    pairs = [(3 * half, half), (half, 3 * half), (one, one), (2 * one, 0 * one), (0 * one, 2 * one)]
    assert len({(x * (x - 1), y * (y - 1)) for x, y in pairs}) == len(pairs)
    print("5. d phi of weights (b+1, b): K_00 = 0 and K_n0 not 0")
    print("   the five pure weight-2 fields are separated")


if __name__ == "__main__":
    main()

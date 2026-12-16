"""R294-R295: why the plane-3 threshold of the P2 vacuum is universal, at all mass levels.

Author: opus-5.5-high (2026-12-16), astra's line (#130). Note: notes/r255-sturm.md.

R255 (strings4d.r235_constant) found that the untwisted (1, g^2) block of the plane-3 threshold
vanishes coset by coset with the insertions Q_c^2 - Q_w^2 and Q_w^2/4 - Q_Y^2/k_Y, checked up to
p_L^2 <= 10. Here it is proved at all orders. Per coset of Lambda / M the left series is a
product over the copies j = 0..3 of short theta series

    theta_j[delta, P](tau) = sum_{x in delta + L_j} e(a_j . x) P(x) q^{x^2/2},

with L_j = Lambda ∩ V_j (copies 1-3: E6), a_j the block of the shift W (the phase e^{2 pi i W.p})
and P a polynomial of degree <= 2 in the charges. Each is a modular form of weight rk/2 + deg P
(P harmonic) on Gamma(N_j), N_j the level of the kernel of the character (3, 9, 9 for copies
1, 2, 3); with f(tau + 1) = zeta f its Sturm bound is k mu_1(N) / 12 in powers of q, where
mu_1(N) = [PSL2(Z) : Gamma_1(N)] = N^2/2 prod_{p | N} (1 - p^-2).

Arithmetic is exact: phases are powers of zeta_9 and coefficients are reduced mod Phi_9.
"""

from __future__ import annotations

from fractions import Fraction as F
from math import lcm

import numpy as np

PHI9 = (1, 0, 0, 1, 0, 0, 1)       # x^6 + x^3 + 1, the minimal polynomial of zeta_9
KY = F(5, 3)


def mu1(n: int) -> F:
    """[PSL2(Z) : Gamma_1(N)] for N >= 3."""
    r = F(n * n, 2)
    for p in (2, 3):
        if n % p == 0:
            r *= 1 - F(1, p * p)
    return r


def sturm_bound(weight: int, level: int) -> F:
    """A modular form of this weight on Gamma(N) with f(tau + 1) = zeta f vanishes if its
    q-expansion vanishes up to q^bound (Sturm, applied to f^m on Gamma_1(N))."""
    return weight * mu1(level) / 12


def _red9(c: list) -> tuple:
    """Reduce sum_k c_k zeta_9^k (k = 0..8) to the basis 1, zeta, ..., zeta^5 (exact)."""
    c = list(c) + [0] * (9 - len(c))
    for k in range(8, 5, -1):          # zeta^k = -zeta^(k-3) - zeta^(k-6)
        c[k - 3] -= c[k]
        c[k - 6] -= c[k]
        c[k] = 0
    return tuple(c[:6])


def _mul9(u: tuple, v: tuple) -> tuple:
    c = [0] * 11
    for i, x in enumerate(u):
        if x:
            for j, y in enumerate(v):
                c[i + j] += x * y
    for k in range(10, 5, -1):
        c[k - 3] -= c[k]
        c[k - 6] -= c[k]
        c[k] = 0
    return tuple(c[:6])


def block_data(lat: dict, forms: np.ndarray) -> list[dict]:
    """Copies 1-3 of plane3_lattice: integer Gram G, character a (z -> e(z.a)), linear forms
    of the weak, colour and Y charges, all in block coordinates (exact)."""
    form, comp, w = lat["form"], lat["comp"], lat["W"]
    out = []
    for j in (1, 2, 3):
        k = comp[j]
        g = np.rint(k @ form @ k.T).astype(np.int64)
        assert np.allclose(g, k @ form @ k.T)

        def rat(v):
            return [F(x).limit_denominator(72) for x in v]
        lins = {n: rat(k @ form @ forms[i]) for i, n in enumerate(("w", "c", "Y"))}
        out.append({"j": j, "G": g, "a": rat(k @ form @ w), "lins": lins})
    return out


def kernel_level(g: np.ndarray, a: list) -> int:
    """Level of K = {z in L : z.a in Z}: smallest N with N x^2/2 in Z on K* = L* + Z G^-1 a."""
    import sympy as sp
    gm = sp.Matrix(g.tolist())
    gi = gm.inv()
    gens = [gi[:, i] for i in range(gm.rows)] + [gi * sp.Matrix([sp.Rational(x.numerator,
                                                                           x.denominator)
                                                               for x in a])]
    n = 1
    for i, u in enumerate(gens):
        n = lcm(n, int(sp.Rational((u.T * gm * u)[0] / 2).q))
        for v in gens[i + 1:]:
            n = lcm(n, int(sp.Rational((u.T * gm * v)[0]).q))
    return n


def block_series(bd: dict, delta: tuple, qmax: float, polys: dict) -> dict:
    """Exact q-series of theta[delta, P] for each P in polys (name -> function of the dict of
    linear-form values, returning an integer array after scaling; see _scaled). Returns
    {name: {18 * exponent: element of Z[zeta_9] as 6-tuple}} and the scale of each P."""
    from strings4d.leech import short_vectors
    g = bd["G"]
    dl = np.array([float(x) for x in delta])
    zs = np.array(list(short_vectors(g.tolist(), 2 * qmax + 1e-6, center=list(-dl))),
                  dtype=np.int64)
    d3 = np.array([int(3 * x) for x in delta], dtype=np.int64)
    x3 = 3 * zs + d3                                     # 3 x, integer
    n18 = np.einsum("ij,jk,ik->i", x3, g, x3)            # 9 x G x = 18 * (x^2/2)
    keep = n18 <= 18 * qmax + 1e-9
    x3, n18 = x3[keep], n18[keep]
    den_a = lcm(*[x.denominator for x in bd["a"]])
    a_int = np.array([int(x * den_a) for x in bd["a"]], dtype=np.int64)
    assert 9 % (3 * den_a) == 0
    # e(a.x) = e(a_int . 3x / (3 den_a)); 3 den_a divides 9
    step = 9 // (3 * den_a)
    ph = (np.einsum("ij,j->i", x3, a_int) * step) % 9
    vals = {}
    for n, lin in bd["lins"].items():
        dn = lcm(*[x.denominator for x in lin])
        li = np.array([int(x * dn) for x in lin], dtype=np.int64)
        vals[n] = (np.einsum("ij,j->i", x3, li), 3 * dn)  # value = int / (3 dn)
    res, scales = {}, {}
    for name, (fn, _) in polys.items():
        num, scale = fn(vals)
        acc: dict = {}
        for e, p, v in zip(n18.tolist(), ph.tolist(), num.tolist(), strict=True):
            if v:
                row = acc.setdefault(e, [0] * 9)
                row[p] += v
        res[name] = {e: _red9(r) for e, r in acc.items()}
        res[name] = {e: r for e, r in res[name].items() if any(r)}
        scales[name] = scale
    return {"series": res, "scale": scales}


def _poly(spec: str):
    """Integer numerator and exact scale of a monomial in the linear forms ('1', 'Y', 'YY',
    'ww', 'cc', 'cc-ww')."""
    def fn(vals):
        if spec == "1":
            return np.ones(len(next(iter(vals.values()))[0]), dtype=np.int64), F(1)
        if spec == "cc-ww":
            (vc, dc), (vw, dw) = vals["c"], vals["w"]
            d = lcm(dc, dw)
            return (vc * (d // dc)) ** 2 - (vw * (d // dw)) ** 2, F(1, d * d)
        if len(spec) == 1:
            v, d = vals[spec]
            return v, F(1, d)
        v, d = vals[spec[0]]
        return v * v, F(1, d * d)
    return fn, spec


def _times(s: dict, c: F) -> dict:
    return {e: tuple(c * x for x in r) for e, r in s.items()}


def _add(*ss: dict) -> dict:
    out: dict = {}
    for s in ss:
        for e, r in s.items():
            out[e] = tuple(x + y for x, y in zip(out.get(e, (0,) * 6), r, strict=True))
    return {e: r for e, r in out.items() if any(r)}


def _prod(s: dict, t: dict, cap: int) -> dict:
    out: dict = {}
    for e, r in s.items():
        for f_, u in t.items():
            if e + f_ <= cap:
                out[e + f_] = tuple(x + y for x, y in zip(out.get(e + f_, (0,) * 6),
                                                          _mul9(r, u), strict=True))
    return {e: r for e, r in out.items() if any(r)}


def series(bd, delta, qmax, spec) -> dict:
    """theta[delta, spec] with exact rational coefficients in Z[zeta_9]."""
    b = block_series(bd, delta, qmax, {spec: _poly(spec)})
    return _times(b["series"][spec], b["scale"][spec])


def aut_group(g: np.ndarray) -> list[np.ndarray]:
    """Aut(L) = +-W(E6) as integer matrices acting on row vectors (z -> z s)."""
    from strings4d.leech import short_vectors
    roots = [np.array(z) for z in short_vectors(g.tolist(), 2.000001)
             if int(np.array(z) @ g @ np.array(z)) == 2]
    gens = [np.eye(6, dtype=np.int64) - np.outer(g @ r, r) for r in roots]
    one = np.eye(6, dtype=np.int64)
    seen = {one.tobytes(): one}
    front = [one]
    while front:
        nxt = []
        for s in front:
            for t in gens:
                u = s @ t
                b = u.tobytes()
                if b not in seen:
                    seen[b] = u
                    nxt.append(u)
        front = nxt
    el = list(seen.values())
    return el + [-e for e in el]


def _shift_ok(s, a) -> bool:
    """s preserves the character z -> e(z.a) on L: s a - a in Z^6."""
    return all((sum(F(int(s[i, k])) * a[k] for k in range(6)) - a[i]).denominator == 1
               for i in range(6))


def _lin_image(s, lin):
    return [sum(F(int(s[i, k])) * lin[k] for k in range(6)) for i in range(6)]


def colour_weak_symmetries(bd: dict, group) -> list:
    """sigma in Aut(E6) of copy 1 with the character preserved and sigma(l_c) = +-l_w,
    sigma(l_w) = +-l_c: then P = Q_c^2 - Q_w^2 goes to -P on the coset 0 series."""
    lc, lw = bd["lins"]["c"], bd["lins"]["w"]
    neg = [-x for x in lw]
    negc = [-x for x in lc]
    return [s for s in group if _shift_ok(s, bd["a"]) and _lin_image(s, lc) in (lw, neg)
            and _lin_image(s, lw) in (lc, negc)]


def phase_symmetries(bd: dict, delta: tuple, group) -> list:
    """sigma with delta s = delta mod Z^6, the character preserved on L and a nontrivial
    constant phase e(delta.(s a - a)) on delta + L: then theta[delta, 1] = 0 identically."""
    out = []
    for s in group:
        if not _shift_ok(s, bd["a"]):
            continue
        ds = [sum(delta[i] * int(s[i, k]) for i in range(6)) for k in range(6)]
        if any((x - y).denominator != 1 for x, y in zip(ds, delta, strict=True)):
            continue
        sa = [sum(F(int(s[i, k])) * bd["a"][k] for k in range(6)) for i in range(6)]
        phase = sum(delta[i] * (sa[i] - bd["a"][i]) for i in range(6))
        if phase.denominator != 1:
            out.append((s, phase % 1))
    return out


def global_colour_weak_symmetry(bds: list, deltas: list, group1, groups) -> tuple | None:
    """A block-diagonal automorphism (1, s1, s2, s3, 1) of Lambda (copies 0 and plane 3 fixed)
    preserving e(W.p) on Lambda and sending Q_c^2 - Q_w^2 to its negative. The Z3 glue
    g = (0; d1; d2; d3; 0) must go to eps g (eps = +-1) and the total phase
    sum_j d_j.(s_j a_j - a_j) must be an integer."""
    t1 = colour_weak_symmetries(bds[0], group1)

    def info(s, bd, d):
        ds = [sum(d[i] * int(s[i, k]) for i in range(6)) for k in range(6)]
        eps = None
        for e in (1, -1):
            if all((x - e * y).denominator == 1 for x, y in zip(ds, d, strict=True)):
                eps = e
        sa = [sum(F(int(s[i, k])) * bd["a"][k] for k in range(6)) for i in range(6)]
        return eps, sum(d[i] * (sa[i] - bd["a"][i]) for i in range(6)) % 1

    tables = []
    for bd, d, grp in zip(bds[1:], deltas[1:], groups, strict=True):
        tab: dict = {}
        for s in grp:
            if _shift_ok(s, bd["a"]):
                key = info(s, bd, d)
                if key[0] is not None and key not in tab:
                    tab[key] = s
        tables.append(tab)
    for s1 in t1:
        e1, p1 = info(s1, bds[0], deltas[0])
        if e1 is None:
            continue
        for (e2, p2), s2 in tables[0].items():
            for (e3, p3), s3 in tables[1].items():
                if e2 == e3 == e1 and (p1 + p2 + p3).denominator == 1:
                    return s1, s2, s3, e1
    return None

"""Arb benchmark for the unregulated complex Cauchy kernel.

Use analytic endpoint subtractions, complex Taylor enclosures of the
primitives, and positive Clenshaw--Curtis on compact intervals. No collar
width is sent to zero in this calculation.
"""

import argparse
from dataclasses import dataclass
from fractions import Fraction as F

from flint import acb, acb_poly, acb_series, arb, ctx
from opus_b46_su9_neutral_g5_cauchy_ball import as_ball, rat
from opus_b46_su9_neutral_g5_cauchy_ball_tube import cc_rule, radius
from opus_b46_su9_neutral_g5_cauchy_projection import (
    _coefficients,
    _deriv_tail,
    _edge,
    _jump_constants,
    _period,
    _phase,
    _smooth,
    _smooth_bound,
    project,
)


def sq(z, check=False):
    if isinstance(z, acb_series):
        return (z.log() / 2).exp()
    return (z.log(analytic=check) / 2).exp()


def ln(z, check=False):
    if isinstance(z, acb_series):
        return z.log()
    return z.log(analytic=check)


def hermite(branch, numerator):
    P = acb_poly([1])
    ff = [acb_poly([-z, 1]) for z in branch]
    for f in ff:
        P *= f
    S = acb_poly([])
    for z, f in zip(branch, ff, strict=True):
        base, rem = divmod(P, f)
        assert all(c.contains(0) for c in rem.coeffs())
        S += (-3 * numerator(z) / (base(z) ** 2)) * base
    R, rem = divmod(numerator - S.derivative() * P + S * P.derivative() * (acb(1) / 3), P)
    assert all(c.contains(0) for c in rem.coeffs())
    return S, R


def hermite_node_pole(branch):
    """Primitive of z^-1 P^-4/3: algebraic S and period R+r/z."""
    ff = [acb_poly([-z, 1]) for z in branch]
    P = acb_poly([1])
    for f in ff:
        P *= f
    S = acb_poly()
    for z, f in zip(branch, ff, strict=True):
        base, rem = divmod(P, f)
        assert all(c.contains(0) for c in rem.coeffs())
        S += (-3 / (z * base(z) ** 2)) * base
    r = 1 / P(0)
    Z = acb_poly([0, 1])
    R, rem = divmod(1 - r * P - Z * (S.derivative() * P - S * P.derivative() * (acb(1) / 3)), Z * P)
    assert all(c.contains(0) for c in rem.coeffs())
    return S, R, r


def _form(edge, t, check=False):
    a, h, ends = edge
    X, Y = t**6, (1 - t) ** 6
    D = X + Y
    x, y = X / D, Y / D
    z = a + h * x
    lq = sum((ln(lo * Y + hi * X, check) for lo, hi in ends), acb(0))
    return z, x, y, D, lq, t


def _weight(edge, data, lam, *, normal=0):
    h = edge[1]
    _, _, _, D, lq, t = data
    d = int(5 - 6 * lam)
    left = 0 if normal < 0 else d
    right = 0 if normal > 0 else d
    return (
        6
        * (rat(1 - 2 * lam) * h.log() - rat(lam) * lq).exp()
        * t**left
        * (1 - t) ** right
        * D ** int((len(edge[2]) + 2) * lam - 2)
    )


def profile_weight(edge, data, i, profile, check=False):
    """Sextic-parameter pullback of a real cut with branch-specific weights."""
    _, h, ends = edge
    _, _, _, D, _, t = data
    X, Y = t**6, (1 - t) ** 6
    le, re = profile[i : i + 2]
    rest = (*profile[:i], *profile[i + 2 :])
    logs = sum(
        (
            rat(lam) * ln(lo * Y + hi * X, check)
            for lam, (lo, hi) in zip(rest, ends, strict=True)
            if lam
        ),
        acb(0),
    )
    return (
        6
        * (rat(1 - le - re) * h.log() - logs).exp()
        * t ** int(5 - 6 * le)
        * (1 - t) ** int(5 - 6 * re)
        * D ** int(sum(profile) - 2)
    )


def profile_phase(i, profile):
    return acb(0, -arb.pi() * rat(sum(profile[i + 1 :]))).exp()


def mixed_project(edges, degrees, N, c_profile, bk, *, return_ta=False):
    m, n, p, q = degrees
    polynomials = []
    errors = []
    scale = arb(0)
    for i, (edge, bank) in enumerate(zip(edges, bk, strict=True)):
        kc = (
            -bank.Cm
            / bank.Cp
            * (bank.cr[1] - bank.Cm / bank.Cp * bank.cr[0]).conjugate()
            / acb(0, 2)
        )
        ka = (
            -bank.Am
            / bank.Ap
            * (bank.ar[1] - bank.Am / bank.Ap * bank.ar[0]).conjugate()
            / acb(0, 2)
        )
        A = F(1, 2)
        errors.append(
            min(
                _deriv_tail(ka.abs_upper() * v, rho, N)
                for k in range(5, 33)
                if (rho := arb(k) / 4)
                if (v := _smooth_bound(edge, m, A, rho)) is not None
            )
        )
        a, h, ends = edge
        ea, eb = c_profile[i : i + 2]
        rest = (*c_profile[:i], *c_profile[i + 2 :])
        beta = rat(1 - ea).gamma() * rat(1 - eb).gamma() / rat(2 - ea - eb).gamma()
        bound = h.abs_lower() ** rat(1 - ea - eb) * max(a.abs_upper(), (a + h).abs_upper()) ** n
        for lam, (x, y) in zip(rest, ends, strict=True):
            bound *= min(x.real.lower(), y.real.lower()) ** (-rat(lam))
        scale += kc.abs_upper() * bound * beta
        vs = [
            ka * bank.Ap * _smooth(edge, (1 + (arb.pi() * k / N).cos()) / 2, m, A)
            for k in range(N + 1)
        ]
        polynomials.append(_coefficients(vs, N))
    err = sum(arb.pi() * e / edge[1].real.lower() for e, edge in zip(errors, edges, strict=True))
    return tuple(polynomials), (err if return_ta else err * scale).upper()


@dataclass
class Prim:
    # f Taylor coefficients integrated in the local x variable.
    poly: object
    M: object
    R: object
    K: int

    def tail(self, r):
        return (self.M * (r / self.R) ** (self.K + 1) / (1 - r / self.R)).upper()

    def val(self, x, r):
        return self.poly(x) + radius(self.tail(r))


@dataclass
class Panel:
    center: object
    half: object
    A: object
    C: object
    H: object
    AA: object
    CC: object
    HH: object
    normal: object
    side: int

    def _coord(self, x):
        return self.center + self.half * x


def atlas(edge, Rpoly, p, q, count, K, R0, c_bar_poly=None, profiles=None, residue=None):
    panels = []
    A0, C0, H0 = acb(0), acb(0), acb(0)
    unit = acb_series([0, 1], prec=K + 2)
    disk = radius(R0)
    for k in range(count):
        step = arb(1) / (2 * count)
        mid = (2 * k + 1) * step

        # Rpoly is evaluated on power series via Horner, FLINT poly() only at a number.
        def payload(s, check=False):
            data = _form(edge, s, check)
            z = data[0]
            Rz = _horner(Rpoly.coeffs(), z)
            if residue is not None:
                a, h, _ = edge
                Rz += residue * data[3] / (a * (1 - s) ** 6 + (a + h) * s**6)
            cw = (
                _weight(edge, data, F(5, 6))
                if profiles is None
                else profile_weight(edge, data, profiles[0], profiles[1], check)
            )
            hw = (
                _weight(edge, data, F(1, 3))
                if profiles is None
                else profile_weight(edge, data, profiles[0], profiles[2], check)
            )
            return (
                z**p * _weight(edge, data, F(1, 2)),
                (z**q if c_bar_poly is None else _horner(c_bar_poly.coeffs(), z)) * cw,
                Rz * hw,
            )

        coeff = payload(mid + step * unit)
        M = payload(mid + step * disk, True)
        if not all(c.is_finite() for c in M):
            raise ArithmeticError(("atlas analytic", edge[:2], k, M))
        prim = []
        for f, b in zip(coeff, M, strict=True):
            pp = acb_poly([0] + [step * f[j] / (j + 1) for j in range(K)])
            # Primitive base -1. Add errors for each evaluation separately.
            pp -= pp(-1)
            p0 = Prim(pp, (R0 + 1) * step * b.abs_upper(), R0, K)
            p0.poly += radius(p0.tail(arb(1)))
            prim.append(p0)
        normal = None
        if k in (0, count - 1):
            side = -1 if k == 0 else 1
            base = 0 if k == 0 else 1

            def normalized(y, check=False, base=base, side=side, step=step):
                s = base - side * 2 * step * y
                data = _form(edge, s, check)
                return data[0] ** p * _weight(edge, data, F(1, 2), normal=side)

            ff = normalized(unit)
            M0 = normalized(disk, True)
            if not M0.is_finite():
                raise ArithmeticError(("endpoint normal analytic", k))
            normal = Prim(acb_poly([ff[j] / (j + 3) for j in range(K + 1)]), M0.abs_upper(), R0, K)
        panels.append(Panel(mid, step, *prim, A0, C0, H0, normal, -1 if k < count // 2 else 1))
        A0 += prim[0].val(acb(1), arb(1))
        C0 += prim[1].val(acb(1), arb(1))
        H0 += prim[2].val(acb(1), arb(1))
    return tuple(panels), (A0, C0, H0)


def _horner(coeffs, x):
    val = acb(0)
    for c in reversed(coeffs):
        val = val * x + c
    return val


def _deflate(coeffs, a):
    out = [acb(0)] * (len(coeffs) - 1)
    prev = acb(0)
    for j in reversed(range(len(out))):
        out[j] = coeffs[j + 1] + a * prev
        prev = out[j]
    return tuple(out)


def _uval(coeffs, x, bound=False):
    maj = ((x - 1).abs_upper() + (x + 1).abs_upper()) / 2
    if maj < 1:
        maj = arb(1)
    elif not maj > 1:
        maj = maj.union(arb(1)).upper()
    R = maj + (maj * maj - 1).nonnegative_part().sqrt()
    if bound:
        return radius(sum(a.abs_upper() * j * R ** (j - 1) for j, a in enumerate(coeffs) if j))
    # Do not let interval Clenshaw exaggerate the effect of coefficient balls.
    # Split off all input uncertainties and use the analytic mode bounds.
    xc = acb(x.real.mid(), x.imag.mid())
    cent = [acb(a.real.mid(), a.imag.mid()) for a in coeffs]
    v, u = acb(0), acb(0)
    for c in reversed(cent[1:]):
        v, u = c + 2 * xc * v - u, v
    dcoef = sum(
        (a - c).abs_upper() * j * R ** (j - 1)
        for j, (a, c) in enumerate(zip(coeffs, cent, strict=True))
        if j
    )
    dx = (x - xc).abs_upper() * sum(a.abs_upper() * j**3 * R**j for j, a in enumerate(cent) if j)
    return v + radius(dcoef + dx)


@dataclass
class Bank:
    Ap: object
    Am: object
    Cp: object
    Cm: object
    Gp: object
    Gm: object
    ar: tuple
    al: tuple
    cr: tuple
    gr: tuple


def banks(atlases, profiles=None):
    A = [acb(0), acb(0)]
    C = [acb(0), acb(0)]
    H = [acb(0), acb(0)]
    out = []
    for i, (_, periods) in reversed(list(enumerate(atlases))):
        Ap, Cp, Gp = (
            tuple(_phase(i, lam) for lam in (F(1, 2), F(5, 6), F(1, 3)))
            if profiles is None
            else tuple(profile_phase(i, ls) for ls in profiles)
        )
        ar, cr, gr = tuple(A), tuple(C), tuple(H)
        for bank, phase, period in zip((A, C, H), (Ap, Cp, Gp), periods, strict=True):
            bank[0] -= phase * period
            bank[1] -= period / phase
        out.append(Bank(Ap, 1 / Ap, Cp, 1 / Cp, Gp, 1 / Gp, ar, tuple(A), cr, gr))
    return tuple(reversed(out))


def _baseroot(v):
    return [acb_poly([1, -1]), *(acb_poly([1, x]) for x in v)]


def _build_context(branch, edges, bk, coeffs, m):
    out = []
    for i, (edge, bank) in enumerate(zip(edges, bk, strict=True)):
        a, h, _ = edge
        context = []
        for side in (-1, 1):
            e = a if side < 0 else a + h
            step = -side * h
            rel = tuple(step / (e - b) for j, b in enumerate(branch) if j not in (i, i + 1))
            rest = tuple(
                (e - b) * (1 if j < i else -1) for j, b in enumerate(branch) if j not in (i, i + 1)
            )
            base = bank.Ap / h * (-sum(b.log() for b in rest) / 2).exp()
            plist = _baseroot(rel)
            Q = acb_poly([1])
            for term in plist:
                Q *= term
            Qr = acb_poly(Q.coeffs()[1:])
            vals = bank.al if side < 0 else bank.ar
            mean = (vals[0].conjugate() + bank.Am / bank.Ap * vals[1].conjugate()) / 2
            k = i + side
            if 0 <= k < len(edges):
                hh = edges[k][1]
                alpha = h / hh
                pol = -side
                nf = _deflate(coeffs[k], pol)
                E = _horner(coeffs[k], acb(pol))
                leading = -arb.pi() * E / (hh * pol * sq(alpha, True))
                first = arb.pi() * mean * base * e**m
                if not (leading - first).contains(0):
                    raise ArithmeticError(("neighbor phase", i, side, leading - first))
            else:
                hh = alpha = nf = None
                if not mean.contains(0):
                    raise ArithmeticError(("external phase", i, side, mean))
            context.append((base, mean, Qr, rel, e, step, k, hh, alpha, nf))
        out.append(tuple(context))
    return tuple(out)


def _ta(edges, coeffs, near, i, data, panel, x, rr, totalA, check=False):
    z, u, v, D, _, s = data
    side = panel.side
    h = edges[i][1]
    t = u if side < 0 else v
    rt = (s if side < 0 else 1 - s) ** 3 / sq(D, check)
    base, mean, Qr, rel, e, step, k, hh, alpha, nf = near
    check_result = (2 * arb.pi() / h) * _uval(coeffs[i], 2 * u - 1, bound=check)
    for j, (edge, c) in enumerate(zip(edges, coeffs, strict=True)):
        if j in (i, k):
            continue
        a, g, _ = edge
        w = (z - a) / g
        R = w * sq(1 - 1 / w, check)
        r = 1 / (2 * w - 1 + 2 * R)
        check_result -= arb.pi() / g * _horner(c, r) / R

    Hq = (ln(1 - t, check) + sum(ln(1 + d * t, check) for d in rel)) / 2
    sqQ = Hq.exp()
    if alpha is not None:
        d = alpha * t
        sqa = sq(alpha, check)
        tail = sq(1 + d, check)
        r = -side / (1 + 2 * d + 2 * sqa * rt * tail)
        check_result += 2 * arb.pi() / hh * (1 - sqa * rt / tail) * _horner(nf, r)
        # Difference of z**m/sqrt(Q(t)) and e**m/sqrt(1+alpha*t),
        # divided by sqrt(t), factored to stay analytic through t=0.
        m = totalA[1]
        mono = step * sum(z**j * e ** (m - 1 - j) for j in range(m))
        diff = mono / sqQ + e**m * (alpha - Qr(t)) / ((sqQ + tail) * sqQ * tail)
        check_result -= arb.pi() * mean * base * rt * diff

    if panel.normal is not None:
        y = (1 - side * x) / 2
        yr = (1 + rr) / 2
        # Analytic extension of the conjugated primitive.
        wbar = -side * sq(D, check) * panel.normal.val(y.conjugate(), yr).conjugate()
    else:
        ap = panel.AA + panel.A.val(x.conjugate(), rr)
        if side > 0:
            ap -= totalA[0]
        co = s if side < 0 else 1 - s
        wbar = ap.conjugate() * sq(D, check) * (1 / co) ** 3
    m = totalA[1]
    phase = totalA[2]
    return check_result - arb.pi() * base * z**m / sqQ * wbar * phase.conjugate()


def certify(
    branch,
    degrees,
    *,
    count=48,
    K=60,
    N=64,
    nquad=88,
    rho=F(2),
    verbose=False,
    c_poly=None,
    c_bar_poly=None,
    mixed_node=None,
):
    """Integrate monomials or supplied C numerators (right coefficients unconjugated)."""
    m, n, p, q = degrees
    cbar = None if c_bar_poly is None else acb_poly(c_bar_poly)
    b = tuple(map(as_ball, branch))
    edges = tuple(_edge(b, j) for j in range(len(b) - 1))
    profiles = None
    if mixed_node is not None:
        assert len(b) == 10 and b[mixed_node].is_zero() and m + n > 0
        assert c_poly is None and c_bar_poly is None and all(z.imag.is_zero() for z in b)
        ap = tuple(F(1, 2) for _ in b)
        cp = tuple(F(1, 2) if i == mixed_node else F(5, 6) for i in range(len(b)))
        gp = tuple(F(0) if i == mixed_node else F(1, 3) for i in range(len(b)))
        profiles = (ap, cp, gp)
        cnum = acb_poly([0] * n + [1])
        S, R = hermite(
            tuple(z for i, z in enumerate(b) if i != mixed_node), acb_poly([0] * (m + n - 1) + [1])
        )
    elif c_poly is None:
        cnum = acb_poly([0] * n + [1])
        coeffs, _, _, projection_error = project(
            branch, degrees, N, coefficients=True, c_bar_poly=cbar
        )
    else:
        # Bound the C numerator on this straight cut to transport the
        # constant-C projection certificate to a polynomial-C input.
        cnum = acb_poly(c_poly)
        coeffs, _, _, projection_error = project(
            branch, (m, 0, p, q), N, coefficients=True, c_bar_poly=cbar
        )
        ar = sum(z.abs_upper() ** 24 for z in b).root(24)
        projection_error *= sum(v.abs_upper() * ar**k for k, v in enumerate(cnum.coeffs()))
    if profiles is None:
        S, R = hermite(b, acb_poly([0] * m + [1]) * cnum)
    R0 = arb(5) / 2
    atlases = tuple(
        atlas(
            edge,
            R,
            p,
            q,
            count,
            K,
            R0,
            cbar,
            None if profiles is None else (i, profiles[1], profiles[2]),
        )
        for i, edge in enumerate(edges)
    )
    bk = banks(atlases, profiles)
    if profiles is not None:
        coeffs, projection_error = mixed_project(edges, degrees, N, profiles[1], bk)
    near = _build_context(b, edges, bk, coeffs, m)
    rho = rat(rho)
    rex = (rho + 1 / rho) / 2
    rim = (rho - 1 / rho) / 2
    rr = (rex * rex + rim * rim).sqrt().upper()
    assert rr < R0 and count % 2 == 0
    xx, ww = cc_rule(nquad)
    ans = acb(0)
    errs = arb(0)
    for i, (edge, (panels, tot), bank) in enumerate(zip(edges, atlases, bk, strict=True)):
        ap, am, cp, cm, gp, gm = bank.Ap, bank.Am, bank.Cp, bank.Cm, bank.Gp, bank.Gm
        kc = -cm / cp * (bank.cr[1] - cm / cp * bank.cr[0]).conjugate() / acb(0, 2)
        for j, panel in enumerate(panels):
            inputs = (panel, edge, tot, bank, ap, am, cp, cm, gp, gm, i, kc)

            def value(x, rr, check=False, inputs=inputs):
                panel, edge, tot, bank, ap, am, cp, cm, gp, gm, i, kc = inputs
                t = panel._coord(x)
                dat = _form(edge, t, check)
                bdat = _form(edge, t.conjugate(), check)
                z, _, _, D, lq, _ = dat
                cz = bdat[0].conjugate()
                Ac = (bdat[0] ** p * _weight(edge, bdat, F(1, 2))).conjugate()
                ca = (
                    panel.CC.conjugate()
                    + panel.C.val(x.conjugate(), rr).conjugate()
                    - tot[1].conjugate()
                )
                ha = panel.HH + panel.H.val(x, rr) - tot[2]
                vv = [
                    bank.cr[k].conjugate() + phase.conjugate() * ca
                    for k, phase in enumerate((cp, cm))
                ]
                gg = [bank.gr[k] + phase * ha for k, phase in enumerate((gp, gm))]
                mixed = (
                    6
                    * (-rat(F(2, 3)) * edge[1].log() - lq / 3 - bdat[4].conjugate() / 2).exp()
                    * D**8
                )
                if profiles is not None:
                    mixed = profile_weight(
                        edge,
                        dat,
                        i,
                        tuple(a + g for a, g in zip(profiles[0], profiles[2], strict=True)),
                        check,
                    )
                SS = S(z) * cz**p * mixed
                va = gg[0] * ap.conjugate() * Ac + gp * ap.conjugate() * SS
                vb = gg[1] * am.conjugate() * Ac + gm * am.conjugate() * SS
                L = -arb.pi() * (va * vv[0] - vb * vv[1]) / acb(0, 2)
                T = _ta(
                    edges,
                    coeffs,
                    near[i][0 if panel.side < 0 else 1],
                    i,
                    dat,
                    panel,
                    x,
                    rr,
                    (tot[0], m, ap),
                    check=check,
                )
                wc = (
                    _weight(edge, dat, F(5, 6))
                    if profiles is None
                    else profile_weight(edge, dat, i, profiles[1], check)
                )
                return panel.half * (kc * cp * cnum(z) * wc * T + L)

            def cover(cx, cy, dx, dy, depth=0, i=i, j=j, value=value):
                test = acb(arb(cx, dx.upper()), arb(cy, dy.upper()))
                out = value(test, rr, True)
                if out.is_finite() and (out.abs_upper() < arb("1e24") or depth >= 3):
                    return out.abs_upper()
                if depth >= 6:
                    raise ArithmeticError(("quadrature analytic", i, j, test))
                ax, ay = dx / 2, dy / 2
                return sum(
                    cover(cx + x * ax, cy + y * ay, ax, ay, depth + 1)
                    for x in (-1, 1)
                    for y in (-1, 1)
                )

            sup = cover(arb(0), arb(0), rex, rim)
            err = (8 * sup * rho ** (-nquad) / (rho - 1)).upper()
            errs += err
            ans += sum(value(acb(x), arb(1)) * w for x, w in zip(xx, ww, strict=True))
        if verbose:
            print("edge", i, "partial", ans, "error", errs, flush=True)
    return ans + radius(errs + projection_error), errs, projection_error


def gram(branch, lam):
    b = tuple(map(as_ball, branch))
    edges = tuple(_edge(b, j) for j in range(len(b) - 1))
    jumps = _jump_constants(edges, 0, lam)
    value = sum(
        k * _phase(j, lam) * _period(edge, 0, lam)
        for j, (edge, k) in enumerate(zip(edges, jumps, strict=True))
    )
    assert value.imag.contains(0) and value.real > 0
    return value.real


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--count", type=int, default=48)
    parser.add_argument("--K", type=int, default=60)
    parser.add_argument("--nquad", type=int, default=88)
    parser.add_argument("--rho", type=F, default=F(2))
    parser.add_argument("--verbose", action="store_true")
    args = parser.parse_args()
    ctx.prec = 160
    ctx.cap = args.K + 6
    branch = [
        (F(2 * j - 11, 20), F(((3 * j + 1) % 7) - 3, 125) if 0 < j < 11 else F(0))
        for j in range(12)
    ]
    val, error, project_error = certify(
        branch,
        (1, 0, 0, 0),
        count=args.count,
        K=args.K,
        nquad=args.nquad,
        rho=args.rho,
        verbose=args.verbose,
    )
    product = gram(branch, F(1, 2)) * gram(branch, F(5, 6))
    print("B1000 full", val, flush=True)
    print("B0100 full by Gram recurrence", val - product, flush=True)
    print(
        "quadrature analytic tail",
        error,
        "projection-only tail",
        project_error,
        "Gram product",
        product,
        flush=True,
    )
    assert val.real > 0 and val.imag < 0 and (val - product).real < 0
    assert abs(float(val.real.mid()) / 4.348761170827199e17 - 1) < 1e-8
    assert abs(float(val.imag.mid()) / (-1.872762274872675e15) - 1) < 1e-8
    assert val.real.rad() < arb("1e8") and val.imag.rad() < arb("1e8")


if __name__ == "__main__":
    main()

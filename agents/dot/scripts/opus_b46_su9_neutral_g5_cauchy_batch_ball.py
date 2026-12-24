# ruff: noqa: B023 -- Each panel closure is exhausted synchronously in its loop.
"""Interval seed batches for the unregulated real-branch Cauchy moment bank."""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction as F
from pathlib import Path
from time import perf_counter

from flint import acb, acb_mat, acb_poly, arb, ctx
from opus_b46_su9_neutral_g5_cauchy_ball import as_ball, rat
from opus_b46_su9_neutral_g5_cauchy_ball_tube import cc_rule, radius
from opus_b46_su9_neutral_g5_cauchy_fast_ball import Evaluation, gram_matrix
from opus_b46_su9_neutral_g5_cauchy_projection import _edge, _smooth_bound, project
from opus_b46_su9_neutral_g5_cauchy_table_ball import BRANCHES, keys, read, reconstruct
from opus_b46_su9_neutral_g5_fibre_fixture import coordinates as complex_coordinates
from opus_b46_su9_neutral_g5_right_pair_ball import serialize


def compute(
    p,
    requested,
    count,
    K,
    N,
    nquad,
    bits,
    report=True,
    *,
    checkpoint=None,
    complex_fibre=False,
    mixed_fibre=False,
    mixed_positions=None,
):
    """Reuse the A projection, moments and primitive atlases in every p block."""
    import opus_b46_su9_neutral_g5_cauchy_boundary_ball as b

    ctx.prec = bits
    ctx.cap = K + 12
    start = perf_counter()
    assert not (complex_fibre and mixed_fibre)
    mixed = tuple(F(x, 64) for x in (0, 3, 7, 11, 19, 29, 37, 43, 47, 53))
    if mixed_positions is not None:
        assert mixed_fibre and len(mixed_positions) == 10
        assert mixed_positions[0] == 0 and tuple(sorted(set(mixed_positions))) == tuple(
            mixed_positions
        )
        mixed = mixed_positions
    coords = mixed if mixed_fibre else complex_coordinates() if complex_fibre else BRANCHES
    branches = tuple(map(as_ball, coords))
    edges = tuple(_edge(branches, i) for i in range(len(branches) - 1))
    R0 = arb(5) / 2
    rho = arb(2)
    rex, rim = (rho + 1 / rho) / 2, (rho - 1 / rho) / 2
    rr = (rex**2 + rim**2).sqrt().upper()
    xx, ww = cc_rule(nquad)
    beta = rat(F(1, 6)).gamma() ** 2 / rat(F(1, 3)).gamma()

    cap = 7 if mixed_fibre else 9
    ap0 = (F(1, 2),) * len(branches)
    cp0 = (F(1, 2),) + (F(5, 6),) * (len(branches) - 1)
    gp0 = (F(0),) + (F(1, 3),) * (len(branches) - 1)
    profiles = (ap0, cp0, gp0) if mixed_fibre else None
    mix_prof = tuple(x + y for x, y in zip(ap0, gp0, strict=True))

    def taylor(r, p, q, residue=None):
        return tuple(
            b.atlas(
                edge,
                r if residue is None or i else zero,
                p,
                q,
                count,
                K,
                R0,
                profiles=None if profiles is None else (i, cp0, gp0),
                residue=residue if i else None,
            )
            for i, edge in enumerate(edges)
        )

    def c_bound(edge, i, n):
        if not mixed_fibre:
            return beta * _smooth_bound(edge, n, F(5, 6), arb(1))
        a, h, ends = edge
        ea, eb = cp0[i : i + 2]
        rest = (*cp0[:i], *cp0[i + 2 :])
        B = rat(1 - ea).gamma() * rat(1 - eb).gamma() / rat(2 - ea - eb).gamma()
        value = h.abs_lower() ** rat(1 - ea - eb) * max(a.abs_upper(), (a + h).abs_upper()) ** n
        for lam, (x, y) in zip(rest, ends, strict=True):
            value *= min(x.real.lower(), y.real.lower()) ** (-rat(lam))
        return value * B

    zero = acb_poly()
    h, u = b._horner, b._uval
    runner = Evaluation(h)
    out = {}
    try:
        b._horner, b._uval = runner.horner, runner.uval
        A = taylor(zero, p, 0)
        Ab = b.banks(A, profiles)
        qkeys = sorted({q for t, q in requested})
        tkeys = sorted({t for t, q in requested})
        C = {q: taylor(zero, 0, q) for q in qkeys}
        Cb = {q: b.banks(C[q], profiles) for q in qkeys}
        # If d=0 is present, anchor V (the C primitive) at the leftmost
        # node. A smaller formula on its incident segment then avoids G's log.
        shiftC = dict.fromkeys(qkeys, acb(0))
        if mixed_fibre and 0 in tkeys:
            for q in qkeys:
                cp, cm = Cb[q][0].Cp, Cb[q][0].Cm
                rp, rm = Cb[q][0].cr
                per = C[q][0][1][1]
                upper, lower = rp - cp * per, rm - cm * per
                assert upper.imag.contains(0) and lower.imag.contains(0)
                assert upper.real.overlaps(lower.real)
                shiftC[q] = acb(upper.real.intersection(lower.real))
        H = {}
        Hb = {}
        S = {}
        for t in tkeys:
            residue = None
            if mixed_fibre and t == 0:
                S[t], R, residue = b.hermite_node_pole(branches[1:])
            else:
                S[t], R = b.hermite(
                    branches[1:] if mixed_fibre else branches,
                    acb_poly([0] * (t - int(mixed_fibre)) + [1]),
                )
            H[t] = taylor(R, 0, 0, residue)
            Hb[t] = b.banks(H[t], profiles)
        if report:
            print("Shared atlas built for p", p, "seconds", perf_counter() - start, flush=True)

        groups = {
            m: [(t, q) for t, q in requested if max(0, t - cap) == m]
            for m in range(5 if mixed_fibre else 6)
        }
        for m, active in groups.items():
            if not active:
                continue
            nlist = sorted({t - m for t, q in active})
            qs = sorted({q for t, q in active})
            if mixed_fibre:
                coeffs, projA = b.mixed_project(edges, (m, 0, p, 0), N, cp0, Ab, return_ta=True)
            else:
                coeffs, _, projA, _ = project(coords, (m, 0, p, 0), N, coefficients=True)
            near = b._build_context(branches, edges, Ab, coeffs, m)
            table = acb_mat(len(nlist), len(qs))
            err = [[arb(0) for _ in qs] for _ in nlist]
            proj = [[arb(0) for _ in qs] for _ in nlist]
            for i, edge in enumerate(edges):
                ap, am, cp, cm, gp, gm = (
                    getattr(Ab[i], k) for k in ("Ap", "Am", "Cp", "Cm", "Gp", "Gm")
                )
                J = []
                for q in qs:
                    vp, vm = (v - shiftC[q] for v in Cb[q][i].cr)
                    J.append(-cm * (vm - cm / cp * vp).conjugate() / acb(0, 2))
                for ni, n in enumerate(nlist):
                    ub = c_bound(edge, i, n)
                    assert ub is not None
                    for qi, jump in enumerate(J):
                        proj[ni][qi] += projA * jump.abs_upper() * ub
                for j, panel in enumerate(A[i][0]):
                    cpane = [C[q][i][0][j] for q in qs]
                    hpane = [H[m + n][i][0][j] for n in nlist]
                    weightsA = (A[i][1][0], m, ap)
                    nearA = near[i][0 if panel.side < 0 else 1]
                    half = panel.half

                    def value(x, rad, check=False):
                        t = panel._coord(x)
                        dat = b._form(edge, t, check)
                        bdat = b._form(edge, t.conjugate(), check)
                        z, _, _, D, lq, _ = dat
                        cz = bdat[0].conjugate()
                        Ac = (bdat[0] ** p * b._weight(edge, bdat, F(1, 2))).conjugate()
                        mixed = (
                            6
                            * (
                                -rat(F(2, 3)) * edge[1].log() - lq / 3 - bdat[4].conjugate() / 2
                            ).exp()
                            * D**8
                        )
                        if mixed_fibre:
                            mixed = b.profile_weight(edge, dat, i, mix_prof, check)
                        T = b._ta(
                            edges, coeffs, nearA, i, dat, panel, x, rad, weightsA, check=check
                        )
                        U = (
                            half
                            * (
                                b.profile_weight(edge, dat, i, cp0, check)
                                if mixed_fibre
                                else b._weight(edge, dat, F(5, 6))
                            )
                            * T
                        )
                        Vp = []
                        Vm = []
                        for q, c in zip(qs, cpane, strict=True):
                            ca = (c.CC + c.C.val(x.conjugate(), rad) - C[q][i][1][1]).conjugate()
                            vp, vm = (v - shiftC[q] for v in Cb[q][i].cr)
                            Vp.append(vp.conjugate() + cp.conjugate() * ca)
                            Vm.append(vm.conjugate() + cm.conjugate() * ca)
                        P = []
                        M = []
                        factor = -arb.pi() * half / acb(0, 2)
                        for n, Ht in zip(nlist, hpane, strict=True):
                            d = m + n
                            ha = Ht.HH + Ht.H.val(x, rad) - H[d][i][1][2]
                            xp, xm = Hb[d][i].gr
                            # At the incident segment, g phase is real; the
                            # algebraic piece and the local log period are
                            # common on the two banks and cancel in the jump.
                            SS = 0 if mixed_fibre and d == i == 0 else S[d](z) * cz**p * mixed
                            P.append(factor * ap.conjugate() * (Ac * (xp + gp * ha) + gp * SS))
                            M.append(factor * am.conjugate() * (Ac * (xm + gm * ha) + gm * SS))
                        return [U * z**n for n in nlist], P, M, Vp, Vm

                    def cover(cx, cy, dx, dy, depth=0):
                        vals = value(acb(arb(cx, dx.upper()), arb(cy, dy.upper())), rr, True)
                        mag = [[a.abs_upper() for a in v] for v in vals]
                        if all(a.is_finite() for v in mag for a in v) and (
                            max(float(a) for v in mag for a in v) < 1e24 or depth >= 3
                        ):
                            return mag
                        if depth >= 6:
                            raise ArithmeticError(("analytic cover failed", p, m, i, j))
                        wx, wy = dx / 2, dy / 2
                        subs = [
                            cover(cx + sx * wx, cy + sy * wy, wx, wy, depth + 1)
                            for sx in (-1, 1)
                            for sy in (-1, 1)
                        ]
                        return [
                            [max(group) for group in zip(*(part[k] for part in subs), strict=True)]
                            for k in range(5)
                        ]

                    Ub, Pb, Mb, Vpb, Vmb = cover(arb(0), arb(0), rex, rim)
                    fac = 8 * rho ** (-nquad) / (rho - 1)
                    for ni in range(len(nlist)):
                        for qi in range(len(qs)):
                            err[ni][qi] += (
                                fac
                                * (Ub[ni] * J[qi].abs_upper() + Pb[ni] * Vpb[qi] + Mb[ni] * Vmb[qi])
                            ).upper()
                    Uacc = [acb(0) for _ in nlist]
                    left = []
                    right = []
                    for x, w in zip(xx, ww, strict=True):
                        U, P, M, Vp, Vm = value(acb(x), arb(1))
                        Uacc = [a + w * b for a, b in zip(Uacc, U, strict=True)]
                        left.append([w * a for a in P])
                        left.append([-w * a for a in M])
                        right.extend((Vp, Vm))
                    table += acb_mat(left).transpose() * acb_mat(right)
                    table += acb_mat(len(nlist), len(qs), [a * b for a in Uacc for b in J])
            for t, q in active:
                nidx, qidx = nlist.index(t - m), qs.index(q)
                z = table[nidx, qidx] + radius(err[nidx][qidx] + proj[nidx][qidx])
                if not complex_fibre:
                    assert z.imag.contains(0), (t, p, q, z)
                    z = acb(z.real)
                out[t, p, q] = z
            if checkpoint is not None:
                with checkpoint.open("a") as f:
                    for t, q in active:
                        key = t, p, q
                        f.write(
                            json.dumps([key, serialize([[out[key]]])[0][0]], separators=(",", ":"))
                            + "\n"
                        )
            if report:
                print(
                    "Cauchy p,m",
                    p,
                    m,
                    "seeds",
                    len(active),
                    "seconds",
                    perf_counter() - start,
                    flush=True,
                )
    finally:
        b._horner, b._uval = h, u
    return out


def _job(item):
    *args, checkpoint, complex_fibre = item
    result = compute(*args, checkpoint=checkpoint, complex_fibre=complex_fibre)
    return [
        (k, serialize([[v]])[0][0], float(v.real.rad().max(v.imag.rad())))
        for k, v in result.items()
    ]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seeds", type=Path, required=True)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--p", nargs="*", type=int, default=list(range(5)))
    parser.add_argument("--count", type=int, default=32)
    parser.add_argument("--taylor", type=int, default=104)
    parser.add_argument("--projection", type=int, default=96)
    parser.add_argument("--quadrature", type=int, default=112)
    parser.add_argument("--bits", type=int, default=256)
    parser.add_argument("--workers", type=int, default=5)
    parser.add_argument("--complex-fibre", action="store_true")
    args = parser.parse_args()
    ctx.prec = args.bits
    shards = {p: args.seeds.with_name(args.seeds.name + f".p{p}") for p in range(5)}
    existing = read(args.seeds)
    for shard in shards.values():
        existing.update(read(shard))
    want = [
        (
            p,
            [
                (t, q)
                for t, i, q in keys(symmetry=not args.complex_fibre)
                if i == p and (t, p, q) not in existing
            ],
            args.count,
            args.taylor,
            args.projection,
            args.quadrature,
            args.bits,
            shards[p],
            args.complex_fibre,
        )
        for p in args.p
    ]
    with ProcessPoolExecutor(max_workers=args.workers) as pool, args.seeds.open("a") as f:
        jobs = [pool.submit(_job, w) for w in want if w[1]]
        for complete in as_completed(jobs):
            for key, data, rad in complete.result():
                f.write(json.dumps([key, data], separators=(",", ":")) + "\n")
                print("Seed", key, "radius", rad, flush=True)
            f.flush()
    if args.out:
        branches = complex_coordinates() if args.complex_fibre else BRANCHES
        A = gram_matrix(branches, F(1, 2), 5)
        C = gram_matrix(branches, F(5, 6), 9)
        merged = read(args.seeds)
        for shard in shards.values():
            merged.update(read(shard))
        K = reconstruct(merged, A, C, symmetry=not args.complex_fibre)
        if all(z is not None for z in K.ravel()):
            args.out.write_text(
                json.dumps(
                    {"K": serialize([K.ravel().tolist()]), "A": serialize(A), "C": serialize(C)}
                )
                + "\n"
            )


if __name__ == "__main__":
    main()

"""Minimum radial degree of each marked partition in a fixed g5 picture."""

import argparse
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations
from math import ceil

import sympy as sp
from opus_b46_su9_flavor_monoid import rebuild
from opus_b46_su9_neutral_g5_blocks import count_data, data
from opus_b46_su9_toral import projector

from strings4d.leech import short_vectors_exact


def run(saved, right, mom, shift, *, external=None, observe=None, probe=(), all_pictures=False):
    dat = data(saved, right, mom) if external is None else external
    omit = (3, 11, 15)
    names, legs, mm, G, roots = dat
    d, ib, gi, st, tab, w, support = saved
    _, GL, P, L1, L2, _ = d
    E = projector(L1, GL)
    Et = projector(L1 + L2, GL)
    g = L1 * GL * L1.T
    ri = GL * L1.T * g.inv()
    V = 2 * shift * P * E * ri
    t0 = sp.Matrix([u for _, u, _ in legs]) * gi * ib * P
    PP = 2 * t0 * E * ri
    spec = t0 * (sp.eye(28) - Et)
    AA = tuple(j + 3 * e for (j, e), _, _ in legs)
    Lam = PP - sp.Matrix(AA) * V
    assert all(v.is_Integer for v in Lam)
    assert all(not sum(PP[:, j]) for j in range(PP.cols))
    assert all(not sum(spec[:, j]) for j in range(spec.cols))
    assert sum(AA) % 6 == 0 and all(x.is_Integer for x in sum(AA) * V / 2)

    @cache
    def shell(ll):
        x = sp.Matrix([ll])
        v = []
        for r in short_vectors_exact(g.tolist(), 1, center=tuple(-a for a in ll)):
            u = sp.Matrix([r]) + x
            v.append((u * g * u.T)[0])
        assert v, ll
        return min(v)

    types = [(tuple(PP[i, :]), tuple(spec[i, :]), AA[i]) for i in range(18)]
    types0 = tuple(dict.fromkeys(types))
    typL = tuple(types0.index(t) for t in types)
    GLp = sp.Matrix([t[0] for t in types0]) * g * sp.Matrix([t[0] for t in types0]).T
    GLs = sp.Matrix([t[1] for t in types0]) * GL * sp.Matrix([t[1] for t in types0]).T

    @cache
    def hleft(sig):
        a = sum(types0[k][2] for k in sig)
        p0 = sum(GLp[i, j] for i in sig for j in sig) / 4
        s0 = sum(GLs[i, j] for i in sig for j in sig) / 2
        if a % 2:
            v = sp.S.Half
        else:
            lam2 = tuple(
                ((sum(types0[i][0][j] for i in sig) - a * V[j]) / 2) % 1 for j in range(g.cols)
            )
            v = shell(lam2)
        h = F(p0 + s0 + v)
        assert (72 * h).denominator == 1
        return h

    _, typ, opts, order, counts, target, sc = count_data(dat)
    assert sc == 6
    oo = tuple(
        tuple((tuple(int(j == k) for k in range(3)), tuple(x // sc for x in r)) for j, r in o)
        for o in opts
    )
    assert all(x % sc == 0 for o in opts for j, r in o for x in r)
    target = tuple(x // sc for x in target)
    z3 = (0,) * 3
    z6 = (0,) * 6

    @cache
    def options(T):
        if not T:
            return {(z3, z6)}
        j, *S = T
        out = set()
        for h, p in options(tuple(S)):
            for b, q in oo[j]:
                k = tuple(x + y for x, y in zip(h, b, strict=True))
                if any(x > y for x, y in zip(k, counts, strict=True)):
                    continue
                out.add((k, tuple(x + y for x, y in zip(p, q, strict=True))))
        return out

    def signed(st, target):
        return tuple(v - w for v, w in zip(target, st, strict=True))

    G = tuple(tuple(int(G[i, j]) for j in range(6)) for i in range(6))

    @cache
    def HR(spin, ghost, T, S, basep, baseh):
        L = options(T)
        R = options(S)
        u = 10**9
        # The complement yields the same right conformal weight.
        for h, p in L:
            if (signed(h, counts), signed(p, target)) not in R:
                continue
            pp = tuple(x + 6 * y for x, y in zip(basep, p, strict=True))
            hh = tuple(x + 6 * y for x, y in zip(baseh, h, strict=True))
            r = sum(
                m * x * y
                for line, x in zip(G, pp, strict=True)
                for m, y in zip(line, pp, strict=True)
            )
            r += sum(x * x for x in hh) + 18 * int(spin == 1) + ghost
            assert r >= 0
            u = min(u, r)
        assert u < 10**9
        return F(u, 72)

    M = tuple(tuple(int(6 * x) for x in p) for p in mm)
    H = tuple(
        tuple(int(6 * x) + 3 * int(i in (11, 15)) for x in leg[2]) for i, leg in enumerate(legs)
    )
    typR = [None if j in omit else typ[j] for j in range(18)]
    print("left types", typL, flush=True)
    stats = Counter()
    bad = Counter()
    hmins = {}
    adaptive = Counter()
    residual = Counter()
    gap = []
    marginal = []
    kmax = 0
    bounds = {}
    raw_bounds = {}
    counts_by_slope = Counter()
    all0 = set(range(18))
    # Coefficients of the three future null momenta n,u,v in a mostly-plus metric.
    ray = tuple(
        (1, 0, 0)
        if name in ("F0", "F3")
        else (-2, 0, 0)
        if name == "F6"
        else (0, -2, 0)
        if i == 11
        else (0, 0, 2)
        if i == 15
        else (0, 0, -1)
        if i in (16, 17)
        else (0, 1, 0)
        for i, name in enumerate(names)
    )
    assert tuple(map(sum, zip(*ray, strict=True))) == (0, 0, 0)

    # All right PCO exponents differ from the unraised reference by
    # integers. The physical left has the same fraction by monodromy.
    ref = {}
    for i, j in combinations(range(18), 2):
        spin_i = int(i in (11, 15))
        spin_j = int(j in (11, 15))
        u = sum(
            x * y * m
            for x, row in zip(M[i], G, strict=True)
            for y, m in zip(M[j], row, strict=True)
        )
        u += sum(x * y for x, y in zip(H[i], H[j], strict=True))
        u -= (6 - 3 * spin_i) * (6 - 3 * spin_j)
        u -= 18 * spin_i * spin_j
        ref[i, j] = u

    def record_one(table, S, K2, delta, why):
        # s = alpha' t**2; the radial exponent is delta + s K2/2.
        if not K2:
            assert delta > 0
            return
        sign = 1 if K2 > 0 else -1
        ratio = 2 * delta / abs(K2)
        row = tuple(S), K2, delta, why
        if sign not in table or ratio < table[sign][0]:
            table[sign] = (ratio, [row])
        elif ratio == table[sign][0]:
            table[sign][1].append(row)

    fibres = {}
    rays = {}
    raw_rays = {}
    ordinary = {i for i, name in enumerate(names) if not name.startswith("F")}
    assert len(ordinary) == 6

    def record(S, K2, hl, hr, why, *, marginal=False):
        counts_by_slope[K2] += 1
        frac = F(sum(ref[i, j] for i, j in combinations(S, 2)), 36) % 1
        if hr:
            assert (hr - frac).denominator == 1, (S, hr, frac)
        a = frac + ceil(hl - frac)
        b = frac + ceil(hr - frac)
        assert a >= hl and b >= hr
        if observe is not None:
            observe(S, a, b)
        raw = hl + hr - 2
        if not marginal:
            record_one(raw_bounds, S, K2, raw, why)
        else:
            assert (a, b) == (F(1, 2), F(3, 2))
        gamma = 2 * max(a, b) - 2
        record_one(bounds, S, K2, gamma, why)
        A, B, C = (sum(ray[i][j] for i in S) for j in range(3))
        slope = (A * B, A * C, B * C)
        for table, power in ((rays, gamma), (raw_rays, raw)):
            if slope not in table or power < table[slope][0]:
                table[slope] = power, tuple(S)

        projected = set(S)
        if len(projected - ordinary) == 9:
            projected = all0 - projected
        branches = tuple(sorted(projected - ordinary))
        if len(branches) == 3 and {names[i] for i in branches} == {"F0", "F3", "F6"}:
            group = fibres.setdefault(branches, {})
            assert A == 0  # one branch of each flavor
            free_marks = frozenset(projected & ordinary)
            assert free_marks not in group
            group[free_marks] = gamma, F(K2, 2)

    if probe:
        result = {}
        for S in probe:
            S = tuple(sorted(S))
            ts = set(S)
            n = len(ts & {11, 15})
            q = -F(n, 2) - int(omit[0] in ts)
            gh = int(-36 * q * (q + 2))
            T = tuple(sorted(typR[j] for j in S if typR[j] is not None))
            rem = tuple(sorted(typR[j] for j in all0 - ts if typR[j] is not None))
            srcp = tuple(sum(M[j][i] for j in S) for i in range(6))
            srch = tuple(sum(H[j][i] for j in S) for i in range(3))
            hr = HR(n, gh, T, rem, srcp, srch)
            hl = hleft(tuple(sorted(typL[i] for i in S)))
            frac = F(sum(ref[i, j] for i, j in combinations(S, 2)), 36) % 1
            assert (hr - frac).denominator == 1
            if all_pictures:
                candidates = {}
                for z in range(18):
                    if z in (11, 15):
                        continue
                    key = (z in ts, typ[z])
                    if key not in candidates:
                        iz = {11, 15, z}
                        U = tuple(sorted(typ[j] for j in S if j not in iz))
                        Vz = tuple(sorted(typ[j] for j in all0 - ts if j not in iz))
                        qz = -F(n, 2) - int(z in ts)
                        gz = int(-36 * qz * (qz + 2))
                        candidates[key] = HR(n, gz, U, Vz, srcp, srch)
                hr = max(candidates.values())
                assert (hr - frac).denominator == 1
            result[S] = frac + ceil(hl - frac), hr
        return result

    for k in range(2, 10):
        for S in combinations(range(18), k):
            if k == 9 and 0 not in S:
                continue
            a, b, c = (sum(ray[i][j] for i in S) for j in range(3))
            K2 = -2 * (a * b + a * c + b * c)
            kmax = max(kmax, abs(K2))
            sig = tuple(sorted(typL[i] for i in S))
            hl = hleft(sig)
            if hl > 2:
                stats[k, "left-only"] += 1
                gap.append(hl - 2)
                record(S, K2, hl, F(0), "left-only")
                continue
            ts = set(S)
            n = int(11 in ts) + int(15 in ts)
            q = -F(n, 2) - int(omit[0] in ts)
            gh = int(-36 * q * (q + 2))
            T = tuple(sorted(typR[j] for j in S if typR[j] is not None))
            rem = tuple(sorted(typR[j] for j in all0 - ts if typR[j] is not None))
            srcp = tuple(sum(M[j][i] for j in S) for i in range(6))
            srch = tuple(sum(H[j][i] for j in S) for i in range(3))
            hr = HR(n, gh, T, rem, srcp, srch)
            total = hl + hr
            if k not in hmins or total < hmins[k]:
                hmins[k] = total
            stats[k, total > 2] += 1
            if total > 2:
                gap.append(total - 2)
                record(S, K2, hl, hr, "fixed picture")
            else:
                bad[k, hl, hr, sig, n, int(omit[0] in ts)] += 1
                rows = {}
                for z in range(18):
                    if z in (11, 15):
                        continue
                    if (z in ts, typ[z]) in rows:
                        continue
                    Tz = tuple(sorted(typ[j] for j in S if j not in {z, 11, 15}))
                    Rz = tuple(sorted(typ[j] for j in all0 - ts if j not in {z, 11, 15}))
                    qz = -F(n, 2) - int(z in ts)
                    gz = int(-36 * qz * (qz + 2))
                    rows[z in ts, typ[z]] = HR(n, gz, Tz, Rz, srcp, srch)
                best = max(rows.values())
                adaptive[k, hl, best] += 1
                if hl + best <= 2:
                    sig0 = (k, hl, best, sig, n)
                    residual[sig0] += 1
                    assert (hl, best, K2) == (F(1, 2), F(3, 2), 2)
                    marginal.append(set(S))
                    record(S, K2, hl, best, "formerly marginal", marginal=True)
                else:
                    gap.append(hl + best - 2)
                    record(S, K2, hl, best, "adapted picture")
        print(
            "degree",
            k,
            "stats",
            [(key, v) for key, v in stats.items() if key[0] == k],
            "min",
            hmins.get(k),
            "cache",
            options.cache_info(),
            HR.cache_info(),
            flush=True,
        )
    assert sum(stats.values()) == 131053
    assert sum(bad.values()) == 281
    assert adaptive == {
        (4, F(1), F(2)): 128,
        (5, F(1, 2), F(3, 2)): 128,
        (2, F(3, 2), F(3, 2)): 16,
        (2, F(1), F(3, 2)): 8,
        (2, F(2), F(2)): 1,
    }
    assert len(marginal) == 128
    X = [s for s in marginal if {3, 17} <= s]
    Y = [s for s in marginal if {7, 16} <= s]
    assert len(X) == len(Y) == 64 and not any(s in Y for s in X)
    compatible = sum(not (x & y) for x in X for y in Y)
    assert compatible == 1728 and kmax == 72
    assert min(gap) == F(1, 6)
    print(
        "Nonzero mismatched marginal cuts",
        len(marginal),
        "compatible pairs",
        compatible,
        flush=True,
    )
    print("Strict nonmarginal gap", min(gap), "maximum |K^2|", kmax, flush=True)
    assert sum(counts_by_slope.values()) == 131053
    assert raw_bounds[-1][0] == F(1, 48) and raw_bounds[1][0] == F(1, 30)
    assert bounds[-1][0] == bounds[1][0] == F(1, 12)
    for sign, axial in ((-1, 11), (1, 15)):
        assert {S for S, _, _, _ in bounds[sign][1]} == {
            tuple(sorted((i, axial))) for i, name in enumerate(names) if name == "F6"
        }
    for label, table in (("original strict cuts", raw_bounds), ("averaged cuts", bounds)):
        for sign, (ratio, examples) in sorted(table.items()):
            print(label, "boundary direction", sign, "ratio", ratio, "ties", len(examples))
            print("Representative legs", examples[:2])
    from opus_b46_su9_neutral_g5_cutoff_rate import certify

    certify(fibres)

    from opus_b46_su9_neutral_g5_raystrip import optimize

    optimize(rays, raw_rays)
    return stats, bad, hmins, adaptive, residual, min(gap)


def pinned_job(observe=None, *, probe=()):
    """Recover the lattice frame without rebuilding unrelated massless states."""
    from opus_b46_su9_neutral_g5_algebraic import monodromy
    from opus_b46_su9_neutral_g5_left import charges
    from opus_b46_su9_neutral_g5_right_pair_ball import inputs
    from opus_b46_su9_right_frame import right_engines

    external, info = inputs()
    frame, models, old, _ = right_engines()
    G, rb = frame[1], frame[6]
    assert -rb * G * rb.T == external[3]
    saved = frame[:6], old[0].I.basis, old[0].I.Ginv, None, None, None, None
    shift = sp.Matrix([models[0].h])
    _, R = monodromy(saved, external, charges(saved, external, shift))
    assert all(R[i, j] == F(info["right_base"][i][j]) for i, j in combinations(range(18), 2))
    return run(saved, None, None, shift, external=external, observe=observe, probe=probe)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rebuild", action="store_true", help="rebuild the full pinned spectrum")
    if parser.parse_args().rebuild:
        run(*rebuild(with_shift=True))
    else:
        pinned_job()

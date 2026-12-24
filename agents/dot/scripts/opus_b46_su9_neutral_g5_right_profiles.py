"""Rigorous preprocessing of right W18 assignments into geometric profiles."""

import argparse
import gzip
import json
import subprocess
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as F
from itertools import combinations, product
from math import lcm
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter

from flint import acb, arb, ctx
from opus_b46_su9_neutral_g5_cauchy_ball import rat
from opus_b46_su9_neutral_g5_cauchy_ball_tube import radius
from opus_b46_su9_neutral_g5_right import factors, opt_coeff
from opus_b46_su9_neutral_g5_right_pair_ball import (
    _decode,
    _decomp_exact,
    _encode,
    _phase,
    deserialize,
    inputs,
    serialize,
)

AXIAL = (11, 15)
PICS = (*AXIAL, 3)


def geometry(info, point, branches=None):
    a, c, b, d = point
    z = [None] * 18
    if branches is None:
        branches = [acb(rat(F(2 * j - 11, 20))) for j in range(12)]
    for i, t in zip(info["branch_indices"], branches, strict=True):
        z[i] = t
    for i, t in zip(
        info["ordinary_indices"],
        (c, a, d, b, acb(rat(F(-13, 10))), acb(rat(F(-8, 5)))),
        strict=True,
    ):
        z[i] = t
    assert all(t is not None for t in z)
    return z


def normalization(info, point, masked):
    f, o = info["branch_indices"], info["ordinary_indices"]
    active = set(o[:4])
    lam = {j: (F(1, 2) if i in (1, 3) else F(5, 6)) for i, j in enumerate(o)}
    ans = acb(1)
    for i, j in combinations(range(18), 2):
        if not active.intersection((i, j)):
            continue
        if masked and {i, j}.intersection(AXIAL):
            continue
        wt = -lam[i] if j in f else -lam[j] if i in f else 0
        exp = F(info["right_base"][i][j]) - wt
        assert exp.denominator == 1
        if exp:
            ans *= (point[i] - point[j]) ** int(exp)
    return ans


def check_axial_factors(opts, K, info):
    """Orient both fixed-picture axials alike before taking their product."""
    f, ordinary = info["branch_indices"], info["ordinary_indices"]
    for i, oo in enumerate(opts):
        if i in AXIAL:
            continue
        for a in range(len(oo)):
            pair = []
            for j in AXIAL:
                sg, e = K[i, j, a, 0] if i < j else K[j, i, 0, a]
                phase = sg * (-1) ** (e if i < j else 0)
                pair.append((e, phase))
            assert pair[0] == pair[1] and pair[0][1] in (-1, 1)
            e = pair[0][0]
            if i in f:
                assert e in (0, 1)
                assert all(F(info["right_base"][min(i, j)][max(i, j)]) == -F(5, 6) for j in AXIAL)
            else:
                assert i in ordinary[:4]
                assert e == int(i in (16, 17))
                assert all(F(info["right_base"][min(i, j)][max(i, j)]) == -e for j in AXIAL)
    assert K[AXIAL[0], AXIAL[1], 0, 0] == (1, 0)


def check_spectator_factor(opts, K, info):
    """The picture -1 scalar has the same oriented branch profile as each axial."""
    c = 3
    assert len(opts[c]) == 1
    branches = info["branch_indices"]
    for i, oo in enumerate(opts):
        if i == c:
            continue
        for a in range(len(oo)):
            sg, e = K[c, i, 0, a] if c < i else K[i, c, a, 0]
            orient = sg * (-1) ** (e if i < c else 0)
            if i in branches:
                ax = AXIAL[0]
                s_ax, e_ax = K[ax, i, 0, a] if ax < i else K[i, ax, a, 0]
                assert e == e_ax and orient == s_ax * (-1) ** (e_ax if i < ax else 0) == (-1) ** e
            else:
                assert e == int(i in (16, 17)) and orient == (-1) ** e
                assert F(info["right_base"][min(c, i)][max(c, i)]) == -e
    return True


def profile_input(dat, info, masked, branches=None):
    _, legs, pp, G, roots = dat
    eps, co = opt_coeff(G)
    opts, C, K = factors(legs, pp, G, roots, PICS, eps, co[0])
    f, o = info["branch_indices"], info["ordinary_indices"]
    active = set(o[:4])
    if masked:
        check_axial_factors(opts, K, info)
        assert check_spectator_factor(opts, K, info)
    perm = sorted(range(18), key=lambda j: (len(opts[j]), j))
    sc = lcm(*(x.denominator for p in pp for x in p))
    target = tuple(int(-sum(p[j] for p in pp) * sc) for j in range(6))
    counts = tuple(int(-1 - sum(h[j] for _, _, h in legs)) for j in range(3))
    lines = [
        f"18 {int(masked)}",
        " ".join(str(perm.index(i)) for i in o[:4]),
        " ".join(map(str, counts + target)),
    ]
    for i in perm:
        lines.append(str(len(opts[i])))
        for a, (j, r) in enumerate(opts[i]):
            rr = tuple(int(j == k) for k in range(3)) + tuple(int(sc * x) for x in r)
            bit = 0
            if masked and i in f:
                aa = AXIAL[0]
                e = (K[i, aa, a, 0] if i < aa else K[aa, i, 0, a])[1]
                bb = AXIAL[1]
                assert e == (K[i, bb, a, 0] if i < bb else K[bb, i, 0, a])[1] and e in (0, 1)
                bit = e << f.index(i)
            lines.append(
                " ".join(map(str, rr)) + " " + _encode(_decomp_exact(C[i, a])) + " " + str(bit)
            )
    fixed = geometry(info, [acb(0)] * 4, branches)
    sample_pairs = []
    legacy = []
    for jj, kk in combinations(perm, 2):
        i, j = sorted((jj, kk))
        combinations_here = []
        for a, b in product(range(len(opts[jj])), range(len(opts[kk]))):
            s, e = K[i, j, a, b] if i == jj else K[i, j, b, a]
            legacy.append((i, j, s, e))
            if masked and {i, j}.intersection(AXIAL):
                # Axial pair factors (including oriented signs) are
                # restored as the masked branch polynomials v_S(z)v_S(w).
                s, e = 1, 0
            combinations_here.append((s, e))
        if {i, j}.intersection(active):
            lines.extend(f"{s} {e}" for s, e in combinations_here)
            sample_pairs.append((i, j, sorted({e for s, e in combinations_here})))
        else:
            delta = fixed[i] - fixed[j]
            lines.extend(_encode(s * delta**e) for s, e in combinations_here)
    return "\n".join(lines) + "\n", sample_pairs, legacy


def evaluate(engine, points, *, masked, workers, branches=None):
    dat, info = inputs()
    header, pairs, _ = profile_input(dat, info, masked, branches)
    positions = [geometry(info, p, branches) for p in points]
    print("Exact vertex profiles prepared", flush=True)
    t = perf_counter()
    blocks = [
        "\n".join(_encode((z[i] - z[j]) ** e) for i, j, exps in pairs for e in exps)
        for z in positions
    ]
    n = len(blocks)
    print("Dyadic sample inputs verified:", n, "seconds", perf_counter() - t, flush=True)
    size = (n + workers - 1) // workers
    groups = [blocks[i : i + size] for i in range(0, n, size)]

    def solve(block):
        r = subprocess.run(
            [str(engine)],
            input=header + str(len(block)) + "\n" + "\n".join(block) + "\n",
            text=True,
            capture_output=True,
            check=True,
        )
        print(r.stderr.strip(), "positions", len(block), "seconds", perf_counter() - t, flush=True)
        return r.stdout.splitlines()

    with ThreadPoolExecutor(max_workers=workers) as pool:
        rows = [x for packet in pool.map(solve, groups) for x in packet]
    assert len(rows) == len(points)
    result = []
    widest = arb(0)
    for z, b in zip(positions, rows, strict=True):
        out = {}
        total = 0
        arr = b.split()
        assert len(arr) % 14 == 0
        fac = normalization(info, z, masked)
        for j in range(0, len(arr), 14):
            mask, c = map(int, arr[j : j + 2])
            re, im, size = (_decode(arr[k : k + 4]) for k in (j + 2, j + 6, j + 10))
            total += c
            assert mask not in out
            err = size * arb(2) ** -97
            assert err > 0
            v = (acb(re, im) + radius(err)) * fac
            widest = widest.max(v.real.rad()).max(v.imag.rad())
            out[mask] = v
        assert total == 3110400
        if masked:
            assert len(out) == 492 and all(k.bit_count() == 8 for k in out)
            assert {k for k in range(4096) if k.bit_count() == 8 and k not in out} == {
                255,
                3855,
                4080,
            }
        else:
            assert tuple(out) == (0,)
        result.append(out)
    print("Maximum normalized sample radius:", widest, flush=True)
    return result


def unproject_mask(out, info, z, w):
    f = [acb(rat(F(2 * j - 11, 20))) for j in range(12)]
    ans = acb(0)
    for mask, c in out.items():
        v = c
        for j in range(len(f)):
            if (mask >> j) & 1:
                v *= (z - f[j]) * (w - f[j])
        ans += v
    return ans


def grid(ra, rc):
    A = [rat(ra) * _phase(j, 6) for j in range(6)]
    C = [rat(rc) * _phase(j, 10) for j in range(10)]
    return [(a, c, b, d) for (a, b), (c, d) in product(combinations(A, 2), combinations(C, 2))]


def spectator_grid(ra, rc):
    A = [rat(ra) * _phase(i, 6) for i in range(6)]
    C = [rat(rc) * _phase(i, 10) for i in range(10)]
    return [(a, C[0], b, d) for (a, b), d in product(combinations(A, 2), C[1:])]


def save(path, values):
    masks = sorted(values[0])
    assert all(sorted(v) == masks for v in values)
    with gzip.open(path, "wt") as f:
        json.dump(
            {"masks": masks, "rows": serialize([[v[k] for k in masks] for v in values])},
            f,
            separators=(",", ":"),
        )


def load(path):
    with gzip.open(path, "rt") as f:
        json_data = json.load(f)
    return [dict(zip(json_data["masks"], r, strict=True)) for r in deserialize(json_data["rows"])]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--save", type=Path, required=True)
    parser.add_argument("--masked", action="store_true")
    parser.add_argument("--spectator", action="store_true")
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--limit", type=int)
    parser.add_argument("--radii", nargs=2, default=(".30", ".42"))
    args = parser.parse_args()
    ctx.prec = 200
    if args.spectator and not args.masked:
        parser.error("--spectator requires --masked")
    points = (spectator_grid if args.spectator else grid)(*(F(t) for t in args.radii))[: args.limit]
    with TemporaryDirectory() as d:
        engine = Path(d) / "profiles"
        src = Path(__file__).with_suffix(".cpp")
        subprocess.run(
            [
                "g++",
                "-O3",
                "-Wall",
                "-Wextra",
                "-std=c++17",
                "-ffp-contract=off",
                str(src),
                "-lquadmath",
                "-o",
                str(engine),
            ],
            check=True,
        )
        v = evaluate(engine, points, masked=args.masked, workers=args.workers)
    save(args.save, v)


if __name__ == "__main__":
    main()

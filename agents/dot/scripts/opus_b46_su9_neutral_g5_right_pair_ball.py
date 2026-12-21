"""Dyadic roundoff certificate for the right W18 crossed-pair polynomial."""

import argparse
import json
import subprocess
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as F
from itertools import combinations, product
from math import lcm
from pathlib import Path
from tempfile import TemporaryDirectory

import sympy as sp
from flint import acb, arb, ctx
from opus_b46_su9_neutral_g5_cauchy_ball import rat
from opus_b46_su9_neutral_g5_cauchy_ball_tube import radius
from opus_b46_su9_neutral_g5_right import factors, opt_coeff
from opus_b46_su9_neutral_g5_right_pair import inputs


def _decomp_exact(x):
    re, im = sp.expand_complex(x).as_real_imag()
    a, b = sp.simplify(re), sp.simplify(im / sp.sqrt(3))
    assert a.is_Rational and b.is_Rational
    return acb(rat(F(a)), rat(F(b)) * arb(3).sqrt())


def _scale_int(n, e, target):
    shift = e - target
    a = abs(n) << shift if shift >= 0 else abs(n) >> -shift
    return a if n >= 0 else -a


def _encode(z):
    m, n = ((int(a), int(b)) for a, b in (z.real.mid().man_exp(), z.imag.mid().man_exp()))
    e = max(v.bit_length() + k for v, k in (m, n) if v) - 112
    a, b = (_scale_int(v, k, e) for v, k in (m, n))
    unit = arb(2) ** e
    middle = acb(a * unit, b * unit)
    lo = middle.abs_lower()
    assert lo > arb(2) ** -64 and middle.abs_upper() < arb(2) ** 64
    assert (z - middle).abs_upper() <= arb(2) ** -110 * lo

    def words(n):
        sign = (n > 0) - (n < 0)
        return f"{sign} {abs(n) >> 64} {abs(n) & ((1 << 64) - 1)}"

    return f"{words(a)} {words(b)} {e}"


def _decode(words):
    sign, high, low, e = map(int, words)
    m = (high << 64) | low
    assert sign in (-1, 0, 1)
    if not sign:
        assert m == e == 0
    else:
        assert 2**112 <= m < 2**113
    return arb(sign * m) * arb(2) ** e


def _phase(j, n):
    t = 2 * arb.pi() * (j % n) / n
    return acb(t.cos(), t.sin())


def _samples(d, ra, rc, na, nc):
    rows = []
    b = [acb(rat(F(2 * j - 11, 20))) for j in range(12)]
    other = [acb(rat(t)) for t in (F(29, 20), F(19, 10), -F(13, 10), -F(8, 5))]
    controls = [
        (acb(rat(F(95, 100)), rat(F(13, 100))), acb(rat(F(72, 100)), -rat(F(29, 100)))),
        (acb(-rat(F(84, 100)), rat(F(16, 100))), acb(rat(F(11, 10)), -rat(F(16, 100)))),
    ]
    ordinary = [
        (rat(ra) * _phase(i, na), rat(rc) * _phase(j, nc)) for i, j in product(range(na), range(nc))
    ]
    for a, c in ordinary + controls:
        pos = [None] * 18
        for ix, val in zip(d["branch_indices"], b, strict=True):
            pos[ix] = val
        for ix, val in zip(d["ordinary_indices"], [c, a, *other], strict=True):
            pos[ix] = val
        assert all(z is not None for z in pos)
        rows.append(pos)
    return rows, controls


def _pairs(d):
    f, o = d["branch_indices"], d["ordinary_indices"]
    active = {o[0], o[1]}
    lam = {j: (F(1, 2) if i in (1, 3) else F(5, 6)) for i, j in enumerate(o)}
    for i, j in combinations(range(18), 2):
        if not active.intersection((i, j)):
            continue
        w = -lam[i] if i in o and j in f else -lam[j] if j in o and i in f else 0
        exp = F(d["right_base"][i][j]) - w
        assert exp.denominator == 1
        if exp:
            yield i, j, int(exp)


def _coefficients(engine, *, na=5, nc=10, ra=F(39, 50), rc=F(26, 25), workers=1):
    dat, d = inputs()
    _, legs, pp, G, roots = dat
    eps, cs = opt_coeff(G)
    print("Projected current frame checked.", flush=True)
    opts, C, K = factors(legs, pp, G, roots, (11, 15, 3), eps, cs[0])
    n = len(legs)
    sc = lcm(*(x.denominator for p in pp for x in p))
    target = tuple(int(-sum(p[j] for p in pp) * sc) for j in range(6))
    counts = tuple(int(-1 - sum(h[j] for g, u, h in legs)) for j in range(3))
    perm = sorted(range(n), key=lambda j: (len(opts[j]), j))
    lines = [str(n), " ".join(map(str, counts + target))]
    for i in perm:
        lines.append(str(len(opts[i])))
        for a, (j, r) in enumerate(opts[i]):
            inr = tuple(int(j == k) for k in range(3)) + tuple(int(sc * x) for x in r)
            lines.append(" ".join(map(str, inr)) + " " + _encode(_decomp_exact(C[i, a])))
    ei = []
    for i, j in combinations(perm, 2):
        for a, b in product(range(len(opts[i])), range(len(opts[j]))):
            if i < j:
                s, e = K[i, j, a, b]
                ei.append((i, j, s, e))
            else:
                s, e = K[j, i, b, a]
                ei.append((j, i, s, e))
    pts, ctrl = _samples(d, ra, rc, na, nc)
    blocks = ["\n".join(_encode(s * (pos[i] - pos[j]) ** e) for i, j, s, e in ei) for pos in pts]
    header = "\n".join(lines) + "\n"
    print(f"Dyadic inputs verified at {len(pts)} positions.", flush=True)

    def evaluate(group):
        raw = subprocess.run(
            [str(engine)],
            input=header + str(len(group)) + "\n" + "\n".join(group) + "\n",
            text=True,
            capture_output=True,
            check=True,
        ).stdout
        return [line.split() for line in raw.splitlines()]

    assert workers >= 1
    # Keep contiguous positions so concatenating worker outputs
    # preserves the exact FFT order.
    size = (len(blocks) + workers - 1) // workers
    groups = [blocks[i : i + size] for i in range(0, len(blocks), size)]
    with ThreadPoolExecutor(max_workers=workers) as pool:
        rows = [r for group in pool.map(evaluate, groups) for r in group]
    assert len(rows) == len(pts)
    vals = []
    exact_pairs = tuple(_pairs(d))
    raw_max = arb(0)
    for row, pos in zip(rows, pts, strict=True):
        assert len(row) == 13 and int(row[0]) == 3110400
        re, im, S = (_decode(row[j : j + 4]) for j in (1, 5, 9))
        err = S * arb(2) ** -97
        assert err > 0
        raw_max = raw_max.max(err.upper())
        z = acb(re, im) + radius(err)
        for i, j, e in exact_pairs:
            z *= (pos[i] - pos[j]) ** e
        vals.append(z)
    print("Maximum raw roundoff bound", raw_max, flush=True)
    ppw = [[_phase(-i * p, na) for i in range(na)] for p in range(na)]
    qqw = [[_phase(-j * q, nc) for j in range(nc)] for q in range(nc)]
    coeff = []
    for p in range(na):
        row = []
        for q in range(nc):
            v = sum(
                (
                    vals[i * nc + j] * ppw[p][i] * qqw[q][j]
                    for i, j in product(range(na), range(nc))
                ),
                acb(0),
            ) / (na * nc * rat(ra) ** p * rat(rc) ** q)
            if p >= 5 or q >= 9:
                assert v.contains(0), (p, q, v)
            row.append(v)
        coeff.append(row[:9])
    coeff = coeff[:5]
    for (a, c), expected in zip(ctrl, vals[-2:], strict=True):
        test = sum(
            (v * a**p * c**q for p, row in enumerate(coeff) for q, v in enumerate(row)), acb(0)
        )
        assert test.overlaps(expected), (test, expected)
        print("Off-grid enclosures overlap", test, expected, flush=True)
    widest = max(float(t.real.rad().max(t.imag.rad())) for row in coeff for t in row)
    print("Maximum right coefficient radius", widest, flush=True)
    return coeff


def serialize(polynomial):
    def iv(a):
        return [[int(n), int(e)] for n, e in (a.lower().man_exp(), a.upper().man_exp())]

    return [[(iv(z.real), iv(z.imag)) for z in row] for row in polynomial]


def deserialize(data):
    def iv(a):
        lo, hi = (arb(n) * arb(2) ** e for n, e in a)
        return lo.union(hi)

    return [[acb(iv(x), iv(y)) for x, y in row] for row in data]


def check_engine(engine):
    """Factorized test including exact cancellation at binary128 scale."""
    z1 = acb(arb(1) / 2, arb(1) / 8)
    z2 = acb(arb(3) / 4, -arb(1) / 16)
    one = _encode(acb(1))
    for small in (False, True):
        lines = ["18", "0 0 0 0 0 0 0 0 0"]
        sizes = []
        for i in range(18):
            if not small:
                opts = [z1, z2]
            elif i == 0:
                opts = [acb(1), acb(-1) + acb(arb(2) ** -111)]
            else:
                opts = [acb(1)]
            sizes.append(len(opts))
            lines.append(str(len(opts)))
            lines.extend("0 0 0 0 0 0 0 0 0 " + _encode(v) for v in opts)
        lines.append("1")
        lines.extend([one] * sum(x * y for x, y in combinations(sizes, 2)))
        raw = subprocess.run(
            [str(engine)], input="\n".join(lines) + "\n", text=True, capture_output=True, check=True
        ).stdout.split()
        assert int(raw[0]) == (2 if small else 2**18)
        re, im, S = (_decode(raw[j : j + 4]) for j in (1, 5, 9))
        val = acb(re, im)
        if small:
            assert val == acb(arb(2) ** -111)
        else:
            assert (val + radius(S * arb(2) ** -97)).contains((z1 + z2) ** 18)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--smaller-grid", action="store_true")
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    ctx.prec = 168
    source = Path(__file__).with_suffix(".cpp")
    with TemporaryDirectory() as td:
        engine = Path(td) / "right_ball"
        subprocess.run(
            [
                "g++",
                "-O3",
                "-std=c++17",
                "-Wall",
                "-Wextra",
                "-fno-fast-math",
                "-ffp-contract=off",
                "-frounding-math",
                str(source),
                "-o",
                str(engine),
                "-lquadmath",
            ],
            check=True,
        )
        check_engine(engine)
        opts = {"na": 5, "nc": 9, "ra": F(73, 100), "rc": F(1)} if args.smaller_grid else {}
        bounds = _coefficients(engine, workers=args.workers, **opts)
    args.output.write_text(json.dumps(serialize(bounds)) + "\n")


if __name__ == "__main__":
    main()

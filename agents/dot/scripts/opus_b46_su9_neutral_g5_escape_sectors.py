"""Support census for the first spin-zero radial order over the W18 triplet."""

import subprocess
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
from tempfile import TemporaryDirectory

import sympy as sp
from opus_b46_su9_neutral_g5_algebraic import run
from opus_b46_su9_neutral_g5_angular_jet import context
from opus_b46_su9_neutral_g5_left_triple import Laurent
from opus_b46_su9_neutral_g5_local_pair import LROOTS, OROOTS, POINT
from opus_b46_su9_neutral_g5_radial import run as radial
from opus_b46_su9_neutral_g5_right_triple import factors, opt_coeff

T = (0, 2, 5)
ORDINARY = (3, 7, 11, 15, 16, 17)
OMIT = (11, 15, 3)
PRIMES = (1009, 1021)
STATE = None


def initialize():
    global STATE
    info, L, d, saved, shift = context()
    cuts = [tuple(sorted((*T, *s))) for n in range(7) for s in combinations(ORDINARY, n)]
    paircuts = list(combinations(T, 2))
    h = radial(saved, None, None, shift, external=d, probe=cuts + paircuts)
    candidates = [S for S in cuts if sum(h[S]) <= 3]
    best = radial(saved, None, None, shift, external=d, probe=candidates, all_pictures=True)
    eps, co = opt_coeff(d[3])
    rb = factors(d[1], d[2], d[3], d[4], OMIT, eps, co[0])
    STATE = info, L, d, h, best, rb


def shape(t, ext=0):
    z = list(POINT)
    # All coordinates should be distinct even before collapsing.
    z[0], z[2], z[5] = 0, 9, t
    if ext:
        z[11] += 4
        z[8] -= 1
    return tuple(z)


def red(x, p):
    x = F(x)
    return x.numerator * pow(x.denominator, -1, p) % p


def prep(p):
    from math import lcm

    _, _, d, _, _, (opts, C, K) = STATE
    _, legs, pp, _, _ = d
    disc = int(sp.sqrt_mod(-3, p))
    counts = tuple(int(-1 - sum(v[j] for _, _, v in legs)) for j in range(3))
    sc = lcm(*(x.denominator for m in pp for x in m))
    target = tuple(int(-sum(m[j] for m in pp) * sc) for j in range(6))
    order = sorted(range(18), key=lambda j: (len(opts[j]), j))
    lines = [str(p), " ".join(map(str, counts + target))]
    for i in order:
        lines.append(str(len(opts[i])))
        for a, (j, r) in enumerate(opts[i]):
            key = tuple(int(j == k) for k in range(3)) + tuple(int(sc * v) for v in r)
            re, im = sp.expand_complex(C[i, a]).as_real_imag()
            v = (red(sp.simplify(re), p) + disc * red(sp.simplify(im / sp.sqrt(3)), p)) % p
            lines.append(" ".join(map(str, (*key, v))))
    groups = []
    for i, j in combinations(order, 2):
        lo, hi = sorted((i, j))
        data = tuple(
            K[lo, hi, a, b] if i < j else K[lo, hi, b, a]
            for a, b in product(range(len(opts[i])), range(len(opts[j])))
        )
        groups.append((lo, hi, data))
    return lines, groups


PREP = None
ENGINE = None


def right(S, z, p):
    info, *_ = STATE
    head, groups = PREP[p]
    lines = list(head)
    S = set(S)
    for i, j, group in groups:
        yes = i in S and j in S
        delta = z[i] - z[j] if yes else (0 if i in S else z[i]) - (0 if j in S else z[j])
        assert delta % p
        lines.extend(f"{e if yes else 0} {s * pow(delta, e, p) % p}" for s, e in group)
    out = subprocess.run(
        [ENGINE], input="\n".join(lines) + "\n", text=True, capture_output=True, check=True
    )
    b = sum(F(info["right_base"][i][j]) for i, j in combinations(sorted(S), 2)) + len(S)
    return [
        (b + int(e), int(n), int(v))
        for e, n, v in (line.split() for line in out.stdout.splitlines())
    ]


def left(S, z, p):
    info, L, _, h, *_ = STATE
    branch, ordinary = [info[x] for x in ("branch_indices", "ordinary_indices")]
    Fld = Laurent(p, 10)
    Z = [Fld.monomial(a, int(i in S)) for i, a in enumerate(z)]
    v, u, prec = run(
        [Z[i] for i in branch],
        [Z[i] for i in ordinary],
        LROOTS,
        OROOTS,
        Fld,
        physical=True,
        quiet=True,
        direct_walsh=True,
    )
    b = sum(F(L[i, j]) for i, j in combinations(S, 2)) + len(S)
    assert b + prec > 3 and b + v >= h[S][0], (S, b, v, prec)
    return b + v, int(u[0]) if u else 0


def job(J):
    _, _, _, h, *_ = STATE
    S, p, t, e = J
    z = shape(t, e)
    v = left(S, z, p)
    r = right(S, z, p)
    assert r[0][0] == h[S][1], (S, r[0], h[S])
    return (v, r[:4])


def check_census():
    global PREP, ENGINE
    _, _, _, h, best, _ = STATE
    floors = Counter((len(S) - 3, *v) for S, v in best.items())
    print("Fixed-picture floors", Counter((len(S) - 3, *h[S]) for S in best), flush=True)
    print("Adaptive floors", floors, flush=True)
    assert len(best) == 35
    assert floors == {
        (0, F(3, 2), F(3, 2)): 1,
        (1, F(1), F(2)): 6,
        (2, F(1, 2), F(3, 2)): 2,
        (2, F(3, 2), F(3, 2)): 13,
        (3, F(1), F(2)): 8,
        (3, F(2), F(1)): 2,
        (3, F(2), F(2)): 2,
        (4, F(3, 2), F(3, 2)): 1,
    }
    active = tuple(S for S in best if best[S] == (F(3, 2), F(3, 2)))
    assert len(active) == 15
    a_only = tuple(S for S in best if h[S] == (F(1), F(1)))
    assert a_only == ((0, 2, 5, 16), (0, 2, 5, 17))
    targets = (*active, *a_only)
    PREP = {p: prep(p) for p in PRIMES}
    jobs = [(S, p, t, e) for S in targets for p, t, e in ((1009, 4, 0), (1021, 7, 1))]
    with TemporaryDirectory() as work:
        ENGINE = Path(work) / "right-escape"
        src = Path(__file__).with_name("opus_b46_su9_neutral_g5_right_triple.cpp")
        subprocess.run(["g++", "-O3", "-std=c++17", str(src), "-o", str(ENGINE)], check=True)
        with ProcessPoolExecutor(max_workers=8) as pool:
            for J, (ll, rr) in zip(jobs, pool.map(job, jobs), strict=True):
                S = J[0]
                a, lv = ll
                b, n, rv = rr[0]
                assert (a, b) == h[S] and lv
                assert bool(rv) == (S in active)
                print(J, a, b, lv, n, rv, flush=True)


def main():
    initialize()
    check_census()


if __name__ == "__main__":
    main()

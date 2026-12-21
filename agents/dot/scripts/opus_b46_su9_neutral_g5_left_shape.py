"""Nested OPE bounds on the W18 leading left bubble as its triple moves."""

from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from itertools import product

from opus_b46_su9_neutral_g5_algebraic import monodromy
from opus_b46_su9_neutral_g5_left import charges
from opus_b46_su9_neutral_g5_local_pair import CASES, POINT, bubbles, inputs
from opus_b46_su9_neutral_g5_local_pair_certificate import aligned_points
from opus_b46_su9_neutral_g5_outer_axial import sample_left
from opus_b46_su9_neutral_g5_radial import run as probes
from opus_b46_su9_right_frame import right_engines
from sympy import Matrix

# t -> 0; t -> 1; t -> infinity after scaling coordinates by 1/t.
COLLISIONS = ((0, 5), (2, 5), (0, 2))


def bounds():
    d, _ = inputs()
    frame, models, old, _ = right_engines()
    saved = frame[:6], old[0].I.basis, old[0].I.Ginv, None, None, None, None
    shift = Matrix([models[0].h])
    L, _ = monodromy(saved, d, charges(saved, d, shift))
    used = set(COLLISIONS)
    for S in CASES:
        C, A = bubbles(S)
        used.update(tuple(sorted((*Q, A, C))) for Q in COLLISIONS)
    r = probes(saved, None, None, shift, external=d, probe=tuple(sorted(used)))
    out = []
    for S, b_star in zip(CASES, (5, 0), strict=True):
        C, A = bubbles(S)
        exps = []
        for Q in COLLISIONS:
            Q4 = tuple(sorted((*Q, A, C)))
            e2 = r[Q][0] - 2 - F(L[Q])
            e4 = r[Q4][0] - F(4, 3) - F(L[Q]) - int(b_star in Q)
            exps.append(max(e2, e4))
            print(
                "bounds",
                S,
                Q,
                "base",
                L[Q],
                "h2",
                r[Q][0],
                "h4",
                r[Q4][0],
                "e2,e4",
                e2,
                e4,
                flush=True,
            )
        out.append(tuple(exps))
    assert out == [(-3, 0, -2), (-3, 1, -3)]
    print("0,1 and inverse (before overall lambda homogeneity -5)", out, flush=True)
    return out


def exact_sample(job):
    k, t, v = job
    xyz = list((POINT, aligned_points())[k])
    xyz[0], xyz[2], xyz[5] = 0, 90, int(t * 90)
    assert t * 90 == xyz[5]
    if v:
        xyz[11] += 4
        xyz[8] -= 2
        xyz[(16, 17)[k]] += 4
    return sample_left(CASES[k], xyz, inputs()[1], direct_walsh=True)


def shape_control():
    Ts = (F(4, 9), F(5, 9), F(1, 3), F(2, 3), F(1, 2), F(2), F(-1), F(3, 5))
    jobs = list(product((0, 1), Ts, (0, 1)))
    with ProcessPoolExecutor(max_workers=8) as pool:
        dat = dict(zip(jobs, pool.map(exact_sample, jobs), strict=True))
    for k, t, v in jobs:
        r = (t - 1) ** k / t**3
        r0 = (Ts[0] - 1) ** k / Ts[0] ** 3
        assert dat[k, t, v] * r0 == dat[k, Ts[0], v] * r
    print("Both left shape laws checked in 32 exact evaluations", flush=True)


def shape_integrability():
    """Lower radial gains for the isolated three-variable shape functional."""
    for k, place in product((0, 1), ("zero", "one", "infinity")):
        row = []
        for a, c in product((0, 1), repeat=2):
            if place == "infinity":
                power = 1 + 2 * a + F(8, 3) * c
                zeros = (1 - k) * c
            else:
                power = F(5, 3) + 2 * a + F(10, 3) * c
                zeros = 2 * c + (k if place == "one" and not c else 0)
            row.append(2 * (1 + a + c) - power + zeros)
        assert min(row) >= F(1, 3)
        print("local shape slack", k, place, row, flush=True)


if __name__ == "__main__":
    bounds()
    shape_control()
    shape_integrability()

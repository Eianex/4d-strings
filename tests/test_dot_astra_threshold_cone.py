"""Independent R248 audit: a separating linear form for every published row."""

import json
from collections import Counter
from fractions import Fraction
from math import log, pi, sqrt
from pathlib import Path

TABLE = Path(__file__).resolve().parents[1] / "agents/dot/data/astra-r248-screen.json"
NORMALS = ((0, 1), (1, 0), (1, 1), (3, 1), (3, 2))
ROUNDING = Fraction(1, 2_000_000)


def required_thresholds(ky):
    """Invert the published one-loop matching without the coupled solver."""
    em, sin2, alpha_s = 127.951, 0.23121, 0.1180
    m_z, m_susy, kap = 91.1876, 1000, 5.27e17

    def running(au, above, below, casimir):
        scale = kap*sqrt(4*pi/au)
        return (above*log(scale/m_susy)+below*log(m_susy/m_z))/(2*pi)+casimir/(12*pi)

    # In the paper's convention Delta_Y=0. The left side of this
    # equation is increasing on the upper (weak-coupling) branch.
    log_min = 11/(4*pi*ky)
    lo, hi = log_min, 100.0
    target = (1-sin2)*em

    def hypercharge(au):
        return ky*au+running(au, 11, 41/6, 0)

    assert hypercharge(lo) < target < hypercharge(hi)
    for _ in range(60):
        mid = (lo+hi)/2
        if hypercharge(mid) > target:
            hi = mid
        else:
            lo = mid
    au = (hi+lo)/2
    x = sin2*em-au-running(au, 1, -19/6, 2)
    y = 1/alpha_s-sin2*em-running(au, -4, -23/6, 1)
    return x, y


def upper_dot(normal, beta):
    a, b = normal
    hyper, weak, colour = beta
    # Nonabelian differences are integers in the source table's group
    # classification. Recover them exactly inside the rounding interval.
    difference = round(colour-weak)
    assert abs(colour-weak-difference) <= 2*ROUNDING
    return a*(weak-hyper+2*ROUNDING)+b*difference


def test_r248_separating_forms():
    rows = json.loads(TABLE.read_text(), parse_float=Fraction)
    assert len(rows) == 58
    assert Counter(row["fit"] is None for row in rows) == {False: 52, True: 6}
    minima = []
    for row in rows:
        ky = Fraction(row["ky"])
        x, y = required_thresholds(float(ky))
        if row["fit"] is not None:
            ox, oy, *_ = row["fit"]
            assert max(abs(ox-x), abs(oy-y)) < 0.00051
        normals = [
            (a, b) for a, b in NORMALS
            if all(upper_dot((a, b), row[p]) <= 0 for p in ("bp2", "bp3"))
        ]
        if row["fit"] is None:
            assert ky > 12 and (0, 1) in normals
            # This obstruction does not rely on allowing large coupling.
            assert y > 2.47
        margin = max((a*x+b*y)/(a+b) for a, b in normals)
        minima.append(margin)
    assert 1.76 < min(minima) < 1.80


def ray_distance(target, ray):
    """Minimum max-norm residual on t*ray, t >= 0."""
    x, y = target
    a, b = ray
    kinks = [(x, a), (y, b), (x-y, a-b), (x+y, a+b)]
    ts = [0.0] + [n/d for n, d in kinks if d and n/d >= 0]
    return min(max(abs(x-t*a), abs(y-t*b)) for t in ts)


def test_r248_closest_boundary_and_dual():
    rows = json.loads(TABLE.read_text(), parse_float=Fraction)
    scores = []
    for row in rows:
        target = required_thresholds(float(Fraction(row["ky"])))
        cols = [(w-h, round(c-w)) for h, w, c in (row["bp2"], row["bp3"])]
        primal = min(ray_distance(target, v) for v in cols)
        normals = [(1, 0), (0, 1), (-1, 0), (0, -1)]
        for a, b in cols:
            if a or b:
                normals.extend([(b, -a), (-b, a)])
        dual = max(
            (a*target[0]+b*target[1])/(abs(a)+abs(b))
            for a, b in normals if all(a*x+b*y <= 0 for x, y in cols)
        )
        assert abs(primal-dual) < 1e-10
        scores.append((primal, row, cols))

    best, row, cols = min(scores, key=lambda val: val[0])
    assert 1.77 < best < 1.78 and row["ky"] == "23/12"
    assert row["p"] == "3011/300100/011002" and row["pair"] == [6, 4]
    assert cols[0][1] == cols[1][1] == 0

    # Compare only the SU(6)/SO(10) pattern that helps alpha_s on plane 2.
    split = [(d, r) for d, r, (p2, _) in scores if p2[1] > 0]
    d, r = min(split, key=lambda val: val[0])
    assert len(split) == 24 and 8.14 < d < 8.15
    assert r["ky"] == "8/3"
